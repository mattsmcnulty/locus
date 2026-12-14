"""The "living genome" refresh engine.

The genome is sequenced once and static; the *interpretation* databases move. This
module polls each tracked source, detects new releases against ``data/manifest.json``,
re-interprets only what changed, and writes a ranked "what's new since last run"
changelog into the DuckDB ``watch_findings`` table (surfaced by ``queries.whats_new``,
the ``whats_new`` MCP tool, and the SPA Changelog tab).

Headline capability: **ClinVar reanalysis** — when a new ClinVar release lands, diff
its classifications against the ones the genome currently carries and surface variants
that became (or stopped being) pathogenic. The diff is naturally restricted to carried
positions because it compares the genome's own ``variants.clnsig`` before vs after a
re-annotate + reload — reusing the existing pipeline rather than re-implementing it.

Privacy: outbound calls send only public identifiers — release dates, md5s, score IDs, and
(for the literature watchers) the gene symbols and rsIDs at which this genome carries a
notable variant. Those identifiers are selected by your genotypes, but no genotype, and no
part of the VCF, is ever transmitted; all matching against the genome happens locally.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from rich.console import Console

from . import annotate, download, load, manifest, shell
from .config import settings
from .db import connect

console = Console()

# Re-annotate the full local-DB chain on a ClinVar refresh so gnomAD AF + SnpEff genes +
# AlphaMissense all survive. annotate.run() always rebuilds from the sites VCF, so any step left
# out here is silently *dropped* from the store — that's the bug that quietly removed gnomAD AF.
# Keep every local-DB step listed. (gnomAD is affordable here now that AF comes from Ensembl in
# seconds rather than streaming hundreds of GB of gnomAD VCFs.)
_REANNOTATE_STEPS = "clinvar,snpeff,alphamissense,gnomad"

# Tiers, strongest first — controls ranking so signal isn't buried under noise.
TIER_ORDER = ["strong", "moderate", "weak", "info"]


@dataclass
class Finding:
    source: str
    kind: str            # e.g. "newly_pathogenic", "reclassified", "withdrawn", "release"
    tier: str            # strong | moderate | weak | info
    title: str
    detail: str = ""
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    rsid: str | None = None
    gene: str | None = None
    old_value: str | None = None
    new_value: str | None = None
    release: str | None = None
    url: str | None = None       # citation / source link (PubMed, GWAS Catalog)
    n: int = 1                   # items a rolled-up line stands for (1 = a plain finding)

    def row(self, ts: str) -> tuple:
        return (ts, self.source, self.kind, self.tier, self.chrom, self.pos, self.ref,
                self.alt, self.rsid, self.gene, self.title, self.detail,
                self.old_value, self.new_value, self.release, self.url, self.n)


# ── HTTP probes (small, generic queries only) ──────────────────────────────────
def _http_text(url: str, timeout: int = 30) -> str | None:
    import httpx
    try:
        r = httpx.get(url, timeout=timeout, follow_redirects=True)
        r.raise_for_status()
        return r.text
    except Exception as e:  # noqa: BLE001 - network is best-effort; report & continue
        console.print(f"[yellow]probe failed[/] {url}: {e}")
        return None


def _http_json(url: str, timeout: int = 30):
    import httpx
    try:
        r = httpx.get(url, timeout=timeout, follow_redirects=True)
        r.raise_for_status()
        return r.json()
    except Exception as e:  # noqa: BLE001
        console.print(f"[yellow]probe failed[/] {url}: {e}")
        return None


def _http_stamp(url: str, timeout: int = 30) -> str | None:
    """A cheap change-detector for a bulk file: its Last-Modified (or ETag) header."""
    import httpx
    try:
        r = httpx.head(url, timeout=timeout, follow_redirects=True)
        r.raise_for_status()
        return r.headers.get("last-modified") or r.headers.get("etag")
    except Exception as e:  # noqa: BLE001
        console.print(f"[yellow]probe failed[/] {url}: {e}")
        return None


def _days_ago_iso(days: int) -> str:
    import datetime as _dt
    return (_dt.datetime.now() - _dt.timedelta(days=days)).date().isoformat()


def _seen_ids(source: str) -> set[str]:
    """External IDs already processed for a source (dedup, e.g. PubMed PMIDs)."""
    with connect(read_only=True) as con:
        try:
            return {i for (i,) in con.execute(
                "SELECT external_id FROM watch_seen_ids WHERE source = ?", [source]).fetchall()}
        except Exception:  # noqa: BLE001 - table may be absent
            return set()


# ── ClinVar classification helpers (pure; unit-testable) ────────────────────────
def is_pathogenic(clnsig: str | None) -> bool:
    """Pathogenic / likely-pathogenic, excluding benign and conflicting (matches
    queries.clinical_findings)."""
    if not clnsig:
        return False
    s = clnsig.lower()
    return "pathogenic" in s and "benign" not in s and "conflicting" not in s


def review_strength(clnrevstat: str | None) -> str:
    """Map a ClinVar review status (star rating) to a confidence band."""
    s = (clnrevstat or "").lower()
    if "practice_guideline" in s or "reviewed_by_expert_panel" in s or "multiple_submitters" in s:
        return "strong"   # >=2 stars
    if "single_submitter" in s:
        return "moderate"  # 1 star
    return "weak"          # 0 stars / no assertion


def classify_clinvar_delta(prev: dict, cur: dict) -> list[Finding]:
    """Diff two snapshots of the genome's ClinVar state.

    ``prev``/``cur`` map (chrom, pos, ref, alt) -> dict(clnsig, clnrevstat, gene, rsid, clndn).
    Surfaces variants that *became* pathogenic (the actionable case, tiered by review
    status), variants reclassified to/from pathogenic, and pathogenic classifications
    that were withdrawn. Pure function — no I/O.
    """
    findings: list[Finding] = []
    for key, c in cur.items():
        p = prev.get(key)
        old_sig = (p or {}).get("clnsig")
        new_sig = c.get("clnsig")
        if old_sig == new_sig:
            continue
        chrom, pos, ref, alt = key
        common = dict(chrom=chrom, pos=pos, ref=ref, alt=alt,
                      rsid=c.get("rsid"), gene=c.get("gene"),
                      old_value=old_sig, new_value=new_sig)
        now_path, was_path = is_pathogenic(new_sig), is_pathogenic(old_sig)
        if now_path and not was_path:
            band = review_strength(c.get("clnrevstat"))
            findings.append(Finding(
                source="clinvar", kind="newly_pathogenic", tier=band,
                title=f"{c.get('gene') or chrom}:{pos} now {new_sig}",
                detail=(c.get("clndn") or "").replace("_", " ")[:300], **common))
        elif was_path and not now_path:
            findings.append(Finding(
                source="clinvar", kind="depathogenized", tier="moderate",
                title=f"{(p or {}).get('gene') or chrom}:{pos} no longer pathogenic ({old_sig}→{new_sig})",
                detail="ClinVar reclassified away from pathogenic — re-check.", **common))
        else:
            findings.append(Finding(
                source="clinvar", kind="reclassified", tier="weak",
                title=f"{c.get('gene') or chrom}:{pos} reclassified ({old_sig}→{new_sig})",
                detail=(c.get("clndn") or "").replace("_", " ")[:300], **common))
    # Pathogenic positions that disappeared entirely from ClinVar (withdrawn record).
    for key, p in prev.items():
        if key not in cur and is_pathogenic(p.get("clnsig")):
            chrom, pos, ref, alt = key
            findings.append(Finding(
                source="clinvar", kind="withdrawn", tier="moderate",
                title=f"{p.get('gene') or chrom}:{pos} pathogenic record withdrawn",
                detail="A previously-pathogenic ClinVar record is gone — re-check.",
                chrom=chrom, pos=pos, ref=ref, alt=alt, rsid=p.get("rsid"),
                gene=p.get("gene"), old_value=p.get("clnsig"), new_value=None))
    return findings


def _snapshot_clinvar() -> dict:
    """Current annotated-ClinVar state of the genome, keyed by (chrom,pos,ref,alt)."""
    snap: dict = {}
    with connect(read_only=True) as con:
        rows = con.execute(
            "SELECT chrom, pos, ref, alt, clnsig, clnrevstat, gene, rsid, clndn "
            "FROM variants WHERE clnsig IS NOT NULL"
        ).fetchall()
    for chrom, pos, ref, alt, clnsig, clnrevstat, gene, rsid, clndn in rows:
        snap[(chrom, pos, ref, alt)] = dict(
            clnsig=clnsig, clnrevstat=clnrevstat, gene=gene, rsid=rsid, clndn=clndn)
    return snap


# ── Source checkers ─────────────────────────────────────────────────────────────
def check_clinvar(man: dict) -> dict | None:
    """Probe ClinVar's rolling md5. Returns {version, url, changed} or None on failure."""
    txt = _http_text(f"{download.CLINVAR_BASE}/clinvar.vcf.gz.md5")
    if not txt:
        return None
    remote_md5 = txt.split()[0] if txt.split() else ""
    if not remote_md5:
        return None
    prev = manifest.get(man, "clinvar")
    current = prev.get("checksum")
    if not current:
        # Bootstrap from the locally-stored md5 (written by download_clinvar) if present.
        local = settings.annotations_dir / "clinvar.vcf.gz.md5"
        if local.exists():
            parts = local.read_text().split()
            current = parts[0] if parts else None
    return {"version": remote_md5, "checksum": remote_md5,
            "url": f"{download.CLINVAR_BASE}/clinvar.vcf.gz", "changed": remote_md5 != current}


_CPIC_API = "https://api.cpicpgx.org/v1"
_NON_RESULT_PHENOTYPES = ("", "n/a", "no result", "indeterminate")


def _cpic_content_hashes() -> dict[str, str] | None:
    """Hash each guideline's actual recommendations (public CPIC data; nothing about this genome
    is sent). CPIC's per-guideline ``version`` is a counter that bumps on *every* guideline at
    each database release, so it can't tell a real change from a re-release — the content can."""
    import hashlib

    recs = _http_json(f"{_CPIC_API}/recommendation?select=guidelineid,drugid,lookupkey,population,"
                      "classification,implications,drugrecommendation", timeout=60)
    if not isinstance(recs, list) or not recs:
        return None
    by_gid: dict[str, list[str]] = {}
    for r in recs:
        by_gid.setdefault(str(r.get("guidelineid")), []).append(json.dumps(
            [r.get(k) for k in ("drugid", "lookupkey", "population", "classification",
                                "implications", "drugrecommendation")], sort_keys=True, default=str))
    return {gid: hashlib.sha1("\n".join(sorted(rows)).encode()).hexdigest()[:16]
            for gid, rows in by_gid.items()}


def check_cpic(man: dict) -> dict | None:
    """Probe CPIC. Returns {version, versions, names, genes, content, prev_versions, prev_content,
    changed}. ``content`` is None when the recommendations couldn't be fetched (kept as-is then)."""
    import hashlib

    data = _http_json(f"{_CPIC_API}/guideline?select=id,name,version,genes")
    if not isinstance(data, list) or not data:
        return None
    versions = {str(g["id"]): g.get("version") for g in data if "id" in g}
    names = {str(g["id"]): g.get("name", "") for g in data}
    genes = {str(g["id"]): [x for x in (g.get("genes") or []) if x] for g in data if "id" in g}
    sig = ";".join(f"{k}:{versions[k]}" for k in sorted(versions))
    version = hashlib.md5(sig.encode()).hexdigest()[:12]
    prev = manifest.get(man, "cpic")
    prev_versions = prev.get("versions") if isinstance(prev.get("versions"), dict) else {}
    prev_content = prev.get("content") if isinstance(prev.get("content"), dict) else {}
    return {"version": version, "versions": versions, "names": names, "genes": genes,
            "content": _cpic_content_hashes(), "prev_versions": prev_versions,
            "prev_content": prev_content, "url": f"{_CPIC_API}/guideline",
            "changed": version != prev.get("version")}


def _pgx_gene_status() -> dict[str, bool]:
    """PGx gene -> True when this genome's result is something other than the normal/typical one."""
    with connect(read_only=True) as con:
        try:
            rows = con.execute("SELECT gene, phenotype FROM pgx_genes").fetchall()
        except Exception:  # noqa: BLE001 - table may be absent
            rows = []
    status: dict[str, bool] = {}
    for gene, phenotype in rows:
        if not gene:
            continue
        p = (phenotype or "").strip().lower()
        status[gene.upper()] = status.get(gene.upper(), False) or (
            p not in _NON_RESULT_PHENOTYPES and "normal" not in p)
    return status


def _cpic_findings(check: dict, status: dict[str, bool] | None = None) -> list[Finding]:
    """What a CPIC release means for this genome.

    Every release re-versions all guideline records, so a version bump alone is one ``info`` line.
    A guideline whose *recommendations* actually changed (or a brand-new guideline) gets its own
    line: ``moderate`` when it covers a gene where your result isn't the normal one, ``info``
    otherwise. Pure given ``status`` (gene -> non-normal result?), which is read from the store
    when omitted."""
    prev, cur, names = check["prev_versions"], check["versions"], check["names"]
    if not prev:  # first run — just record the baseline, don't flood
        return []
    status = _pgx_gene_status() if status is None else status
    content, prev_content = check.get("content") or {}, check.get("prev_content") or {}
    genes = check.get("genes") or {}

    def line(gid: str, kind: str, what: str) -> Finding:
        gs = [g.upper() for g in genes.get(gid, [])]
        mine = [g for g in gs if status.get(g)]
        if mine:
            tier, why = "moderate", (f"It covers {', '.join(mine)}, where your result is not the normal "
                                     f"one — re-check the dosing guidance via `pharmacogenomics`.")
        else:
            tier, why = "info", "Your result for the gene(s) it covers is the normal one, or not called."
        return Finding(source="cpic", kind=kind, tier=tier, gene=", ".join(gs) or None,
                       title=f"CPIC {what}: {names.get(gid, gid)}", detail=why,
                       new_value=str(cur.get(gid)), release=str(cur.get(gid)))

    out: list[Finding] = []
    for gid in cur:
        if gid not in prev:
            out.append(line(gid, "guideline_new", "published a new guideline"))
        elif prev_content and gid in content and content[gid] != prev_content.get(gid):
            out.append(line(gid, "guideline_changed", "changed the recommendations in"))
    bumped = [gid for gid, ver in cur.items() if gid in prev and prev[gid] != ver]
    if bumped:
        real = sum(1 for f in out if f.kind == "guideline_changed")
        out.append(Finding(
            source="cpic", kind="release", tier="info", n=len(bumped),
            title=f"CPIC database release — {len(bumped)} guideline record(s) re-versioned, "
                  f"{real} with changed recommendations",
            detail="CPIC re-versions every guideline at each release; only guidelines whose "
                   "recommendations actually changed are listed separately."
                   + ("" if content else " (Recommendation content could not be fetched this run, "
                                         "so content changes were not checked.)")))
    return out


def check_pgs(man: dict) -> dict | None:
    """Probe the PGS Catalog current release. Returns {version, n_new, ids, changed} or None."""
    data = _http_json("https://www.pgscatalog.org/rest/release/current")
    if not isinstance(data, dict) or "date" not in data:
        return None
    date = data.get("date")
    ids = data.get("released_score_ids") or []
    prev = manifest.get(man, "pgs_catalog")
    return {"version": date, "url": "https://www.pgscatalog.org/rest/release/current",
            "n_new": len(ids), "ids": ids, "changed": date != prev.get("version")}


# ── Per-source work ──────────────────────────────────────────────────────────────
def _reanalyze_clinvar() -> list[Finding]:
    """Snapshot → fetch the new ClinVar → re-annotate + reload → diff."""
    console.print("[bold]ClinVar reanalysis:[/] snapshotting current classifications…")
    prev = _snapshot_clinvar()

    # Force a fresh ClinVar download by removing the cached outputs, then re-prepare.
    ann = settings.annotations_dir
    for f in (download.CLINVAR_CHR_VCF, download.CLINVAR_CHR_VCF + ".tbi",
              "clinvar.vcf.gz.md5"):
        (ann / f).unlink(missing_ok=True)
    download.download_clinvar()

    console.print(f"Re-annotating ({_REANNOTATE_STEPS}) + reloading against the new ClinVar…")
    annotate.run(steps=_REANNOTATE_STEPS)
    load.run()

    cur = _snapshot_clinvar()
    # A collapse means the re-annotate lost ClinVar (a skipped step, a renamed INFO field, a
    # contig mismatch) — NOT that ClinVar withdrew your variants. Diffing anyway would emit a
    # "pathogenic record withdrawn — re-check" finding for every P/LP variant you carry: a
    # fabricated scare, at moderate tier, in the changelog. Refuse rather than report fiction.
    if prev and len(cur) < len(prev) * 0.5:
        raise shell.ToolError(
            f"ClinVar reanalysis aborted: annotated positions collapsed {len(prev):,} → {len(cur):,}. "
            f"That is a broken re-annotate, not a real ClinVar change — reporting it would flag "
            f"every pathogenic variant you carry as 'withdrawn'. The store is unchanged; check "
            f"`locus doctor` and re-run `locus annotate --steps all`."
        )
    findings = classify_clinvar_delta(prev, cur)
    console.print(f"ClinVar reanalysis: {len(findings)} change(s) at carried positions "
                  f"(prev {len(prev):,} → now {len(cur):,} annotated).")
    return findings


def _summarize_pgs(check: dict) -> list[Finding]:
    """Suggest-only PGS watcher: report new scores; never auto-add (ancestry-mismatch +
    runtime risk). The user adds relevant IDs to pgs.CURATED_PGS by hand."""
    n = check.get("n_new", 0)
    if not n:
        return []
    ids = check.get("ids", [])
    sample = ", ".join(ids[:8]) + (" …" if len(ids) > 8 else "")
    return [Finding(source="pgs_catalog", kind="release", tier="info",
                    title=f"{n} new polygenic score(s) published — review to track",
                    detail=f"Suggest-only: not auto-added. Add relevant IDs to pgs.CURATED_PGS, "
                           f"then `locus ancestry`. New: {sample}",
                    release=check.get("version"))]


# ── GWAS Catalog re-analysis (fully local; mirrors ClinVar reanalysis) ───────────
def _snapshot_gwas() -> dict:
    """Carried GWAS associations keyed by (rsid, mapped_trait)."""
    snap: dict = {}
    with connect(read_only=True) as con:
        try:
            rows = con.execute(
                "SELECT rsid, mapped_trait, dosage, or_beta, pval, pmid, chrom, pos FROM associations"
            ).fetchall()
        except Exception:  # noqa: BLE001 - table absent until `locus gwas`/first re-analysis
            rows = []
    for rsid, mapped_trait, dosage, or_beta, pval, pmid, chrom, pos in rows:
        snap[(rsid, mapped_trait)] = dict(dosage=dosage, or_beta=or_beta, pval=pval,
                                          pmid=pmid, chrom=chrom, pos=pos)
    return snap


def classify_gwas_delta(prev: dict, cur: dict) -> list[Finding]:
    """Newly-carried genome-wide-significant associations (keys in ``cur`` not in ``prev``).

    Pure function — no I/O. Each is a WEAK single hit (surfaced as such), never to be summed.
    """
    findings: list[Finding] = []
    for key, c in cur.items():
        if key in prev:
            continue
        rsid, trait = key
        pmid = c.get("pmid")
        findings.append(Finding(
            source="gwas", kind="new_association", tier="weak",
            title=f"{rsid} ↔ {trait} — you carry {c.get('dosage')} risk allele(s)",
            detail="New genome-wide-significant GWAS association at a variant you carry. WEAK single "
                   "hit — do not sum with others or read it like a calibrated risk score.",
            rsid=rsid, chrom=c.get("chrom"), pos=c.get("pos"),
            new_value=c.get("or_beta"), release=pmid,
            url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else None))
    return findings


def check_gwas(man: dict) -> dict | None:
    """Probe the GWAS Catalog bulk file's Last-Modified/ETag. Returns {version, url, changed}."""
    stamp = _http_stamp(download.GWAS_ASSOC_ZIP)
    if not stamp:
        return None
    prev = manifest.get(man, "gwas_catalog")
    return {"version": stamp, "url": download.GWAS_ASSOC_ZIP, "changed": stamp != prev.get("version")}


def _reanalyze_gwas(ts: str | None = None) -> list[Finding]:
    """Snapshot carried associations → re-fetch the catalog → recompute → diff (new carried hits).

    "New" means never seen before in this genome (``association_first_seen``), not merely absent
    from the previous run — an association that drops out and returns isn't news twice."""
    from . import gwas

    console.print("[bold]GWAS re-analysis:[/] snapshotting carried associations…")
    prev = _snapshot_gwas()
    # Force a fresh catalog download (setup_gwas skips when the TSV is present).
    (settings.annotations_dir / "gwas" / "gwas-catalog-associations.tsv").unlink(missing_ok=True)
    tsv = download.setup_gwas()
    console.print("Re-parsing GWAS Catalog (p < 5e-8 lead SNPs) + re-genotyping carried alleles…")
    from . import ancestry

    carried = gwas.compute(gwas.parse(tsv), ancestry.stored_superpop())
    load.write_associations(carried)
    cur = _snapshot_gwas()
    known = load.known_associations()
    if not prev and not known:  # first time associations exist — record the baseline, don't flood
        load.mark_associations_seen(None)
        console.print(f"GWAS baseline recorded ({len(cur):,} carried associations).")
        return []
    # A store from before first-seen tracking: everything carried last run counts as already known.
    seen = dict.fromkeys(known | set(prev), True)
    findings = classify_gwas_delta(seen, cur)
    load.mark_associations_seen(ts or manifest.now_iso())
    console.print(f"GWAS re-analysis: {len(findings)} newly-carried association(s) "
                  f"(prev {len(prev):,} → now {len(cur):,}).")
    return findings


# ── PubMed literature watcher (sends only gene symbols; genotypes never leave) ────
def _watch_genes(cap: int = 200) -> list[str]:
    """The genome's notable genes for the gene-level PubMed sweep, most-actionable first:
    ClinVar P/LP genes, then PharmCAT PGx genes, then any gene with an AlphaMissense-predicted-
    damaging variant. Priority-ordered so the cap (a safety bound) drops the weakest signal first."""
    with connect(read_only=True) as con:
        def q(sql: str) -> list[str]:
            try:
                return [g for (g,) in con.execute(sql).fetchall() if g]
            except Exception:  # noqa: BLE001
                return []
        plp = q("SELECT DISTINCT gene FROM variants WHERE gene IS NOT NULL "
                "AND lower(clnsig) LIKE '%pathogenic%' AND lower(clnsig) NOT LIKE '%benign%' "
                "AND lower(clnsig) NOT LIKE '%conflicting%'")
        pgx = q("SELECT DISTINCT gene FROM pgx_genes")
        amd = q("SELECT DISTINCT gene FROM variants WHERE am_class LIKE '%pathogenic%'")
    ordered: list[str] = []
    seen: set[str] = set()
    for group in (sorted(set(plp)), sorted(set(pgx)), sorted(set(amd))):
        for g in group:
            if g not in seen:
                seen.add(g)
                ordered.append(g)
    return ordered[:cap]


def check_pubmed(man: dict) -> dict | None:
    """PubMed has no 'release' — we always look for papers published since we last checked."""
    prev = manifest.get(man, "pubmed")
    return {"version": manifest.now_iso(), "since": prev.get("last_checked"),
            "first_run": not prev, "changed": True, "url": "https://pubmed.ncbi.nlm.nih.gov/"}


def _rollup_pubmed_finding(gene: str, hits: list) -> Finding:
    """One changelog line per gene — "N new genetics papers on GENE" — instead of one row per
    paper. The gene-level free-text sweep is inherently lower-signal than the variant-level watchers
    (LitVar/ClinVar/ClinGen), so it must not drown them; the newest title + links live in the detail,
    and ``literature_for(gene)`` fetches the full list on demand."""
    n = len(hits)
    newest = hits[0]  # pubmed_search returns date-sorted (most recent first)
    titles = " | ".join(h.title[:120] for h in hits[:5])
    detail = f"Most recent: {newest.title[:200]}"
    if n > 1:
        detail += f". Also: {titles}"
    return Finding(
        source="pubmed", kind="new_studies", tier="info", gene=gene,
        title=f"{n} new genetics paper{'s' if n != 1 else ''} on {gene}",
        detail=detail[:600], release=newest.year or None, url=newest.url)


def _pubmed_findings(check: dict) -> list[Finding]:
    """Search PubMed for recent papers on the genome's notable genes; dedup against seen PMIDs.

    On the first run we seed the seen-set from a bounded recent window but emit nothing (baseline),
    so later runs surface only genuinely new papers. Mutates ``check['new_pmids']`` for mark_seen.
    New papers are rolled up to one finding per gene so the gene-level sweep can't flood the changelog.
    """
    from . import literature

    genes = _watch_genes()
    check["new_pmids"] = []
    if not genes:
        return []
    since = check.get("since") or _days_ago_iso(60)
    seen = _seen_ids("pubmed")
    first = check.get("first_run")
    findings: list[Finding] = []
    new_ids: list[str] = []
    for gene in genes:
        fresh: list = []
        for h in literature.pubmed_search(
                literature._gene_term(gene), mindate=since, retmax=5, gene=gene):
            if h.pmid in seen or h.pmid in new_ids:
                continue
            if not literature._mentions_gene(h, gene):
                continue  # [Gene]-linked but never names the gene in title/abstract — drop as noise
            new_ids.append(h.pmid)
            fresh.append(h)
        if fresh and not first:  # baseline seeds the seen-set silently; else one finding per gene
            findings.append(_rollup_pubmed_finding(gene, fresh))
    check["new_pmids"] = new_ids
    return findings


# ── LitVar2 variant watcher (papers about the specific variants you carry) ────────
def _litvar_variants(cap: int = 800) -> list[tuple[str, str | None]]:
    """The clinically-notable rsIDs to watch for new papers: anything ClinVar hasn't called plainly
    benign (P/LP, VUS/conflicting, risk/drug-response/protective/association), most-actionable first.
    Variant-centric — far higher signal than gene-level free-text, and it scales like ClinVar/GWAS."""
    with connect(read_only=True) as con:
        try:
            rows = con.execute(
                "SELECT DISTINCT rsid, gene, clnsig FROM variants "
                "WHERE rsid IS NOT NULL AND clnsig IS NOT NULL AND lower(clnsig) NOT LIKE '%benign%' "
                "AND (lower(clnsig) LIKE '%pathogenic%' OR lower(clnsig) LIKE '%uncertain%' "
                "  OR lower(clnsig) LIKE '%conflicting%' OR lower(clnsig) LIKE '%risk%' "
                "  OR lower(clnsig) LIKE '%drug_response%' OR lower(clnsig) LIKE '%protective%' "
                "  OR lower(clnsig) LIKE '%association%')"
            ).fetchall()
        except Exception:  # noqa: BLE001
            rows = []

    def rank(clnsig: str | None) -> int:
        s = (clnsig or "").lower()
        if "pathogenic" in s and "conflicting" not in s:
            return 0
        if "conflicting" in s or "uncertain" in s:
            return 1
        return 2  # risk_factor / drug_response / protective / association

    rows.sort(key=lambda r: rank(r[2]))
    out: list[tuple[str, str | None]] = []
    seen: set[str] = set()
    for rsid, gene, _ in rows:
        if rsid not in seen:
            seen.add(rsid)
            out.append((rsid, gene))
    return out[:cap]


def check_litvar(man: dict) -> dict:
    """LitVar has no 'release' — novelty is handled by the seen-PMID dedup, like PubMed."""
    prev = manifest.get(man, "litvar")
    return {"version": manifest.now_iso(), "first_run": not prev, "changed": True,
            "url": "https://www.ncbi.nlm.nih.gov/research/litvar2/"}


# watch_seen_ids source key for "this rsID has been watched before" (distinct from the PMID key).
_LITVAR_RSID_SOURCE = "litvar_rsid"


def _litvar_findings(check: dict) -> list[Finding]:
    """New papers about the specific variants you carry (LitVar2 rsID→literature), deduped by PMID.

    Baselines are per-rsID, not just per-run: the watch set is "every variant ClinVar hasn't called
    benign", so an rsID that *enters* it (a VUS label lands on a variant you've always carried) has
    an entirely unseen back-catalog. Emitting that as "new papers" dumped 10–19 old citations at a
    time (KMT2C, HBG2). A newly-watched rsID now seeds its PMIDs silently, exactly like the first
    run; only papers that appear on an already-watched rsID surface. A store from before this
    existed has PMIDs but no rsID history — those rsIDs are backfilled as watched rather than
    silenced for a week. Mutates ``check['new_pmids']`` / ``check['new_rsids']`` for mark_seen."""
    from . import literature

    variants = _litvar_variants()
    check["new_pmids"] = []
    check["new_rsids"] = []
    if not variants:
        return []
    seen = _seen_ids("litvar")
    seen_rsids = _seen_ids(_LITVAR_RSID_SOURCE)
    first = check.get("first_run")
    legacy = not seen_rsids and bool(seen)  # ran before per-rsID baselining: treat all as watched
    new: dict[str, tuple[str, str | None]] = {}  # pmid -> (rsid, gene) — only on watched rsIDs
    seeded: list[str] = []                        # PMIDs on newly-watched rsIDs (silent)
    new_rsids: list[str] = []
    for rsid, gene in variants:
        watched = legacy or rsid in seen_rsids
        if rsid not in seen_rsids:
            new_rsids.append(rsid)  # newly watched, or a legacy backfill — tracked from now on
        for pmid in literature.litvar_pmids(rsid):
            if pmid in seen or pmid in new or pmid in seeded:
                continue
            if watched:
                new[pmid] = (rsid, gene)
            else:
                seeded.append(pmid)
    check["new_pmids"] = list(new) + seeded
    check["new_rsids"] = new_rsids
    check["seeded_rsids"] = 0 if legacy else len(new_rsids)
    if first or not new:
        return []  # baseline: record the seen-set, emit nothing
    meta = literature.fetch_pubmed_meta(list(new))
    findings: list[Finding] = []
    for pmid, (rsid, gene) in new.items():
        h = meta.get(pmid)
        title = (h.title if h else "") or "(title unavailable)"
        snippet = ((h.abstract[:300] + "…") if h and len(h.abstract) > 300 else (h.abstract if h else "")) \
            or f"New paper mentioning {rsid}."
        label = rsid + (f" ({gene})" if gene else "")
        findings.append(Finding(
            source="litvar", kind="new_study", tier="info", gene=gene, rsid=rsid,
            title=f"New paper on {label}: {title[:150]}", detail=snippet,
            url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"))
    return findings


# ── ClinGen gene-disease validity watcher (the gene itself becoming disease-relevant) ─
_CARRIED_LABEL = {"plp": "a pathogenic/likely-pathogenic", "vus": "an uncertain-significance",
                  "predicted": "a predicted-damaging"}


def _clingen_watch_genes() -> dict[str, str]:
    """Genes where the genome carries a NON-BENIGN variant, mapped to what it carries
    (plp > vus > predicted). This is the only scope where a gene-disease change is meaningful:
    a gene gaining a definitive disease link matters if you carry an uncertain variant in it, and
    is pure noise if you carry only a benign one (which is true of most of your ~30k genes)."""
    status: dict[str, str] = {}
    with connect(read_only=True) as con:
        def q(sql: str) -> list[str]:
            try:
                return [g for (g,) in con.execute(sql).fetchall() if g]
            except Exception:  # noqa: BLE001
                return []
        # Assign weakest → strongest so the strongest evidence wins the label.
        for g in q("SELECT DISTINCT gene FROM variants WHERE am_class LIKE '%pathogenic%'"):
            status[g.upper()] = "predicted"
        for g in q("SELECT DISTINCT gene FROM variants WHERE lower(clnsig) LIKE '%uncertain%' "
                   "OR lower(clnsig) LIKE '%conflicting%'"):
            status[g.upper()] = "vus"
        for g in q("SELECT DISTINCT gene FROM variants WHERE lower(clnsig) LIKE '%pathogenic%' "
                   "AND lower(clnsig) NOT LIKE '%benign%' AND lower(clnsig) NOT LIKE '%conflicting%'"):
            status[g.upper()] = "plp"
    return status


def _snapshot_clingen(path: Path, genes: set[str]) -> dict:
    """ClinGen assertions for the watched genes, keyed by (gene, MONDO id)."""
    from . import clingen

    return {a.key: a for a in clingen.parse(path) if a.gene.upper() in genes}


def classify_clingen_delta(prev: dict, cur: dict, status: dict[str, str]) -> list[Finding]:
    """New or changed gene-disease validity for genes you carry a notable variant in. Pure — no I/O.

    Surfaces: a gene newly *established* as disease-causing (Definitive/Strong/Moderate), an
    existing link *strengthened*, or one *refuted/disputed*. Tiered by how notable your variant in
    that gene is (P/LP or VUS → moderate; predicted-only → weak). It deliberately ignores Limited
    and unchanged assertions — the signal is the gene's disease status *changing*.
    """
    from . import clingen

    findings: list[Finding] = []
    for key, a in cur.items():
        st = status.get(a.gene.upper())
        if st is None:
            continue
        carried = _CARRIED_LABEL.get(st, "a")
        tier = "moderate" if st in ("plp", "vus") else "weak"
        p = prev.get(key)
        if p is None and a.classification in clingen.ESTABLISHED:
            findings.append(Finding(
                source="clingen", kind="new_gene_disease", tier=tier, gene=a.gene,
                title=f"{a.gene} newly linked to {a.disease} (ClinGen: {a.classification})",
                detail=(f"ClinGen established {a.gene}–{a.disease} ({a.moi}, {a.classification}). "
                        f"You carry {carried} variant in {a.gene} — worth re-evaluating it in light "
                        f"of this."),
                new_value=a.classification, release=(a.date or "")[:10], url=a.url))
        elif p is not None and p.classification != a.classification:
            if a.classification in clingen.ESTABLISHED and a.rank > p.rank:
                findings.append(Finding(
                    source="clingen", kind="validity_strengthened", tier=tier, gene=a.gene,
                    title=f"{a.gene}–{a.disease} strengthened to {a.classification} (ClinGen)",
                    detail=(f"Gene-disease validity rose {p.classification} → {a.classification}. "
                            f"You carry {carried} variant in {a.gene}."),
                    old_value=p.classification, new_value=a.classification,
                    release=(a.date or "")[:10], url=a.url))
            elif a.classification in clingen.REFUTING and a.rank < p.rank:
                findings.append(Finding(
                    source="clingen", kind="validity_refuted", tier=tier, gene=a.gene,
                    title=f"{a.gene}–{a.disease} downgraded to {a.classification} (ClinGen)",
                    detail=(f"A prior gene-disease link is now {a.classification} "
                            f"({p.classification} → {a.classification}) — relevant because you carry "
                            f"{carried} variant in {a.gene}."),
                    old_value=p.classification, new_value=a.classification,
                    release=(a.date or "")[:10], url=a.url))
    return findings


def check_clingen(man: dict) -> dict | None:
    """Probe ClinGen's Last-Modified/ETag. Returns {version, url, changed} or None on failure."""
    stamp = _http_stamp(download.CLINGEN_URL)
    if not stamp:
        return None
    prev = manifest.get(man, "clingen")
    return {"version": stamp, "url": download.CLINGEN_URL, "changed": stamp != prev.get("version")}


def _reanalyze_clingen() -> list[Finding]:
    """Snapshot current gene-disease validity for your notable genes → re-download → diff."""
    genes = _clingen_watch_genes()
    if not genes:
        console.print("ClinGen: no genes with a notable variant to watch — skipping.")
        return []
    csv_path = settings.annotations_dir / "clingen" / "gene-disease-summary.csv"
    prev = _snapshot_clingen(csv_path, set(genes)) if csv_path.exists() else None
    csv_path.unlink(missing_ok=True)   # force a fresh download
    download.setup_clingen()
    cur = _snapshot_clingen(csv_path, set(genes))
    if prev is None:
        console.print(f"ClinGen baseline recorded ({len(cur):,} assertions on {len(genes):,} "
                      f"notable genes).")
        return []
    findings = classify_clingen_delta(prev, cur, genes)
    console.print(f"ClinGen: {len(findings)} gene-disease change(s) on genes you carry a notable "
                  f"variant in (prev {len(prev):,} → now {len(cur):,} assertions).")
    return findings


# ── Roll-ups: keep the changelog readable (pure; unit-testable) ───────────────────
# Three kinds of entry are individually meaningless and arrive by the hundred or thousand: new GWAS
# associations (a big paper adds hundreds at once), ClinVar relabels between shades of benign, and
# the two legacy kinds older stores still hold (per-paper PubMed rows, per-guideline CPIC version
# bumps). Left as one row each they bury the handful of entries that matter and blow through any
# page size. ``condense`` turns each group into one line that carries its count in ``n``.
def _benign_side(sig: str | None) -> bool:
    """No classification, or a benign / likely-benign one (nothing uncertain, conflicting or pathogenic)."""
    if not sig:
        return True
    s = sig.lower()
    return "benign" in s and not any(w in s for w in ("pathogenic", "conflicting", "uncertain"))


def _gwas_trait(f: Finding) -> str:
    """The trait of a per-association GWAS finding (its title is "rsID ↔ trait — you carry …")."""
    t = f.title.split(" ↔ ", 1)[-1]
    return t.rsplit(" — you carry", 1)[0].strip() or "unspecified trait"


def _top(counts: dict[str, int], k: int) -> list[tuple[str, int]]:
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:k]


def _rollup_gwas(group: list[Finding]) -> list[Finding]:
    """One line per paper: "N new associations at variants you carry — trait (+k more traits)"."""
    by_paper: dict[str | None, list[Finding]] = {}
    for f in group:
        by_paper.setdefault(f.release, []).append(f)
    out: list[Finding] = []
    for pmid, fs in by_paper.items():
        traits: dict[str, int] = {}
        for f in fs:
            traits[_gwas_trait(f)] = traits.get(_gwas_trait(f), 0) + 1
        top = _top(traits, 6)
        n_variants = len({f.rsid for f in fs if f.rsid})
        lead = top[0][0]
        more = f" (+{len(traits) - 1} more trait{'s' if len(traits) > 2 else ''})" if len(traits) > 1 else ""
        n = len(fs)
        # Kept short (the caveat lives in the tool's note) and free of rsIDs: a roll-up can't be
        # filtered per-variant, so naming variants here could leak one a holdback is hiding.
        detail = ("Traits: " + "; ".join(f"{t} ({c})" for t, c in top)
                  + (f"; … {len(traits) - len(top)} more" if len(traits) > len(top) else "")
                  + f". {n_variants} variant{'s' if n_variants != 1 else ''}.")
        out.append(Finding(
            source="gwas", kind="new_associations", tier="weak", n=n,
            title=f"{n} new GWAS association{'s' if n != 1 else ''} at variants you carry — {lead}{more}",
            detail=detail[:400], release=pmid, new_value=str(n),
            url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else None))
    return sorted(out, key=lambda f: -f.n)


def _rollup_benign(group: list[Finding]) -> Finding:
    moves: dict[str, int] = {}
    for f in group:
        k = f"{f.old_value or 'unclassified'} → {f.new_value or 'unclassified'}"
        moves[k] = moves.get(k, 0) + 1
    n = len(group)
    return Finding(
        source="clinvar", kind="benign_relabels", tier="info", n=n,
        title=f"{n} variant{'s' if n != 1 else ''} you carry relabelled within ClinVar's benign range",
        detail=("; ".join(f"{k} ({c})" for k, c in _top(moves, 5))
                + ". No change in meaning — nothing here became uncertain, conflicting or pathogenic.")[:700],
        new_value=str(n))


def condense(findings: list[Finding]) -> list[Finding]:
    """Roll high-volume, low-signal findings up to one line per group. Pure — no I/O.

    Everything that can matter individually passes through untouched: any ClinVar change touching
    an uncertain, conflicting or pathogenic classification; ClinGen; LitVar; real CPIC changes."""
    out: list[Finding] = []
    gwas: list[Finding] = []
    benign: list[Finding] = []
    cpic_bumps: list[Finding] = []
    papers: dict[str, list[Finding]] = {}
    for f in findings:
        if f.source == "gwas" and f.kind == "new_association":
            gwas.append(f)
        elif (f.source == "clinvar" and f.kind == "reclassified"
              and _benign_side(f.old_value) and _benign_side(f.new_value)):
            benign.append(f)
        elif f.source == "cpic" and f.kind == "guideline_update":   # legacy: a version bump, not a change
            cpic_bumps.append(f)
        elif f.source == "pubmed" and f.kind == "new_study" and f.gene:  # legacy: one row per paper
            papers.setdefault(f.gene, []).append(f)
        else:
            out.append(f)
    out += _rollup_gwas(gwas)
    if benign:
        out.append(_rollup_benign(benign))
    if cpic_bumps:
        n = len(cpic_bumps)
        out.append(Finding(
            source="cpic", kind="release", tier="info", n=n,
            title=f"CPIC database release — {n} guideline record(s) re-versioned",
            detail="CPIC re-versions every guideline at each release. Recorded before Locus compared "
                   "the recommendations themselves, so whether any guidance changed is not known."))
    for gene, fs in papers.items():
        n = len(fs)
        out.append(Finding(
            source="pubmed", kind="new_studies", tier="info", gene=gene, n=n,
            title=f"{n} new genetics paper{'s' if n != 1 else ''} on {gene}",
            detail=("Most recent: " + " | ".join(f.title[:120] for f in fs[:5]))[:600],
            release=fs[0].release, url=fs[0].url))
    return out


_RAW_TABLE = "watch_findings_raw"


def rebuild_changelog(*, dry_run: bool = False) -> dict:
    """One-off: re-derive the stored changelog under the roll-up rules, losing nothing.

    The first time, every existing row is copied to ``watch_findings_raw`` (the archive — never
    modified afterwards). The changelog is then rebuilt run by run from that archive with the same
    ``condense`` a live refresh uses, dropping GWAS associations already reported in an earlier run,
    and ``association_first_seen`` is seeded from it. Rows written after the archive was taken are
    already condensed and are kept as they are. Safe to run again. Returns before/after counts."""
    from . import holdback

    fields = [c for c in load._FINDING_COLS if c != "ts"]
    with holdback.bypass(), connect(read_only=False) as con:
        load.ensure_changelog_schema(con)
        con.execute("BEGIN")
        try:
            has_raw = con.execute("SELECT count(*) FROM information_schema.tables WHERE table_name = ?",
                                  [_RAW_TABLE]).fetchone()[0]
            if not has_raw:
                con.execute(f"CREATE TABLE {_RAW_TABLE} AS SELECT * FROM watch_findings")
            before = con.execute("SELECT count(*) FROM watch_findings").fetchone()[0]
            cutoff = con.execute(f"SELECT max(ts) FROM {_RAW_TABLE}").fetchone()[0]
            raw = con.execute(f"SELECT {', '.join(load._FINDING_COLS)} FROM {_RAW_TABLE} ORDER BY ts").fetchall()

            by_run: dict[str, list[Finding]] = {}
            for ts, *vals in raw:
                kw = dict(zip(fields, vals, strict=True))
                kw["n"] = kw["n"] or 1
                kw["detail"] = kw["detail"] or ""
                by_run.setdefault(ts, []).append(Finding(**kw))

            rows: list[tuple] = []
            first_seen: dict[tuple, tuple] = {}   # (rsid, trait) -> (chrom, pos, ts)
            repeats = 0
            for ts in sorted(by_run):
                keep: list[Finding] = []
                for f in by_run[ts]:
                    if f.source == "gwas" and f.kind == "new_association":
                        key = (f.rsid, _gwas_trait(f))
                        if key in first_seen:
                            repeats += 1
                            continue
                        first_seen[key] = (f.chrom, f.pos, ts)
                    keep.append(f)
                rows += [f.row(ts) for f in condense(keep)]

            if cutoff is not None:
                con.execute("DELETE FROM watch_findings WHERE ts <= ?", [cutoff])
            load.append_findings(con, rows)
            if not con.execute("SELECT count(*) FROM association_first_seen").fetchone()[0]:
                if first_seen:
                    con.executemany("INSERT INTO association_first_seen VALUES (?,?,?,?,?)",
                                    [(r, t, c, p, ts) for (r, t), (c, p, ts) in first_seen.items()])
                try:
                    load.mark_associations_seen(None, con)   # everything else carried today = baseline
                except Exception:  # noqa: BLE001 - no associations table yet
                    pass
            seeded = con.execute("SELECT count(*) FROM association_first_seen").fetchone()[0]
            after = con.execute("SELECT count(*) FROM watch_findings").fetchone()[0]
            by_tier = dict(con.execute("SELECT tier, count(*) FROM watch_findings GROUP BY tier").fetchall())
            con.execute("ROLLBACK" if dry_run else "COMMIT")
        except Exception:
            con.execute("ROLLBACK")
            raise
    result = {"archived": len(raw), "before": before, "after": after, "by_tier": by_tier,
              "gwas_repeats_dropped": repeats, "associations_tracked": seeded, "dry_run": dry_run}
    console.print(f"[green]Changelog rebuilt[/]{' (dry-run — nothing written)' if dry_run else ''}: "
                  f"{before:,} → {after:,} lines ({by_tier}); {len(raw):,} original rows kept in "
                  f"`{_RAW_TABLE}`; {repeats:,} repeated GWAS rows dropped; "
                  f"{seeded:,} associations now tracked for first-seen.")
    return result


# ── Orchestrator ─────────────────────────────────────────────────────────────────
ALL_SOURCES = ["clinvar", "pgs", "cpic", "gwas", "pubmed", "litvar", "clingen"]


def _shown(findings: list[Finding]) -> list[Finding]:
    """Findings minus held-back topics. Everything is still STORED (so removing a holdback brings it
    back); only what's written to the report file / printed to the log is filtered."""
    from . import holdback

    spec = holdback.load()
    if not spec:
        return findings
    return [f for f in findings if not holdback.is_held(
        gene=f.gene, rsid=f.rsid, chrom=f.chrom, pos=f.pos, text=f"{f.title} {f.detail}", spec=spec)]


def _write_report(findings: list[Finding], ts: str) -> Path | None:
    findings = _shown(findings)
    if not findings:
        return None
    settings.reports_dir.mkdir(parents=True, exist_ok=True)
    out = settings.reports_dir / "whats_new.md"
    lines = [f"# Locus — what's new ({ts})", ""]
    for tier in TIER_ORDER:
        tf = [f for f in findings if f.tier == tier]
        if not tf:
            continue
        lines.append(f"## {tier.title()} ({len(tf)})")
        for f in tf:
            loc = f" `{f.chrom}:{f.pos}`" if f.chrom else ""
            lines.append(f"- **{f.title}**{loc} — {f.detail}".rstrip(" —"))
        lines.append("")
    out.write_text("\n".join(lines))
    return out


def run(sources: str = "all", *, dry_run: bool = False, force: bool = False) -> list[Finding]:
    """Check sources and re-interpret. Reads the FULL store (held-back topics included) so watching
    and diffing never develop gaps; only the printed digest and the report file are filtered."""
    from . import holdback

    with holdback.bypass():
        return _run(sources, dry_run=dry_run, force=force)


def _run(sources: str = "all", *, dry_run: bool = False, force: bool = False) -> list[Finding]:
    """Check each source, re-interpret what changed, and persist ranked findings.

    sources: subset of {clinvar, pgs, cpic, gwas, pubmed, litvar, clingen} or "all".
    dry_run: probe + report what *would* change; write nothing.
    force:   run the per-source work even if the version looks unchanged.
    """
    requested = ALL_SOURCES if sources in ("all", "") else [s.strip() for s in sources.split(",")]
    man = manifest.load()
    ts = manifest.now_iso()
    console.rule("[bold]locus refresh" + (" (dry-run)" if dry_run else ""))

    findings: list[Finding] = []
    source_updates: list[tuple] = []  # (name, version, url, checksum, changed)
    pgs_new_ids: list[str] = []       # new PGS score IDs to mark seen
    pubmed_new_ids: list[str] = []    # PubMed PMIDs to mark seen (dedup)
    litvar_new_ids: list[str] = []    # LitVar PMIDs to mark seen (dedup)
    litvar_new_rsids: list[str] = []  # rsIDs now baselined (per-variant seen-set)
    cpic_versions: dict | None = None  # per-guideline versions to persist
    cpic_content: dict | None = None   # per-guideline recommendation hashes to persist

    if "clinvar" in requested:
        chk = check_clinvar(man)
        if chk is None:
            console.print("[yellow]ClinVar: probe failed — skipping.[/]")
        else:
            changed = chk["changed"] or force
            state = "NEW" if chk["changed"] else ("unchanged, forced" if force else "unchanged")
            console.print(f"ClinVar: remote {chk['version'][:12]}… ({state})")
            if changed and not dry_run:
                findings += _reanalyze_clinvar()
            elif changed and dry_run:
                findings.append(Finding(
                    source="clinvar", kind="update_available", tier="info",
                    title="ClinVar update available — run `locus refresh` to reanalyze",
                    new_value=chk["version"][:12]))
            source_updates.append(("clinvar", chk["version"], chk["url"], chk["checksum"], chk["changed"]))

    if "pgs" in requested:
        chk = check_pgs(man)
        if chk is None:
            console.print("[yellow]PGS Catalog: probe failed — skipping.[/]")
        else:
            console.print(f"PGS Catalog: release {chk['version']} "
                          f"({'NEW, ' + str(chk['n_new']) + ' scores' if chk['changed'] else 'unchanged'})")
            if chk["changed"]:
                findings += _summarize_pgs(chk)  # pure/cheap — fine to show in dry-run too
                pgs_new_ids = chk["ids"]
            source_updates.append(("pgs_catalog", chk["version"], chk["url"], "", chk["changed"]))

    if "cpic" in requested:
        chk = check_cpic(man)
        if chk is None:
            console.print("[yellow]CPIC: probe failed — skipping.[/]")
        else:
            console.print(f"CPIC: {len(chk['versions'])} guidelines "
                          f"({'NEW' if chk['changed'] else 'unchanged'})")
            findings += _cpic_findings(chk)  # empty unless versions or content moved
            cpic_versions = chk["versions"]
            cpic_content = chk.get("content")
            source_updates.append(("cpic", chk["version"], chk["url"], "", chk["changed"]))

    if "gwas" in requested:
        chk = check_gwas(man)
        if chk is None:
            console.print("[yellow]GWAS Catalog: probe failed — skipping.[/]")
        else:
            changed = chk["changed"] or force
            state = "NEW" if chk["changed"] else ("unchanged, forced" if force else "unchanged")
            console.print(f"GWAS Catalog: {str(chk['version'])[:32]} ({state})")
            if changed and not dry_run:
                findings += _reanalyze_gwas(ts)
            elif changed and dry_run:
                findings.append(Finding(
                    source="gwas", kind="update_available", tier="info",
                    title="GWAS Catalog update available — run `locus refresh` to re-scan carried variants",
                    new_value=str(chk["version"])[:32]))
            source_updates.append(("gwas_catalog", chk["version"], chk["url"], "", chk["changed"]))

    if "pubmed" in requested:
        chk = check_pubmed(man)
        if dry_run:
            console.print("PubMed: [dim]dry-run — would search recent papers for your notable genes.[/]")
        else:
            pf = _pubmed_findings(chk)
            findings += pf
            pubmed_new_ids = chk.get("new_pmids", [])
            tag = " (baseline seeded)" if chk.get("first_run") and pubmed_new_ids else ""
            console.print(f"PubMed: {len(pf)} new paper finding(s){tag}")
        source_updates.append(("pubmed", chk["version"], chk["url"], "", True))

    if "litvar" in requested:
        chk = check_litvar(man)
        if dry_run:
            console.print("LitVar: [dim]dry-run — would scan the literature for the variants you carry.[/]")
        else:
            lf = _litvar_findings(chk)
            findings += lf
            litvar_new_ids = chk.get("new_pmids", [])
            litvar_new_rsids = chk.get("new_rsids", [])
            if chk.get("first_run") and litvar_new_ids:
                tag = " (baseline seeded)"
            elif chk.get("seeded_rsids"):
                tag = f" ({chk['seeded_rsids']} newly-watched variant(s) baselined silently)"
            else:
                tag = ""
            console.print(f"LitVar: {len(lf)} new variant-paper finding(s){tag}")
        source_updates.append(("litvar", chk["version"], chk["url"], "", True))

    if "clingen" in requested:
        chk = check_clingen(man)
        if chk is None:
            console.print("[yellow]ClinGen: probe failed — skipping.[/]")
        else:
            changed = chk["changed"] or force
            state = "NEW" if chk["changed"] else ("unchanged, forced" if force else "unchanged")
            console.print(f"ClinGen: {str(chk['version'])[:32]} ({state})")
            if changed and not dry_run:
                findings += _reanalyze_clingen()
            elif changed and dry_run:
                findings.append(Finding(
                    source="clingen", kind="update_available", tier="info",
                    title="ClinGen update available — run `locus refresh` to re-scan gene-disease validity",
                    new_value=str(chk["version"])[:32]))
            source_updates.append(("clingen", chk["version"], chk["url"], "", chk["changed"]))

    # Roll the high-volume, low-signal kinds up to one line each, then rank strongest-first.
    raw_count = len(findings)
    findings = condense(findings)
    findings.sort(key=lambda f: TIER_ORDER.index(f.tier) if f.tier in TIER_ORDER else len(TIER_ORDER))
    _print_digest(findings, dry_run)

    if dry_run:
        console.print("[dim]dry-run: no changes written.[/]")
        return findings

    # Persist: manifest (source of truth) + sources table + findings + report.
    for name, version, url, checksum, changed in source_updates:
        manifest.record(man, name, version=version, url=url, checksum=checksum, changed=changed)
    if cpic_versions is not None:  # persist the per-guideline version map for precise diffs
        man.setdefault("cpic", {})["versions"] = cpic_versions
    if cpic_content:  # only overwrite when fetched — a failed fetch keeps the last known content
        man.setdefault("cpic", {})["content"] = cpic_content
    manifest.save(man)
    with connect(read_only=False) as con:
        for name, version, url, checksum, _changed in source_updates:
            entry = manifest.get(man, name)
            load.upsert_source(con, name, version=version, url=url, checksum=checksum,
                               license=entry.get("license", ""),
                               last_checked=entry.get("last_checked", ts),
                               last_updated=entry.get("last_updated", ts))
        load.append_findings(con, [f.row(ts) for f in findings])
        # Mark new PGS IDs seen so Phase 2's suggest-only watcher can diff later.
        load.mark_seen(con, "pgs_catalog", pgs_new_ids)
        # Mark PubMed + LitVar PMIDs seen so we never re-surface the same paper.
        load.mark_seen(con, "pubmed", pubmed_new_ids)
        load.mark_seen(con, "litvar", litvar_new_ids)
        load.mark_seen(con, _LITVAR_RSID_SOURCE, litvar_new_rsids)
    report = _write_report(findings, ts)
    if report:
        console.print(f"[green]Wrote changelog[/] → {report}")
    console.print(f"[green]Refresh complete[/] — {len(findings)} changelog line(s) "
                  f"covering {raw_count} new finding(s).")
    return findings


def _print_digest(findings: list[Finding], dry_run: bool) -> None:
    findings = _shown(findings)
    if not findings:
        console.print("[green]Nothing new.[/]")
        return
    verb = "Would surface" if dry_run else "New"
    console.print(f"\n[bold]{verb} ({len(findings)}):[/]")
    for f in findings:
        tag = {"strong": "[red]", "moderate": "[yellow]", "weak": "[dim]", "info": "[cyan]"}.get(f.tier, "")
        console.print(f"  {tag}[{f.tier}][/] {f.title}")
