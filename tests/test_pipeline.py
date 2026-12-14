"""End-to-end pipeline test on a synthetic genome (no downloads, no real data).

Builds the fixture, runs ingest → ClinVar annotate → load, and asserts the
tricky transforms: NON_REF blocks dropped, multiallelics split, the homopolymer
indel left-aligned, and ClinVar clinical filtering.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _have(tool: str) -> bool:
    from shutil import which

    return which(tool) is not None


pytestmark = pytest.mark.skipif(
    not (_have("bcftools") and _have("samtools") and _have("bgzip")),
    reason="requires bcftools/samtools/htslib on PATH",
)


@pytest.fixture()
def genome(tmp_path: Path):
    """Build the synthetic fixture under tmp and point Locus at it.

    Mutates the shared ``settings`` singleton in place (rather than env+reload) so
    every module that did ``from .config import settings`` sees the same paths.
    """
    base = tmp_path / "data"
    subprocess.run([sys.executable, str(ROOT / "scripts" / "make_fixture.py"), str(base)], check=True)
    from locus.config import settings

    settings.data_dir = base
    settings.db_path = base / "locus.duckdb"
    return base


def _synthetic_clinvar(base: Path) -> None:
    ann = base / "annotations"
    ann.mkdir(parents=True, exist_ok=True)
    vcf = ann / "clinvar.chr.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.1\n"
        '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="">\n'
        '##INFO=<ID=CLNDN,Number=.,Type=String,Description="">\n'
        '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr21\t5\t12345\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNDN=Test_disease;GENEINFO=TESTGENE:1\n"
        "chr21\t7\t12346\tG\tT\t.\t.\tCLNSIG=Benign;GENEINFO=TESTGENE:1\n"
    )
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["bcftools", "index", "-f", "-t", str(ann / "clinvar.chr.vcf.gz")], check=True)


def ingest_and_clinvar(base: Path) -> None:
    """Ingest the fixture and stage a synthetic ClinVar so annotate has something to join."""
    from locus import ingest
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    _synthetic_clinvar(base)


def test_ingest_load_query(genome, monkeypatch):
    from locus import annotate, ingest, load, queries
    from locus.config import settings

    # Ingest: gVCF -> normalized sites VCF.
    ingest.run(settings.genome_dir, normalize=True)

    # ClinVar annotate (synthetic DB).
    _synthetic_clinvar(genome)
    annotate.run(steps="clinvar")

    # Load into DuckDB.
    load.run()

    # 5 variant records: chr21 SNV(5), split multiallelic(7 x2), left-aligned indel(8),
    # plus the hemizygous chrX SNV(5).
    ov = queries.overview()
    assert ov["variants"] == 5
    assert ov["clinvar_annotated"] == 2

    # Indel was left-aligned from pos 11 (AA>A) to pos 8 (TA>T).
    page = queries.lookup_by_region("chr21:8")
    assert any(v.ref == "TA" and v.alt == "T" for v in page.hits)

    # rsID preserved.
    assert queries.lookup_by_rsid("rs5000").total == 1

    # Hemizygous chrX call survives ingest->load as a single-allele genotype (not NULL), the whole
    # point of the haploid fix; the dossier labels it hemizygous rather than leaving zygosity blank.
    x = queries.lookup_by_rsid("rsX0001")
    assert x.total == 1 and x.hits[0].gt == "1"
    assert queries._zygosity(x.hits[0].gt) == "hemizygous-alternate"

    # Clinical findings default to pathogenic only (Benign excluded).
    cf = queries.clinical_findings()
    assert cf.total == 1
    assert cf.hits[0].clnsig == "Pathogenic"
    assert cf.hits[0].gene == "TESTGENE"

    # Gene lookup picks up both TESTGENE rows.
    assert queries.lookup_by_gene("TESTGENE").total == 2


def test_sql_guard_blocks_mutations(genome):
    from locus import annotate, ingest, load, queries
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    _synthetic_clinvar(genome)
    annotate.run(steps="clinvar")
    load.run()

    with pytest.raises(ValueError):
        queries.run_sql("DROP TABLE variants")
    with pytest.raises(ValueError):
        queries.run_sql("UPDATE variants SET pos = 0")
    # A legitimate read works.
    assert queries.run_sql("SELECT count(*) FROM variants")["rows"][0][0] == 5


def test_noncprefixed_bcftools_gvcf(tmp_path):
    """A sequencing.com-style gVCF: non-chr contigs + ALT='.' hom-ref blocks.

    Ingest must canonicalize contigs to chr-prefixed and drop the hom-ref blocks.
    """
    from locus import artifacts, ingest
    from locus.config import settings

    base = tmp_path / "data"
    genome = base / "genome"
    genome.mkdir(parents=True)
    vcf = genome / "Sample.snp-indel.genome.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38.p13\n"
        "##contig=<ID=21,length=300>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "21\t100\t.\tA\t.\t50\tPASS\tEND=110\tGT\t0/0\n"   # hom-ref block -> dropped
        "21\t120\trs1\tC\tG\t50\tPASS\t.\tGT\t0/1\n"        # real SNV -> chr21
        "21\t130\t.\tG\tT,A\t50\tPASS\t.\tGT\t1/2\n"        # multiallelic -> splits to 2
    )
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-p", "vcf", str(genome / "Sample.snp-indel.genome.vcf.gz")], check=True)

    settings.data_dir = base
    settings.db_path = base / "locus.duckdb"

    info = ingest.run(genome, normalize=False)  # no reference needed to test rename + block drop
    assert info.chr_prefixed is False  # input detected as non-prefixed
    assert info.is_gvcf is True        # ALT='.' + END blocks detected as gVCF

    out = subprocess.run(
        ["bcftools", "view", "-H", str(artifacts.sites_vcf())], capture_output=True, text=True
    ).stdout.splitlines()
    assert len(out) == 3  # SNV + two split multiallelic alleles
    assert all(r.startswith("chr21\t") for r in out)  # contigs canonicalized
    assert not any(r.split("\t")[4] == "." for r in out)  # no hom-ref blocks left


def test_ingest_survives_offreference_contigs_and_ref_mismatch(tmp_path):
    """Real sequencing.com gVCFs carry ~2,000 alt/decoy contigs the no-alt reference lacks, plus the
    odd REF=N where the reference has a base. Either used to abort `bcftools norm -f` outright."""
    from locus import ingest
    from locus.vcfutils import chr_rename_map, write_rename_file

    seq = "ACGT" * 75  # 300 bp chr21
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr21\n" + seq + "\n")
    subprocess.run(["bgzip", "-f", str(fa)], check=True)
    ref = tmp_path / "ref.fa.gz"
    subprocess.run(["samtools", "faidx", str(ref)], check=True)

    vcf = tmp_path / "S.snp-indel.genome.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=21,length=300>\n"
        "##contig=<ID=22_KI270879v1_alt,length=1000>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"21\t10\t.\t{seq[9]}\tT\t50\tPASS\t.\tGT\t0/1\n"        # good SNV -> kept
        "21\t21\t.\tN\tC\t50\tPASS\t.\tGT\t0/1\n"                # REF=N, ref has A -> dropped, not fatal
        "22_KI270879v1_alt\t500\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"  # off-reference contig -> skipped
    )
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    gvcf = tmp_path / "S.snp-indel.genome.vcf.gz"
    subprocess.run(["tabix", "-p", "vcf", str(gvcf)], check=True)
    rename = write_rename_file(chr_rename_map(["21", "22_KI270879v1_alt"]), tmp_path / "rename.txt")

    dest = tmp_path / "out" / "sites.vcf.gz"
    ingest.gvcf_to_sites(gvcf, ref, dest, normalize=True, rename_file=rename)
    rows = subprocess.run(["bcftools", "view", "-H", str(dest)], capture_output=True, text=True).stdout.splitlines()
    assert [r.split("\t")[:2] for r in rows] == [["chr21", "10"]]


def test_java_home_never_the_macos_stub(tmp_path):
    """JAVA_HOME=/usr (the stub's parent.parent) makes Apple's /usr/bin/java hang — never export it."""
    from locus import shell

    assert shell.java_home("/usr/bin/java") is None
    assert shell.java_home(None) is None
    jdk = tmp_path / "jdk"
    (jdk / "bin").mkdir(parents=True)
    (jdk / "bin" / "java").write_text("")
    assert shell.java_home(str(jdk / "bin" / "java")) == str(jdk.resolve())


def test_java_candidates_prefer_java_home(tmp_path, monkeypatch):
    """An explicit $JAVA_HOME (e.g. Homebrew's keg-only openjdk) beats whatever `java` is on PATH."""
    from locus import shell

    monkeypatch.setenv("JAVA_HOME", str(tmp_path / "jdk"))
    cands = shell._java_candidates()
    assert cands[0] == str(tmp_path / "jdk" / "bin" / "java")


def test_structural_overlap_chr_canonicalized(genome):
    """CNV/SV ship non-chr-prefixed ('21'); the loader must canonicalize to 'chr21'
    so region queries (always chr-prefixed) can match. Regression: this silently
    returned 0 for every region before the fix."""
    from locus import ingest, load, queries
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    load.run()

    ov = queries.overview()
    assert ov["cnv"] >= 1 and ov["sv"] >= 1

    hits = queries.structural_overlap("chr21:1-60")
    assert len(hits) >= 2, "structural_overlap must find the fixture CNV + SV"
    assert all(h.chrom == "chr21" for h in hits)  # contigs canonicalized at load
    assert {"cnv", "sv"} <= {h.kind for h in hits}


def test_mcp_stdio_tools_respond(genome):
    """End-to-end over the real stdio MCP path a client (Claude) uses: list tools,
    then call the two handlers that were reported timing out. Guards against both
    the structural chr-prefix bug and any future serialization/hang regression."""
    import asyncio
    import os

    from locus import ingest, load
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    load.run()

    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    env = {**os.environ, "LOCUS_DATA_DIR": str(genome)}
    params = StdioServerParameters(command=sys.executable, args=["-m", "locus.mcp_server"], env=env)

    async def _run():
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await asyncio.wait_for(session.initialize(), timeout=30)
                tools = await asyncio.wait_for(session.list_tools(), timeout=30)
                by_name = {t.name: t for t in tools.tools}
                assert {"structural_variants", "polygenic_risk", "genome_overview", "big_five"} <= set(by_name)
                assert {"scores", "caveat"} <= set(by_name["big_five"].outputSchema["properties"])

                # These two must expose a named object output schema, NOT FastMCP's
                # generic {"result": [...]} list wrapper, which strict clients won't
                # dispatch a call against (the original hang).
                assert set(by_name["structural_variants"].outputSchema["properties"]) == {"total", "hits"}
                assert list(by_name["polygenic_risk"].outputSchema["properties"]) == ["scores"]

                # The handler that was effectively broken: must return >0 hits now.
                sv = await asyncio.wait_for(
                    session.call_tool("structural_variants", {"region": "chr21:1-60"}), timeout=30
                )
                assert not sv.isError
                assert sv.structuredContent["total"] >= 2
                assert len(sv.structuredContent["hits"]) >= 2

                # Must respond promptly without hanging (empty is fine on the fixture,
                # which has no ancestry/PGS step).
                pr = await asyncio.wait_for(session.call_tool("polygenic_risk", {}), timeout=30)
                assert not pr.isError
                assert isinstance(pr.structuredContent["scores"], list)

    asyncio.run(_run())


def test_region_parsing():
    from locus.queries import parse_region

    assert parse_region("chr7:117,480,000-117,670,000") == ("chr7", 117480000, 117670000)
    assert parse_region("7:55050000") == ("chr7", 55050000, 55050000)
    with pytest.raises(ValueError):
        parse_region("not-a-region")


def test_classify_clinvar_delta():
    """ClinVar reanalysis diff: newly-pathogenic (tiered by review status), reclassified,
    de-pathogenized, and withdrawn. Pure function — no I/O."""
    from locus.refresh import classify_clinvar_delta

    def v(clnsig, rev="criteria_provided,_multiple_submitters,_no_conflicts", gene="G"):
        return {"clnsig": clnsig, "clnrevstat": rev, "gene": gene, "rsid": "rs1", "clndn": "Some_disease"}

    prev = {
        ("chr1", 100, "A", "G"): v("Benign"),                  # -> becomes pathogenic
        ("chr1", 200, "C", "T"): v("Pathogenic"),              # -> loses pathogenic (depathogenized)
        ("chr1", 250, "C", "A"): v("Benign"),                  # -> Benign->VUS (true reclassified)
        ("chr1", 300, "G", "A"): v("Likely_pathogenic"),       # -> de-pathogenized
        ("chr1", 400, "T", "C"): v("Pathogenic"),              # -> withdrawn (gone in cur)
        ("chr1", 500, "A", "T"): v("Benign"),                  # -> unchanged, no finding
    }
    cur = {
        ("chr1", 100, "A", "G"): v("Pathogenic", rev="criteria_provided,_single_submitter"),  # 1-star
        ("chr1", 200, "C", "T"): v("Uncertain_significance"),
        ("chr1", 250, "C", "A"): v("Uncertain_significance"),
        ("chr1", 300, "G", "A"): v("Benign"),
        ("chr1", 500, "A", "T"): v("Benign"),
    }
    out = {(f.kind, f.pos): f for f in classify_clinvar_delta(prev, cur)}
    assert out[("newly_pathogenic", 100)].tier == "moderate"   # single-submitter -> 1 star
    assert out[("depathogenized", 200)].tier == "moderate"     # lost pathogenic status
    assert out[("reclassified", 250)].tier == "weak"           # neither side pathogenic
    assert out[("depathogenized", 300)].tier == "moderate"
    assert out[("withdrawn", 400)].tier == "moderate"
    assert not any(f.pos == 500 for f in classify_clinvar_delta(prev, cur))  # unchanged -> nothing

    # Multi-submitter newly-pathogenic is the strong tier.
    strong = classify_clinvar_delta({("chr2", 9, "A", "T"): v("Benign")},
                                     {("chr2", 9, "A", "T"): v("Pathogenic")})
    assert strong[0].kind == "newly_pathogenic" and strong[0].tier == "strong"


def test_whats_new_query(genome):
    """whats_new ranks strongest-first, filters by tier/since, and is empty before refresh."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()

    # No findings yet.
    assert queries.whats_new().total == 0

    rows = [
        ("2026-06-01T00:00:00", "clinvar", "newly_pathogenic", "strong", "chr1", 100,
         "A", "G", "rs1", "BRCA1", "strong one", "", "Benign", "Pathogenic", None, None),
        ("2026-06-10T00:00:00", "pubmed", "new_study", "info", None, None,
         None, None, None, "BRCA1", "info one", "abstract…", None, None, "2026",
         "https://pubmed.ncbi.nlm.nih.gov/999/"),
    ]
    with connect(read_only=False) as con:
        load.append_findings(con, rows)

    # Default scope is the LATEST run only — and it says so, and lists the earlier run.
    latest = queries.whats_new()
    assert latest.total == 1 and latest.findings[0].tier == "info"
    assert "latest" in latest.scope.lower()
    assert [r.ts for r in latest.runs] == ["2026-06-10T00:00:00", "2026-06-01T00:00:00"]
    assert latest.runs[1].strong == 1                 # the earlier strong hit is visible in `runs`

    wn = queries.whats_new(run="all")
    assert wn.total == 2
    assert wn.findings[0].tier == "strong"            # strongest first
    assert wn.counts_by_tier == {"strong": 1, "info": 1}
    assert not wn.truncated and wn.next_offset is None
    assert queries.whats_new(run="all", tier="strong").total == 1
    assert queries.whats_new(run="2026-06-01").total == 1    # one run, by date prefix
    assert queries.whats_new(since="2026-06-05").total == 1  # only the info one
    assert queries.whats_new(run="all", source="pubmed").total == 1
    # v4 `url` column round-trips (clickable citation on PubMed/GWAS findings).
    info = queries.whats_new(run="all", tier="info").findings[0]
    assert info.url == "https://pubmed.ncbi.nlm.nih.gov/999/" and info.n == 1


def test_whats_new_never_hides_a_partial_view(genome):
    """Paging is explicit: totals and groups cover the whole match, `truncated`/`showing` flag a
    partial page, and the first page always carries every strong + moderate line."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    ts = "2026-07-01T03:00:00"

    def row(tier, i, n=1):
        return (ts, "gwas" if tier == "weak" else "clinvar", f"k_{tier}", tier, None, None, None, None,
                None, None, f"{tier} {i}", "", None, None, None, None, n)

    rows = ([row("moderate", i) for i in range(5)] + [row("weak", i, n=10) for i in range(8)]
            + [row("info", i) for i in range(4)])
    with connect(read_only=False) as con:
        load.append_findings(con, rows)

    page = queries.whats_new(limit=2)
    assert page.total == 17 and page.items == 5 + 80 + 4
    assert page.returned == 5 and all(f.tier == "moderate" for f in page.findings)  # limit raised to fit
    assert page.truncated and page.next_offset == 5 and "12 more" in page.showing
    assert {(g.kind, g.lines, g.items) for g in page.groups} == {
        ("k_moderate", 5, 5), ("k_weak", 8, 80), ("k_info", 4, 4)}
    rest = queries.whats_new(limit=50, offset=page.next_offset)
    assert rest.returned == 12 and not rest.truncated and "everything" in rest.showing
    assert [f.tier for f in rest.findings] == ["weak"] * 8 + ["info"] * 4     # info is reachable
    assert queries.whats_new(tier="info").returned == 4


def test_condense_rolls_up_noise_and_keeps_signal():
    """condense: GWAS per paper, benign-range ClinVar relabels per run, legacy CPIC bumps and
    per-paper PubMed rows per group — and never touches a change that could matter. Pure."""
    from locus.refresh import Finding, classify_gwas_delta, condense

    def a(pmid):
        return {"dosage": 1, "pmid": pmid, "chrom": "chr7", "pos": 9, "or_beta": "1.2", "pval": 1e-12}

    gwas = classify_gwas_delta({}, {
        ("rs1", "height"): a("100"), ("rs2", "height"): a("100"), ("rs3", "bmi"): a("100"),
        ("rs4", "asthma"): a("200")})

    def cv(old, new, kind="reclassified", tier="weak"):
        return Finding(source="clinvar", kind=kind, tier=tier, title=f"G:1 ({old}→{new})",
                       old_value=old, new_value=new)

    keep = [cv("Benign", "Uncertain_significance"),                       # leaves the benign range
            cv("Uncertain_significance", "Conflicting_classifications_of_pathogenicity"),
            cv("Benign", "Pathogenic", kind="newly_pathogenic", tier="strong"),
            Finding(source="litvar", kind="new_study", tier="info", title="paper", rsid="rs9")]
    noise = [cv("Benign", "Benign/Likely_benign"), cv(None, "Likely_benign"), cv("Likely_benign", "Benign")]
    legacy = ([Finding(source="cpic", kind="guideline_update", tier="moderate", title=f"g{i}") for i in range(29)]
              + [Finding(source="pubmed", kind="new_study", tier="info", gene="BRCA1", title=f"p{i}")
                 for i in range(3)])

    out = condense(gwas + keep + noise + legacy)
    for f in keep:
        assert f in out                                                   # untouched, same objects
    roll = {(f.source, f.kind): f for f in out if f not in keep and f.source != "gwas"}
    papers = sorted((f for f in out if f.source == "gwas"), key=lambda f: -f.n)
    assert [(f.kind, f.tier, f.n, f.release) for f in papers] == [
        ("new_associations", "weak", 3, "100"), ("new_associations", "weak", 1, "200")]
    assert "height" in papers[0].title and "+1 more trait" in papers[0].title
    assert "rs1" not in papers[0].detail                                  # no per-variant IDs in a roll-up
    assert papers[0].url == "https://pubmed.ncbi.nlm.nih.gov/100/"
    b = roll[("clinvar", "benign_relabels")]
    assert (b.tier, b.n) == ("info", 3) and "Benign → Benign/Likely_benign (1)" in b.detail
    c = roll[("cpic", "release")]
    assert (c.tier, c.n) == ("info", 29)
    p = roll[("pubmed", "new_studies")]
    assert (p.tier, p.n, p.gene) == ("info", 3, "BRCA1")
    assert len(out) == len(keep) + 2 + 3
    assert condense(out) == out                                           # idempotent


def test_cpic_release_is_not_a_guideline_change():
    """CPIC re-versions every guideline at each release. That alone is one info line; only a
    guideline whose recommendations changed is listed, and it's moderate only for a gene where
    this genome's result isn't the normal one."""
    from locus.refresh import _cpic_findings

    names = {"1": "CYP2C19 and Clopidogrel", "2": "TPMT and Thiopurines", "3": "CFTR and Ivacaftor"}
    genes = {"1": ["CYP2C19"], "2": ["TPMT"], "3": ["CFTR"]}
    status = {"CYP2C19": True, "TPMT": False}        # non-normal CYP2C19, normal TPMT, CFTR not called

    def chk(prev_v, cur_v, prev_c, cur_c):
        return {"prev_versions": prev_v, "versions": cur_v, "names": names, "genes": genes,
                "prev_content": prev_c, "content": cur_c}

    same = {"1": "a", "2": "b", "3": "c"}
    v1, v2 = {"1": 72, "2": 72, "3": 72}, {"1": 73, "2": 73, "3": 73}
    assert _cpic_findings(chk({}, v1, {}, same), status) == []            # first run: baseline only

    bump = _cpic_findings(chk(v1, v2, same, same), status)                # release, nothing changed
    assert [(f.kind, f.tier, f.n) for f in bump] == [("release", "info", 3)]

    real = _cpic_findings(chk(v1, v2, same, {"1": "A2", "2": "B2", "3": "c"}), status)
    by = {f.title.split(": ")[-1]: f for f in real if f.kind == "guideline_changed"}
    assert by["CYP2C19 and Clopidogrel"].tier == "moderate"
    assert by["TPMT and Thiopurines"].tier == "info"
    assert [f.kind for f in real].count("release") == 1 and "2 with changed" in real[-1].title

    # Recommendations couldn't be fetched (content None): no per-guideline claims, and it says so.
    blind = _cpic_findings(chk(v1, v2, same, None), status)
    assert [f.kind for f in blind] == ["release"] and "could not be fetched" in blind[0].detail
    # No baseline for content yet (first run after upgrading): nothing is called "changed".
    assert [f.kind for f in _cpic_findings(chk(v1, v2, {}, same), status)] == ["release"]
    new = _cpic_findings(chk(v1, {**v1, "4": 1}, same, same), status)
    assert [f.kind for f in new] == ["guideline_new"]


def _carried(rsid, trait, pmid="100"):
    from locus import gwas

    return gwas.Carried(rsid=rsid, chrom="chr7", pos=9, risk_allele="T", dosage=1, zygosity="het",
                        trait=trait, mapped_trait=trait, pval=1e-12, or_beta="1.2", pmid=pmid)


def test_gwas_association_is_new_only_once(genome, monkeypatch):
    """An association that drops out of the catalog and comes back is not reported twice, and
    `gwas_associations(new_since=…)` returns the per-variant rows behind a rolled-up line."""
    from locus import ancestry, download, gwas, ingest, load, queries, refresh
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    monkeypatch.setattr(download, "setup_gwas", lambda: settings.annotations_dir / "x.tsv")
    monkeypatch.setattr(gwas, "parse", lambda tsv: [])
    monkeypatch.setattr(ancestry, "stored_superpop", lambda: None)
    carried: list = []
    monkeypatch.setattr(gwas, "compute", lambda assocs, pop: list(carried))

    carried[:] = [_carried("rs1", "height")]
    assert refresh._reanalyze_gwas("2026-01-04T03:00:00") == []           # baseline: silent
    carried[:] = [_carried("rs1", "height"), _carried("rs2", "bmi")]
    assert [f.rsid for f in refresh._reanalyze_gwas("2026-01-11T03:00:00")] == ["rs2"]
    carried[:] = [_carried("rs1", "height")]                              # rs2 drops out…
    assert refresh._reanalyze_gwas("2026-01-18T03:00:00") == []
    carried[:] = [_carried("rs1", "height"), _carried("rs2", "bmi"), _carried("rs3", "asthma")]
    again = refresh._reanalyze_gwas("2026-01-25T03:00:00")                # …and returns with rs3
    assert [f.rsid for f in again] == ["rs3"]

    assert load.known_associations() == {("rs1", "height"), ("rs2", "bmi"), ("rs3", "asthma")}
    page = queries.gwas_associations(new_since="2026-01-20", max_carrier_freq=None)
    assert [h.rsid for h in page.hits] == ["rs3"]
    assert {h.rsid for h in queries.gwas_associations(new_since="2026-01-05", max_carrier_freq=None).hits} \
        == {"rs2", "rs3"}                                                 # the baseline (rs1) is never "new"


def test_rebuild_changelog_archives_then_condenses(genome):
    """The one-off rebuild keeps every original row in watch_findings_raw, re-derives the changelog
    run by run, drops GWAS rows repeated across runs, seeds first-seen, and is safe to re-run."""
    from locus import ingest, load, queries, refresh
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    load.write_associations([_carried("rs1", "height"), _carried("rs5", "bmi")])

    def g(ts, rsid, trait, pmid="100"):
        return (ts, "gwas", "new_association", "weak", "chr7", 9, None, None, rsid, None,
                f"{rsid} ↔ {trait} — you carry 1 risk allele(s)", "d", None, "1.2", pmid,
                f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/")

    def other(ts, source, kind, tier, title, old=None, new=None):
        return (ts, source, kind, tier, "chr1", 5, "A", "G", None, "GENE", title, "", old, new, None, None)

    r1, r2 = "2026-08-02T03:00:00", "2026-08-09T03:00:00"
    old_rows = (
        [g(r1, "rs1", "height"), g(r1, "rs2", "height"), g(r1, "rs3", "bmi", "200")]
        + [other(r1, "clinvar", "newly_pathogenic", "strong", "GENE:5 now Pathogenic", "Benign", "Pathogenic")]
        + [g(r2, "rs1", "height"), g(r2, "rs4", "asthma")]                # rs1 is a repeat of run 1
        + [other(r2, "cpic", "guideline_update", "moderate", f"CPIC guideline updated: g{i}") for i in range(29)]
        + [other(r2, "clinvar", "reclassified", "weak", f"v{i}", "Benign", "Benign/Likely_benign")
           for i in range(40)]
        + [other(r2, "clinvar", "reclassified", "weak", "real", "Benign", "Uncertain_significance")])
    with connect(read_only=False) as con:
        load.append_findings(con, old_rows)

    dry = refresh.rebuild_changelog(dry_run=True)
    assert dry["before"] == len(old_rows) and dry["after"] < 10
    assert queries.whats_new(run="all").total == len(old_rows)            # dry-run wrote nothing

    res = refresh.rebuild_changelog()
    assert res["archived"] == len(old_rows) and res["gwas_repeats_dropped"] == 1
    wn = queries.whats_new(run="all")
    got = sorted((f.ts, f.source, f.kind, f.tier, f.n) for f in wn.findings)
    assert got == sorted([
        (r1, "clinvar", "newly_pathogenic", "strong", 1),
        (r1, "gwas", "new_associations", "weak", 2),                      # paper 100: rs1 + rs2
        (r1, "gwas", "new_associations", "weak", 1),                      # paper 200: rs3
        (r2, "gwas", "new_associations", "weak", 1),                      # rs4 only — rs1 already reported
        (r2, "cpic", "release", "info", 29),
        (r2, "clinvar", "benign_relabels", "info", 40),
        (r2, "clinvar", "reclassified", "weak", 1),
    ])
    assert wn.items == 1 + 2 + 1 + 1 + 29 + 40 + 1
    with connect(read_only=True) as con:
        assert con.execute("SELECT count(*) FROM watch_findings_raw").fetchone()[0] == len(old_rows)
        seen = dict(con.execute("SELECT rsid, first_seen FROM association_first_seen").fetchall())
    assert seen == {"rs1": r1, "rs2": r1, "rs3": r1, "rs4": r2, "rs5": None}  # rs5: carried, never reported

    # A refresh after the rebuild appends condensed rows; rebuilding again must keep them as they are.
    r3 = "2026-08-16T03:00:00"
    with connect(read_only=False) as con:
        load.append_findings(con, [f.row(r3) for f in refresh.condense(
            [refresh.Finding(source="litvar", kind="new_study", tier="info", title="later")])])
    before = [(f.ts, f.title, f.n) for f in queries.whats_new(run="all").findings]
    again = refresh.rebuild_changelog()
    assert again["archived"] == len(old_rows)                             # archive untouched
    assert [(f.ts, f.title, f.n) for f in queries.whats_new(run="all").findings] == before


def test_panels_integrity():
    """Tag-SNP data sanity: each has 0/1/2 interpretations, chr-prefixed coords, distinct
    single-base effect/other alleles; ACMG gene set is non-empty + uppercase."""
    from locus.panels import ACMG_SF_GENES, TAG_SNPS

    assert len(ACMG_SF_GENES) >= 70
    assert all(g == g.upper() and g.isalnum() for g in ACMG_SF_GENES)
    assert {"BRCA1", "BRCA2", "LDLR", "KCNQ1"} <= ACMG_SF_GENES
    seen = set()
    for s in TAG_SNPS:
        assert set(s.interp) == {0, 1, 2}, f"{s.rsid} needs 0/1/2 interpretations"
        assert s.chrom.startswith("chr")
        assert s.effect_allele in "ACGT" and s.other_allele in "ACGT"
        assert s.effect_allele != s.other_allele
        assert s.rsid not in seen
        seen.add(s.rsid)
    # The clinically-important HLA-B*57:01 proxy must be present and flagged pharmacogenomic.
    hla = next(s for s in TAG_SNPS if s.rsid == "rs2395029")
    assert hla.category == "pharmacogenomic"


def test_secondary_findings_acmg_filter(genome):
    """ACMG SF returns pathogenic variants only in actionable genes."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.executemany(
            "INSERT INTO variants (chrom, pos, ref, alt, gene, clnsig) VALUES (?,?,?,?,?,?)",
            [("chr17", 43000000, "A", "G", "BRCA1", "Pathogenic"),       # ACMG gene -> included
             ("chr1", 12345, "C", "T", "MADEUPGENE", "Pathogenic")],     # not ACMG -> excluded
        )
    sf = queries.secondary_findings()
    genes = {h.gene for h in sf.hits}
    assert "BRCA1" in genes
    assert "MADEUPGENE" not in genes


def test_traits_compute_runs(genome):
    """traits.compute() runs end-to-end via markers_genotypes; on the chr21-only fixture every
    tag SNP is off-contig, so all come back not-callable (exercises the wiring without crashing)."""
    from locus import ingest, traits
    from locus.config import settings
    from locus.panels import TAG_SNPS

    ingest.run(settings.genome_dir, normalize=True)
    results = traits.compute()
    assert len(results) == len(TAG_SNPS)
    assert all(r.dosage is None and r.genotype == "—" for r in results)  # off-contig fixture


def test_gwas_parse_filters(tmp_path):
    """GWAS parse keeps only genome-wide-significant single lead SNPs with a real risk allele."""
    from locus.gwas import parse

    def row(**kw):
        f = [""] * 36
        f[1], f[7] = kw.get("pmid", "1"), kw.get("trait", "T")
        f[11], f[12] = kw.get("chr", "4"), kw.get("pos", "100")
        f[20], f[21] = kw.get("strongest", "rs1-A"), kw.get("snps", "rs1")
        f[27], f[30], f[34] = kw.get("p", "1e-10"), kw.get("orb", "1.2"), kw.get("mapped", "trait X")
        return "\t".join(f)

    tsv = tmp_path / "g.tsv"
    tsv.write_text("\n".join([
        "header",
        row(snps="rs1", strongest="rs1-A", chr="4", pos="100", p="1e-10"),    # keep
        row(snps="rs2", strongest="rs2-T", chr="7", pos="200", p="1e-3"),      # drop: not significant
        row(snps="rs3", strongest="rs3-?", chr="7", pos="300", p="1e-20"),     # drop: no risk allele
        row(snps="rs4; rs5", strongest="rs4-A", chr="7", pos="400", p="1e-20"),  # drop: multi-SNP
        row(snps="rs6", strongest="rs6-G", chr="7 x 8", pos="500", p="1e-20"),   # drop: multi-locus
    ]) + "\n")
    out = parse(tsv)
    assert {a.rsid for a in out} == {"rs1"}
    a = out[0]
    assert a.chrom == "chr4" and a.pos == 100 and a.risk_allele == "A"


def test_risk_dosage():
    """Risk-allele dosage: hom-ref-at-non-risk is 0 (not excluded); NO strand flip (the catalog is
    forward-strand; flipping turned hom-ref G/G into two copies of a risk C); no-call -> None."""
    from locus.gwas import _risk_dosage

    g = lambda a, b: [a, b, False]  # noqa: E731 - cyvcf2-style genotype
    assert _risk_dosage("A", ["G"], g(0, 0), "G") == 0    # hom-ref, risk=alt not present
    assert _risk_dosage("A", ["G"], g(0, 1), "G") == 1    # het
    assert _risk_dosage("A", ["G"], g(1, 1), "G") == 2    # hom-alt
    assert _risk_dosage("A", ["G"], g(0, 0), "A") == 2    # hom-ref, risk == ref
    assert _risk_dosage("A", ["G"], g(0, 1), "C") == 0    # C isn't at the site: not carried (no flip)
    assert _risk_dosage("G", [], g(0, 0), "C") == 0       # hom-ref block (ALT "."): complement == REF, still 0
    assert _risk_dosage("G", [], g(0, 0), "G") == 2       # hom-ref block, risk == REF
    assert _risk_dosage("A", ["G"], g(-1, -1), "G") is None  # no-call


def test_fmt_gt_ploidy():
    """`_fmt_gt` must format any ploidy cyvcf2 returns. A fixed 2-allele unpack dropped every
    haploid (hemizygous X/Y, mitochondrial) call to None — the entire non-PAR sex genome + mito."""
    from locus.load import _fmt_gt

    class V:  # minimal cyvcf2.Variant stand-in
        def __init__(self, g):
            self.genotypes = [g]

    assert _fmt_gt(V([1, False])) == "1"       # hemizygous ALT (the XIAP / F8 case)
    assert _fmt_gt(V([0, False])) == "0"       # hemizygous REF
    assert _fmt_gt(V([0, 1, False])) == "0/1"  # diploid het (unchanged)
    assert _fmt_gt(V([1, 1, False])) == "1/1"  # diploid hom-alt (unchanged)
    assert _fmt_gt(V([0, 1, True])) == "0|1"   # phased (unchanged)
    assert _fmt_gt(V([-1, False])) == "."      # haploid no-call
    assert _fmt_gt(V([-1, -1, False])) == "./."  # diploid no-call


def test_zygosity_labels():
    """Haploid calls get a hemizygous label instead of the old silent None."""
    from locus.queries import _zygosity

    assert _zygosity("1") == "hemizygous-alternate"
    assert _zygosity("0") == "hemizygous-reference"
    assert _zygosity("0/1") == "heterozygous"
    assert _zygosity("1/1") == "homozygous-alternate"
    assert _zygosity("0|0") == "homozygous-reference"
    assert _zygosity(None) is None
    assert _zygosity("./.") is None


def test_refresh_dry_run_no_writes(genome, monkeypatch):
    """Orchestrator (monkeypatched checkers, no network): dry-run surfaces findings but
    writes neither the manifest nor the DB."""
    from locus import manifest, refresh
    from locus.config import settings

    monkeypatch.setattr(refresh, "check_clinvar",
                        lambda m: {"version": "newmd5", "checksum": "newmd5", "url": "u", "changed": True})
    monkeypatch.setattr(refresh, "check_pgs",
                        lambda m: {"version": "2099-01-01", "url": "u", "n_new": 3, "ids": ["PGS1"], "changed": True})
    # Keep the test hermetic: stub the network-touching checkers (CPIC/GWAS probe live APIs).
    monkeypatch.setattr(refresh, "check_cpic", lambda m: None)
    monkeypatch.setattr(refresh, "check_gwas",
                        lambda m: {"version": "2099-01-01", "url": "u", "changed": True})

    findings = refresh.run(dry_run=True)
    kinds = {f.kind for f in findings}
    assert "release" in kinds                 # PGS summary
    assert "update_available" in kinds        # ClinVar + GWAS updates flagged (work NOT run in dry-run)
    assert not manifest.manifest_path().exists()   # nothing written
    assert not (settings.data_dir / "reports" / "whats_new.md").exists()


def test_classify_gwas_delta():
    """GWAS re-analysis diff surfaces only newly-carried (rsID, trait) associations, as weak hits
    with a PubMed citation. Pure function — no I/O."""
    from locus.refresh import classify_gwas_delta

    def a(dosage, pmid, orb="1.2"):
        return {"dosage": dosage, "pmid": pmid, "chrom": "chr7", "pos": 9, "or_beta": orb, "pval": 1e-12}

    prev = {("rs1", "height"): a(1, "100")}
    cur = {
        ("rs1", "height"): a(1, "100"),                 # unchanged -> nothing
        ("rs2", "type 2 diabetes"): a(2, "200"),        # newly carried -> one finding
    }
    out = classify_gwas_delta(prev, cur)
    assert len(out) == 1
    f = out[0]
    assert f.rsid == "rs2" and f.kind == "new_association" and f.tier == "weak"
    assert f.url == "https://pubmed.ncbi.nlm.nih.gov/200/"
    assert "2 risk allele" in f.title
    assert classify_gwas_delta(cur, cur) == []          # nothing new vs itself


def test_is_carried_from_genotype():
    """Carrier detection needs the reference allele to tell hom-alt from hom-ref."""
    from locus.literature import _is_carried

    assert _is_carried("A/G", "A") is True     # het
    assert _is_carried("G/G", "A") is True     # hom-alt
    assert _is_carried("A/A", "A") is False    # hom-ref
    assert _is_carried("—", "A") is False      # not callable
    assert _is_carried("A/G", None) is True    # het still detectable without ref
    assert _is_carried("G/G", None) is False   # hom-alt indistinguishable from hom-ref w/o ref


def test_literature_term_for():
    from locus.literature import _term_for

    assert _term_for("rs334") == "rs334"                      # rsID stays literal
    assert _term_for("BRCA2").startswith("BRCA2[Gene]")       # bare symbol gets [Gene]
    assert "[tiab]" in _term_for("BRCA2"), "gene term must require a genetics word in title/abstract"
    assert "clinical" not in _term_for("BRCA2"), "the old catch-all clause is gone"
    assert _term_for("breast cancer risk") == "breast cancer risk"  # free text passes through


def test_mentions_gene():
    """The relevance gate keeps a hit only if the symbol appears (whole word, case-sensitive) in
    title/abstract — HGNC symbols are uppercase, so the lowercase English collisions get dropped."""
    from locus.literature import PubMedHit, _mentions_gene

    assert _mentions_gene(PubMedHit(pmid="1", title="BRCA1 variant in breast cancer"), "BRCA1")
    assert _mentions_gene(PubMedHit(pmid="2", title="A study", abstract="the XIAP gene"), "XIAP")
    assert not _mentions_gene(PubMedHit(pmid="3", title="unrelated topic", abstract="no symbol"), "BRCA1")
    assert not _mentions_gene(PubMedHit(pmid="4", title="METABOLISM of lipids"), "MET")  # whole-word only
    assert not _mentions_gene(PubMedHit(pmid="5", title="we met the endpoint"), "MET")   # lowercase verb
    assert _mentions_gene(PubMedHit(pmid="6", title="MET amplification in NSCLC"), "MET")  # real symbol


def test_pubmed_search_parses(monkeypatch):
    """pubmed_search: esearch → PMIDs, efetch XML → hydrated PubMedHit (title/abstract/year)."""
    from locus import literature

    xml = (
        '<?xml version="1.0"?><PubmedArticleSet><PubmedArticle><MedlineCitation>'
        "<PMID>111</PMID><Article>"
        "<ArticleTitle>BRCA1 and cancer risk</ArticleTitle>"
        "<Abstract><AbstractText>We found a variant.</AbstractText></Abstract>"
        "<Journal><Title>J Test</Title><JournalIssue><PubDate><Year>2026</Year>"
        "</PubDate></JournalIssue></Journal></Article></MedlineCitation></PubmedArticle>"
        "</PubmedArticleSet>"
    )

    def fake_eutils(endpoint, params, *, want_json):
        return {"esearchresult": {"idlist": ["111"]}} if endpoint == "esearch.fcgi" else xml

    monkeypatch.setattr(literature, "_eutils", fake_eutils)
    hits = literature.pubmed_search("BRCA1[Gene]", gene="BRCA1")
    assert len(hits) == 1
    h = hits[0]
    assert h.pmid == "111" and "cancer risk" in h.title
    assert h.abstract == "We found a variant." and h.year == "2026" and h.gene == "BRCA1"
    assert h.url == "https://pubmed.ncbi.nlm.nih.gov/111/"


def test_study_rsids(monkeypatch):
    """A PubMed ID → GWAS Catalog study → its reported rsIDs (regex-harvested, resilient)."""
    from locus import literature

    def fake_get(path_or_url):
        if "findByPublicationIdPubmedId" in path_or_url:
            return {"_embedded": {"studies": [
                {"accessionId": "GCST1", "_links": {"associations": {"href": "http://x/assoc"}}}]}}
        return {"_embedded": {"associations": [
            {"loci": [{"strongestRiskAlleles": [{"riskAlleleName": "rs7903146-T"}]}]}]}}

    monkeypatch.setattr(literature, "_gwas_get", fake_get)
    assert literature.study_rsids("12345") == ["rs7903146"]


def test_pubmed_findings_dedup(genome, monkeypatch):
    """_pubmed_findings skips already-seen PMIDs, and on first run seeds the baseline silently."""
    from locus import ingest, literature, load, refresh
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:  # a notable gene + one already-seen PMID
        con.execute("INSERT INTO variants (chrom, pos, ref, alt, gene, clnsig) "
                    "VALUES ('chr17', 43000000, 'A', 'G', 'BRCA1', 'Pathogenic')")
        con.execute("CREATE TABLE IF NOT EXISTS watch_seen_ids(source VARCHAR, external_id VARCHAR)")
        con.execute("INSERT INTO watch_seen_ids VALUES ('pubmed', 'SEEN1')")

    hits = [literature.PubMedHit(pmid="SEEN1", title="old BRCA1 paper", gene="BRCA1"),
            literature.PubMedHit(pmid="NEW1", title="new BRCA1 paper", abstract="A variant", gene="BRCA1")]
    monkeypatch.setattr(literature, "pubmed_search", lambda *a, **k: hits)

    check = {"since": "2026-01-01", "first_run": False}
    findings = refresh._pubmed_findings(check)
    assert [f.title for f in findings] == ["1 new genetics paper on BRCA1"]  # rolled up per gene
    assert findings[0].kind == "new_studies" and findings[0].tier == "info"
    assert check["new_pmids"] == ["NEW1"]          # SEEN1 excluded, not re-marked

    check2 = {"since": "2026-01-01", "first_run": True}
    assert refresh._pubmed_findings(check2) == []  # baseline: emit nothing…
    assert check2["new_pmids"] == ["NEW1"]         # …but still record the unseen PMID


def test_pubmed_rollup():
    """Many new papers on one gene collapse to a single changelog line (count + newest title)."""
    from locus.literature import PubMedHit
    from locus.refresh import _rollup_pubmed_finding

    hits = [PubMedHit(pmid="1", title="Newest MYH7 study", year="2026"),
            PubMedHit(pmid="2", title="Older MYH7 study", year="2025")]
    f = _rollup_pubmed_finding("MYH7", hits)
    assert f.title == "2 new genetics papers on MYH7"
    assert "Newest MYH7 study" in f.detail and f.url == "https://pubmed.ncbi.nlm.nih.gov/1/"
    one = _rollup_pubmed_finding("MYH7", hits[:1])
    assert one.title == "1 new genetics paper on MYH7"  # singular


def test_annotate_refuses_to_shrink_the_store(genome, monkeypatch):
    """annotate always rebuilds from the sites VCF, so a step that is skipped (or simply not
    requested) is DROPPED from the result. That is how gnomAD AF and SnpEff consequences each
    silently vanished from a working store. Re-running a subset must refuse, not quietly shrink."""
    from locus import annotate

    ingest_and_clinvar(genome)
    annotate.run(steps="clinvar")
    # applied_steps reads the VCF's own INFO headers — it cannot drift from what's really there.
    assert annotate.applied_steps() == {"clinvar"}

    # Pretend the store also carries snpeff+gnomad; re-running clinvar-only would drop them.
    monkeypatch.setattr(annotate, "applied_steps",
                        lambda vcf=None: {"clinvar", "snpeff", "gnomad"})
    with pytest.raises(Exception) as e:
        annotate.run(steps="clinvar")
    msg = str(e.value)
    assert "gnomad" in msg and "snpeff" in msg, "the error must name what would be lost"
    assert "--force" in msg, "and how to override it deliberately"

    # --force is the explicit escape hatch.
    annotate.run(steps="clinvar", force=True)


def test_annotate_hard_fails_on_zero_join(genome):
    """A step that runs without error but matches NOTHING is the failure this codebase keeps
    hitting: the annotation is absent, every tool answers null, and the pipeline reports success.
    The count was already being computed and thrown away; now it must raise."""
    from locus import annotate, artifacts, ingest, shell
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    sites = artifacts.sites_vcf()

    # A tag no record carries is exactly what a contig mismatch produces: the command exits 0,
    # writes a valid VCF, and joins nothing.
    with pytest.raises(shell.ToolError) as e:
        annotate._require_join(sites, "NO_SUCH_TAG", "ClinVar", "fix hint here")
    assert "annotated 0 records" in str(e.value)
    assert "contig" in str(e.value).lower(), "the error must name the usual cause"
    assert "fix hint here" in str(e.value)

    # A tag that IS present returns the count instead of raising.
    assert annotate._require_join(sites, "chr21", "Test", "") == 4


def test_download_all_raises_on_failure(monkeypatch):
    """`download all` kept going after a failure AND returned normally, so setup marched on and
    printed 'Locus is ready' over a half-built genome. Resilient must not mean silent."""
    from locus import download, shell

    monkeypatch.setattr(download, "TARGETS", {
        "good": lambda: None,
        "bad": lambda: (_ for _ in ()).throw(RuntimeError("network down")),
    })
    monkeypatch.setattr(download, "guidance_large", lambda: None)
    with pytest.raises(shell.ToolError) as e:
        download.run("all")
    assert "bad" in str(e.value)          # names what failed
    assert "1 of 2 downloads failed" in str(e.value)


def test_reanalyze_clinvar_aborts_on_annotation_collapse(monkeypatch):
    """If a re-annotate loses ClinVar, `cur` is empty and diffing would emit a fabricated
    'pathogenic record withdrawn — re-check' for every P/LP variant carried."""
    from locus import refresh, shell

    prev = {("chr1", i, "A", "G"): {"clnsig": "Pathogenic", "clnrevstat": "", "gene": "G",
                                    "rsid": "rs1", "clndn": "d"} for i in range(100)}
    snaps = iter([prev, {}])   # before: 100 annotated; after: collapsed to 0
    monkeypatch.setattr(refresh, "_snapshot_clinvar", lambda: next(snaps))
    monkeypatch.setattr(refresh.download, "download_clinvar", lambda: None)
    monkeypatch.setattr(refresh.annotate, "run", lambda **k: None)
    monkeypatch.setattr(refresh.load, "run", lambda: None)
    with pytest.raises(shell.ToolError) as e:
        refresh._reanalyze_clinvar()
    assert "collapsed" in str(e.value)

    # Sanity: the pure differ WOULD have produced the fiction we're preventing.
    assert len(refresh.classify_clinvar_delta(prev, {})) == 100


def test_study_variants_distinguishes_failure_from_zero(monkeypatch):
    """'We couldn't look it up' and 'you carry none' are opposite answers."""
    from locus import gwas, literature

    monkeypatch.setattr(literature, "study_rsids", lambda pmid: ["rs1", "rs2"])
    monkeypatch.setattr(gwas, "ask_markers", lambda rsids: [])   # Ensembl down
    res = literature.study_variants("123")
    assert res["carried"] == 0
    assert "NOT" in res["note"] and "unknown" in res["note"].lower()

    monkeypatch.setattr(gwas, "ask_markers",
                        lambda rsids: [{"rsid": "rs1", "genotype": "A/G", "ref": "A"}])
    res = literature.study_variants("123")
    assert res["carried"] == 1
    assert "could not be resolved" in res["note"]   # 1 of 2 unresolved is surfaced, not hidden


def test_variant_dossier_puts_conflicting_evidence_together(genome):
    """The dossier exists because the evidence types disagree: an AlphaMissense 'pathogenic' call
    read alone is alarming, and read next to ClinVar-benign + a 40% allele frequency it's nothing.
    Reporting them separately is how a confident wrong answer gets made."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.execute(
            "INSERT INTO variants (chrom,pos,ref,alt,rsid,gene,gt,clnsig,clnrevstat,am_class,"
            "am_pathogenicity,gnomad_af) VALUES "
            "('chr1',900001,'A','G','rs999','BRCA1','0/1','Benign','criteria_provided',"
            "'likely_pathogenic',0.92,0.41)")
    d = queries.variant_dossier("rs999")
    assert d.found and d.zygosity == "heterozygous"
    # All three signals must arrive together, or the caller can't weigh them.
    assert d.clinvar == "Benign" and d.alphamissense == "likely_pathogenic" and d.gnomad_af == 0.41
    assert d.acmg_sf_gene is True, "BRCA1 is ACMG-actionable — that context belongs in the dossier"
    assert "outranks" in d.note.lower(), "the note must state the precedence, not just the fields"

    # rsID without the 'rs' prefix still resolves.
    assert queries.variant_dossier("999").found

    # Not found must not read as 'ruled out' — the store only keeps non-reference sites.
    miss = queries.variant_dossier("rs000000")
    assert miss.found is False
    assert "homozygous-reference" in miss.note and "ask_about" in miss.note
    assert "ruled out" in miss.note


def test_report_is_self_contained_and_honest(genome):
    """The report is the whole product for someone who won't run a CLI or ask an LLM. It gets read
    without a conversation around it, so it must carry its own caveats — and it must never phone
    anywhere, since it's a file full of personal genetic data."""
    from locus import ingest, load, report
    from locus.config import settings

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    out = report.build()
    assert out.exists()
    h = out.read_text()

    # No scripts, no external fetches — it has to work offline forever and leak nothing.
    for bad in ("<script", "src=\"http", "@import", "https://fonts", ".js\""):
        assert bad not in h, f"report must be self-contained; found {bad!r}"

    # The caveats are load-bearing, not decoration.
    for phrase in ("not a medical device", "Not assessed", "SMN1",
                   "not a clinical carrier screen", "clean bill of health"):
        assert phrase in h, f"report must state: {phrase!r}"
    assert "personal genetic data" in h


def test_guided_prompts_registered():
    """Prompts encode which tools to combine and how to frame the answer — the caveats that are
    easiest to drop when improvising."""
    import asyncio

    from locus import mcp_server

    prompts = asyncio.run(mcp_server.mcp.list_prompts())
    pl = prompts.prompts if hasattr(prompts, "prompts") else prompts
    names = {p.name for p in pl}
    assert {"annual_review", "new_medication", "family_planning", "explain_variant"} <= names
    # The family-planning prompt must force the not_assessed caveat.
    fp = mcp_server.family_planning()
    assert "not_assessed" in fp and "SMN1" in fp
    # The medication prompt must forbid reading "No Result" as normal.
    nm = mcp_server.new_medication("codeine")
    assert "NOT DETERMINED" in nm and "CYP2D6" in nm


def test_clingen_parse_and_lookup(tmp_path):
    """Parse the real ClinGen CSV shape (banner rows, header, +++ separators) and look up a gene."""
    from locus import clingen

    csv = tmp_path / "cg.csv"
    csv.write_text(
        '"CLINGEN GENE DISEASE VALIDITY CURATIONS","",""\n'
        '"FILE CREATED: 2026-07-20","",""\n'
        '"+++++++","+++++++","+++++++"\n'
        '"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP",'
        '"CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"\n'
        '"+++++++","+++++++","+++++++","+++++++","+++++++","+++++++","+++++++","+++++++","+++++++","+++++++"\n'
        '"BRCA2","HGNC:1101","BRCA2 cancer","MONDO:1","AD","SOP","Definitive","http://x","2024-08-29","Panel"\n'
        '"BRCA2","HGNC:1101","Fanconi anemia","MONDO:2","AR","SOP","Definitive","http://y","2019-04-19","Panel"\n'
        '"FOO","HGNC:9","weak thing","MONDO:9","AD","SOP","Limited","http://z","2020-01-01","Panel"\n'
    )
    a = clingen.parse(csv)
    assert len(a) == 3
    brca2 = [x for x in a if x.gene == "BRCA2"]
    assert len(brca2) == 2 and all(x.classification == "Definitive" for x in brca2)
    assert {x.moi for x in brca2} == {"AD", "AR"}
    assert brca2[0].mondo.startswith("MONDO:")


def test_classify_clingen_delta():
    """Surfaces a gene NEWLY linked to disease, a link STRENGTHENED, and one REFUTED — for genes
    the genome carries a notable variant in. Ignores Limited and unchanged. Pure function."""
    from locus import clingen
    from locus.refresh import classify_clingen_delta

    def A(gene, mondo, cls):
        return clingen.Assertion(gene, f"{gene} disease", mondo, "AD", cls, "2026-07-20", "http://u")

    status = {"AAA": "plp", "BBB": "vus", "CCC": "predicted", "DDD": "plp"}
    prev = {
        ("AAA", "M1"): A("AAA", "M1", "Definitive"),   # unchanged -> nothing
        ("DDD", "M4"): A("DDD", "M4", "Definitive"),   # will be refuted
    }
    cur = {
        ("AAA", "M1"): A("AAA", "M1", "Definitive"),          # unchanged
        ("BBB", "M2"): A("BBB", "M2", "Definitive"),          # NEW, vus gene -> moderate
        ("CCC", "M3"): A("CCC", "M3", "Definitive"),          # NEW, predicted gene -> weak
        ("DDD", "M4"): A("DDD", "M4", "Refuted"),             # refuted, plp gene -> moderate
        ("AAA", "M5"): A("AAA", "M5", "Limited"),             # NEW but Limited -> ignored
    }
    out = {(f.kind, f.gene): f for f in classify_clingen_delta(prev, cur, status)}
    assert out[("new_gene_disease", "BBB")].tier == "moderate"
    assert out[("new_gene_disease", "CCC")].tier == "weak", "predicted-only genes are weaker signal"
    assert out[("validity_refuted", "DDD")].tier == "moderate"
    assert not any(f.gene == "AAA" for f in classify_clingen_delta(prev, cur, status)), \
        "unchanged and Limited must not surface"
    # A gene NOT in the watch set is never surfaced, even if it changes.
    assert classify_clingen_delta({}, {("ZZZ", "M"): A("ZZZ", "M", "Definitive")}, status) == []


def test_carrier_status_zygosity_and_honesty(genome):
    """Carrier = one copy (silent for you, matters for your children). Two copies = possibly
    affected. And the report must ALWAYS name what it cannot assess: SMN1/FMR1 are among the most
    important carrier screens and a VCF cannot answer them, so an empty result that implied
    otherwise would be the most dangerous output this tool could produce."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect
    from locus.panels import CARRIER_PANEL

    ingest.run(settings.genome_dir, normalize=True)
    load.run()

    # Even with zero hits, the "cannot assess" list must be present and non-empty.
    empty = queries.carrier_status()
    assert empty.total == 0
    assert {n.gene for n in empty.not_assessed} >= {"SMN1", "FMR1"}
    assert "not a negative screen" in empty.note.lower() or "NOT a clinical carrier screen" in empty.note

    with connect(read_only=False) as con:
        con.executemany(
            "INSERT INTO variants (chrom,pos,ref,alt,gene,clnsig,gt,rsid) VALUES (?,?,?,?,?,?,?,?)",
            [("chr12", 102917130, "C", "T", "PAH", "Pathogenic", "0/1", "rsA"),      # 1 copy -> carrier
             ("chr7", 117559590, "A", "G", "CFTR", "Pathogenic", "1/1", "rsB"),      # hom -> affected
             ("chr15", 72346580, "G", "A", "HEXA", "Pathogenic", "0/1", "rsC"),      # 2 P/LP in one
             ("chr15", 72346590, "T", "C", "HEXA", "Likely_pathogenic", "0/1", "rsD"),  # gene -> affected
             ("chrX", 154533000, "C", "T", "F8", "Pathogenic", "1", "rsF"),          # hemizygous male
             ("chr1", 100, "A", "G", "PAH", "Benign", "0/1", "rsE")],                # benign -> ignored
        )
    by_gene = {h.gene: h for h in queries.carrier_status().hits}
    assert by_gene["PAH"].status == "carrier" and by_gene["PAH"].n_variants == 1
    assert by_gene["CFTR"].status == "likely_affected", "homozygous P/LP is not merely a carrier"
    assert by_gene["HEXA"].status == "likely_affected", "two P/LP in one gene = presumed compound het"
    assert by_gene["F8"].status == "likely_affected", "hemizygous X-linked P/LP male is affected, not a carrier"
    assert by_gene["PAH"].condition == "Phenylketonuria (PKU)"
    # Benign never contributes.
    assert by_gene["PAH"].n_variants == 1

    # likely_affected sorts first — it's the part that isn't just about family planning.
    assert queries.carrier_status().hits[0].status == "likely_affected"
    assert len(CARRIER_PANEL) == queries.carrier_status().panel_size


def test_carrier_panel_integrity():
    from locus.panels import CARRIER_PANEL, CARRIER_UNASSESSABLE

    genes = [c.gene for c in CARRIER_PANEL]
    assert len(genes) == len(set(genes)), "no duplicate genes"
    assert all(c.inheritance in ("AR", "XL") for c in CARRIER_PANEL)
    assert all(c.condition for c in CARRIER_PANEL)
    # The unassessable genes must NOT be in the panel — listing them as screened is the lie.
    unassessable = {g for g, _, _ in CARRIER_UNASSESSABLE}
    assert not (unassessable & set(genes)), "a gene we cannot assess must not appear as screened"
    assert all(why for _, _, why in CARRIER_UNASSESSABLE), "each must explain why"


def test_acmg_panel_matches_v33():
    """The ACMG SF panel is the whole basis of `secondary_findings`, whose empty result is
    reported to the user as reassuring. A gene missing here is a screen that silently never
    happens. Pinned to ACMG SF v3.3 (84 genes; Lee K, et al. Genet Med. 2025;27(8):101454)."""
    from locus.panels import ACMG_SF_GENES, ACMG_SF_RECESSIVE, ACMG_SF_VERSION

    assert ACMG_SF_VERSION == "v3.3"
    assert len(ACMG_SF_GENES) == 84, "v3.3 is exactly 84 genes"
    # Regression: these four (calmodulinopathy / CPVT — sudden cardiac death) were absent,
    # so a pathogenic variant in them returned "no findings" and Claude reassured the user.
    for g in ("CALM1", "CALM2", "CALM3", "TRDN"):
        assert g in ACMG_SF_GENES, f"{g} is on ACMG SF v3.3"
    for g in ("ABCD1", "CYP27A1", "PLN"):   # added in v3.3
        assert g in ACMG_SF_GENES
    # CDH1 is not an ACMG SF gene at any version — carrying it made the panel not-ACMG-SF.
    assert "CDH1" not in ACMG_SF_GENES
    assert ACMG_SF_RECESSIVE <= ACMG_SF_GENES, "recessive genes must be part of the panel"
    assert {"MUTYH", "HFE", "ATP7B"} <= ACMG_SF_RECESSIVE


def test_predicted_damaging_excludes_clinvar_classified(genome):
    """The tool's whole premise is the 'ClinVar is silent' set. Without a clnsig IS NULL filter it
    returned ClinVar-BENIGN variants as damaging findings ClinVar had missed — a false alarm on
    health data, stated confidently to Claude."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.executemany(
            "INSERT INTO variants (chrom,pos,ref,alt,gene,clnsig,am_class) VALUES (?,?,?,?,?,?,?)",
            [("chr1", 900001, "A", "G", "GENEA", None, "likely_pathogenic"),       # silent -> include
             ("chr1", 900002, "A", "G", "GENEB", "Benign", "likely_pathogenic"),   # benign  -> EXCLUDE
             ("chr1", 900003, "A", "G", "GENEC", "Pathogenic", "likely_pathogenic")],  # known -> exclude
        )
    hits = queries.predicted_damaging(limit=50).hits
    genes = {h.gene for h in hits}
    assert "GENEA" in genes
    assert "GENEB" not in genes, "ClinVar-benign must never be reported as predicted-damaging"
    assert "GENEC" not in genes, "ClinVar already classified it — not the 'silent' set"
    assert all(h.clnsig is None for h in hits)


def test_secondary_findings_recessive_gating(genome):
    """ACMG reports its recessive genes only when two P/LP variants are present. A single het
    carrier (HFE p.C282Y is ~10% of Europeans) is not a secondary finding."""
    from locus import ingest, load, queries
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.executemany(
            "INSERT INTO variants (chrom,pos,ref,alt,gene,clnsig,gt) VALUES (?,?,?,?,?,?,?)",
            [("chr6", 26090951, "G", "A", "HFE", "Pathogenic", "0/1"),      # lone het carrier -> excluded
             ("chr11", 108100000, "C", "T", "ATM", "Pathogenic", "0/1"),    # not on ACMG SF -> excluded
             ("chr17", 43000000, "A", "G", "BRCA1", "Pathogenic", "0/1")],  # dominant het -> reported
        )
    genes = {h.gene for h in queries.secondary_findings().hits}
    assert "BRCA1" in genes, "dominant gene: a single P/LP het is a real finding"
    assert "HFE" not in genes, "recessive gene: a lone het carrier is not an ACMG secondary finding"
    assert "ATM" not in genes

    # Homozygous in a recessive gene IS biallelic -> report it.
    with connect(read_only=False) as con:
        con.execute("UPDATE variants SET gt='1/1' WHERE gene='HFE'")
    assert "HFE" in {h.gene for h in queries.secondary_findings().hits}


def test_write_associations_refuses_to_wipe(genome):
    """DROP was unconditional while INSERT was guarded, so an empty compute (a bcftools/network
    hiccup) silently erased a populated table — and the next refresh diff then saw prev->0 and
    reported nothing wrong."""
    from locus import gwas, ingest, load
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    carried = [gwas.Carried("rs1", "chr1", 1, "A", 1, "heterozygous", "T", "t", 1e-9, "1.2", "123")]
    load.write_associations(carried)
    with connect(read_only=True) as con:
        assert con.execute("SELECT count(*) FROM associations").fetchone()[0] == 1

    load.write_associations([])   # must NOT erase the good table
    with connect(read_only=True) as con:
        assert con.execute("SELECT count(*) FROM associations").fetchone()[0] == 1, \
            "an empty result means upstream failed, not that you carry zero associations"


def test_gnomad_scope_expression(tmp_path, monkeypatch):
    """AF is only fetched where it can change an answer (AlphaMissense-pathogenic / non-benign
    ClinVar). Scoping is what keeps this ~1k rsIDs against a rate-limited public API instead of
    5.1M. The expression must use only INFO fields actually present (a bogus tag makes bcftools
    error), and be None when there's nothing to scope by so the caller skips entirely."""
    from locus import annotate

    def with_info(*ids):
        monkeypatch.setattr(annotate, "_present_info", lambda _p: set(ids))
        return annotate._gnomad_scope(tmp_path / "x.vcf.gz")

    # Nothing upstream ran -> no scoping possible -> skip (never "fetch everything").
    assert with_info() is None
    assert with_info("DP", "MQ") is None

    # AlphaMissense only: pathogenic (incl. likely_pathogenic) — not every scored variant.
    assert with_info("am_class") == 'INFO/am_class~"pathogenic"'

    # ClinVar only: present AND not one of the benign calls.
    e = with_info("CLNSIG")
    assert 'INFO/CLNSIG!="."' in e
    for b in ("Benign", "Benign/Likely_benign", "Likely_benign"):
        assert f'INFO/CLNSIG!="{b}"' in e
    # Regression: bcftools' `!~` silently fails to filter CLNSIG (3,792 in -> 3,792 out), which
    # made the "tight" scope select 43,460 variants instead of ~1k. Exact != is required.
    assert "!~" not in e, "must not use the regex operator to exclude benign — it does not filter"

    # Absent fields must never leak into the expression.
    assert "am_class" not in with_info("CLNSIG")
    assert "CLNSIG" not in with_info("am_class")

    # Both present -> OR'd together, shell-safe.
    e = with_info("CLNSIG", "am_class")
    assert 'INFO/am_class~"pathogenic"' in e and 'INFO/CLNSIG!="."' in e and "||" in e
    assert "'" not in e, "expression is single-quoted into a shell command"


def test_ensembl_af_batching_is_pinned():
    """`pops=1` returns ~120 population records per variant, so the RESPONSE is the constraint,
    not the request count. Measured against the live API: 25 ids = ~220KB in 20-36s; 50 ids
    reliably times out. A 180-id batch with a 30s timeout failed 100% of the time and looked
    exactly like rate-limiting — it wasn't. Keep batch small and the timeout well above 36s."""
    import inspect

    from locus import annotate

    sig = inspect.signature(annotate._ensembl_gnomad_af)
    assert sig.parameters["batch"].default <= 25, "batches >25 time out against Ensembl"
    src = inspect.getsource(annotate._ensembl_gnomad_af)
    assert "timeout=90" in src, "timeout must exceed the observed 20-36s response time"


def test_gnomad_runs_last_in_chain():
    """gnomAD must run after clinvar/snpeff/alphamissense — it scopes by their annotations, so
    running it earlier would leave nothing to scope by and force a full 5.1M-position fetch."""
    import inspect

    from locus import annotate, refresh

    body = inspect.getsource(annotate.run)
    order = [body.index(f'"{s}" in requested') for s in ("clinvar", "alphamissense", "gnomad")]
    assert order == sorted(order), "gnomad must be applied last in annotate.run()"
    # gnomAD is deliberately OUT of the weekly refresh chain: streaming its AF is latency-bound
    # and would burn ~25min per run for nothing. Every other local-DB step must stay in, or a
    # refresh silently drops that annotation from the store (the original AF-disappeared bug).
    for step in ("clinvar", "snpeff", "alphamissense"):
        assert step in refresh._REANNOTATE_STEPS


def test_doctor_flags_missing_java(genome, monkeypatch, capsys):
    """SnpEff/PharmCAT/Haplogrep silently self-skip without a JDK. doctor used to report a green
    'ok' just because the jar existed — that false-green hid SnpEff never running. Guard it."""
    from locus import cli
    from locus.config import settings

    ann = settings.annotations_dir
    (ann / "snpEff").mkdir(parents=True, exist_ok=True)
    (ann / "snpEff" / "snpEff.jar").write_text("")       # jar present…
    monkeypatch.setattr(cli.shell, "resolve_java", lambda: None)  # …but no working Java
    monkeypatch.setattr(cli.shell, "java_version", lambda: None)
    cli.doctor()
    out = capsys.readouterr().out
    assert "needs java" in out, "doctor must flag a present-but-unusable Java-backed tool"

    # With Java working, the same row is a legitimate ok.
    monkeypatch.setattr(cli.shell, "resolve_java", lambda: "/opt/jdk/bin/java")
    monkeypatch.setattr(cli.shell, "java_version", lambda: 'openjdk version "21"')
    cli.doctor()
    assert "needs java" not in capsys.readouterr().out


def test_litvar_pmids(monkeypatch):
    """LitVar2 rsID→PMIDs: keep the newest (highest) PMIDs, capped; reject non-rs ids."""
    from locus import literature

    monkeypatch.setattr(literature, "_litvar_get",
                        lambda path: {"pmids": [100, 300, 200, 50], "pmids_count": 4})
    assert literature.litvar_pmids("rs1800896", recent=2) == ["300", "200"]  # newest first, capped
    assert literature.litvar_pmids("notanrs") == []                          # non-rs id rejected


def test_litvar_findings_dedup(genome, monkeypatch):
    """Variant-level watcher: new papers about a specific rsID you carry, deduped; baseline silent."""
    from locus import ingest, literature, load, refresh
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:  # a clinically-notable rsID + one already-seen PMID
        con.execute("INSERT INTO variants (chrom,pos,ref,alt,rsid,gene,clnsig) "
                    "VALUES ('chr2', 47000000, 'A','G','rs777','MSH2','Pathogenic')")
        con.execute("CREATE TABLE IF NOT EXISTS watch_seen_ids(source VARCHAR, external_id VARCHAR)")
        con.execute("INSERT INTO watch_seen_ids VALUES ('litvar','SEEN9')")

    monkeypatch.setattr(literature, "litvar_pmids", lambda rsid, **k: ["SEEN9", "NEW9"])
    monkeypatch.setattr(literature, "fetch_pubmed_meta",
                        lambda pmids: {"NEW9": literature.PubMedHit(pmid="NEW9", title="fresh finding", abstract="B")})

    check = {"first_run": False}
    f = refresh._litvar_findings(check)
    assert [x.rsid for x in f] == ["rs777"]
    assert "MSH2" in f[0].title and f[0].url.endswith("/NEW9/")
    assert check["new_pmids"] == ["NEW9"]           # SEEN9 excluded

    check2 = {"first_run": True}
    assert refresh._litvar_findings(check2) == []   # baseline: silent
    assert check2["new_pmids"] == ["NEW9"]


def test_litvar_newly_watched_rsid_seeds_silently(genome, monkeypatch):
    """An rsID that ENTERS the watch set (a VUS label lands on a variant you always carried) has an
    entirely unseen back-catalog. It must be seeded silently like the first run — not dumped as
    10-19 "new papers" (the KMT2C / HBG2 floods). Papers on an already-watched rsID still surface."""
    from locus import ingest, literature, load, refresh
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.execute("INSERT INTO variants (chrom,pos,ref,alt,rsid,gene,clnsig) VALUES "
                    "('chr2',47000000,'A','G','rs777','MSH2','Pathogenic'), "
                    "('chr7',152000000,'C','T','rs888','KMT2C','Uncertain_significance')")
        con.execute("CREATE TABLE IF NOT EXISTS watch_seen_ids(source VARCHAR, external_id VARCHAR)")
        # rs777 was watched before (its old paper is seen); rs888 is entering the watch set now.
        con.execute("INSERT INTO watch_seen_ids VALUES ('litvar','OLD1'), ('litvar_rsid','rs777')")

    catalog = {"rs777": ["OLD1", "NEW1"], "rs888": ["BACK1", "BACK2", "BACK3"]}
    monkeypatch.setattr(literature, "litvar_pmids", lambda rsid, **k: catalog[rsid])
    monkeypatch.setattr(literature, "fetch_pubmed_meta", lambda pmids: {
        p: literature.PubMedHit(pmid=p, title=f"paper {p}", abstract="x") for p in pmids})

    check = {"first_run": False}
    f = refresh._litvar_findings(check)
    assert [(x.rsid, x.url.rsplit("/", 2)[1]) for x in f] == [("rs777", "NEW1")], \
        "only the genuinely new paper on the already-watched variant surfaces"
    assert check["new_rsids"] == ["rs888"]                       # now baselined
    assert set(check["new_pmids"]) == {"NEW1", "BACK1", "BACK2", "BACK3"}  # back-catalog seeded, silently

    # Next run: rs888 is watched and its catalog is seen, so a NEW paper on it surfaces.
    with connect(read_only=False) as con:
        load.mark_seen(con, "litvar", check["new_pmids"])
        load.mark_seen(con, "litvar_rsid", check["new_rsids"])
    catalog["rs888"].append("NEW2")
    f2 = refresh._litvar_findings({"first_run": False})
    assert [(x.rsid, x.url.rsplit("/", 2)[1]) for x in f2] == [("rs888", "NEW2")]


def test_litvar_legacy_store_backfills_instead_of_going_silent(genome, monkeypatch):
    """A store from before per-rsID baselining has seen PMIDs but no rsID history. Treating every
    rsID as newly-watched would silence a whole week of real findings; backfill them instead."""
    from locus import ingest, literature, load, refresh
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    with connect(read_only=False) as con:
        con.execute("INSERT INTO variants (chrom,pos,ref,alt,rsid,gene,clnsig) "
                    "VALUES ('chr2',47000000,'A','G','rs777','MSH2','Pathogenic')")
        con.execute("CREATE TABLE IF NOT EXISTS watch_seen_ids(source VARCHAR, external_id VARCHAR)")
        con.execute("INSERT INTO watch_seen_ids VALUES ('litvar','OLD1')")   # PMIDs, no rsID rows

    monkeypatch.setattr(literature, "litvar_pmids", lambda rsid, **k: ["OLD1", "NEW1"])
    monkeypatch.setattr(literature, "fetch_pubmed_meta",
                        lambda pmids: {"NEW1": literature.PubMedHit(pmid="NEW1", title="t", abstract="a")})
    check = {"first_run": False}
    f = refresh._litvar_findings(check)
    assert [x.rsid for x in f] == ["rs777"], "legacy store keeps surfacing new papers"
    assert check["new_rsids"] == ["rs777"], "and the rsID is backfilled so the next run tracks it"


# ── Big Five personality PGIs (their own spot, separate from polygenic risk) ─────────
class _FakeLifter:
    """pyliftover-shaped: 0-based in, [(chrom, 0-based pos, strand, score)] out."""
    def convert_coordinate(self, chrom, pos0):
        table = {("chr1", 99): [("chr1", 1099, "+", 1)],       # plain lift
                 ("chr2", 199): [("chr2", 2199, "-", 1)],      # minus strand -> complement alleles
                 ("chr3", 299): [],                            # failed lift
                 ("chr4", 399): [("chr9", 4399, "+", 1)]}      # cross-chromosome -> drop
        return table.get((chrom, pos0), [])


def test_bigfive_lift_rows():
    from locus.bigfive import lift_rows

    rows = [("1", 100, "A", "G", "0.1"), ("2", 200, "A", "C", "-0.2"),
            ("3", 300, "T", "C", "0.3"), ("4", 400, "G", "T", "0.4")]
    out, st = lift_rows(rows, _FakeLifter())
    assert out == [("1", 1100, "A", "G", "0.1"),        # 1-based out
                   ("2", 2200, "T", "G", "-0.2")]       # A->T, C->G on the minus strand
    assert st == {"in": 4, "lifted": 2, "fail": 1, "cross_chrom": 1, "minus_strand": 1}


def test_bigfive_convert_writes_locus_format(tmp_path, monkeypatch):
    """The GRCh37 SBayesR file becomes a Locus hmPOS_GRCh38 scoring file the existing engine parses."""
    import pyliftover

    from locus import bigfive, download, pgs

    monkeypatch.setattr(download, "bigfive_dir", lambda: tmp_path)
    monkeypatch.setattr(download, "liftover_chain_path", lambda: tmp_path / "chain.gz")
    monkeypatch.setattr(pyliftover, "LiftOver", lambda *_a, **_k: _FakeLifter())
    (tmp_path / "ReGPC_neu_PGI_SBayesR.txt").write_text(
        "Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP LastSampleEff chrid\n"
        "1 rs1 1 100 A G 0.5 0.1 0.01 0.9 0 1:100A,G\n"
        "2 rs2 2 200 A C 0.5 -0.2 0.01 0.9 0 2:200A,C\n")
    out = bigfive.convert("neu")
    variants, meta = pgs.parse_scoring_file(out)
    assert meta["pgs_id"] == "ReGPC_neu" and "GRCh38" in meta["genome_build"]
    assert [(v.chrom, v.pos, v.effect_allele, v.other_allele, v.weight) for v in variants] == [
        ("chr1", 1100, "A", "G", 0.1), ("chr2", 2200, "T", "G", -0.2)]


def test_bigfive_convert_refuses_partial_lift(tmp_path, monkeypatch):
    """A bad chain/file lifts almost nothing; scoring that would report a confident-looking
    number on a fraction of the index. Refuse instead."""
    import pyliftover
    import pytest

    from locus import bigfive, download, shell

    monkeypatch.setattr(download, "bigfive_dir", lambda: tmp_path)
    monkeypatch.setattr(download, "liftover_chain_path", lambda: tmp_path / "chain.gz")
    monkeypatch.setattr(pyliftover, "LiftOver", lambda *_a, **_k: _FakeLifter())
    (tmp_path / "ReGPC_ext_PGI_SBayesR.txt").write_text(
        "Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP LastSampleEff chrid\n"
        + "".join(f"{i} rs{i} 3 300 T C 0.5 0.1 0.01 0.9 0 3:300T,C\n" for i in range(20)))
    with pytest.raises(shell.ToolError) as e:
        bigfive.convert("ext")
    assert "lifted" in str(e.value) and "locus download bigfive" in str(e.value)


def test_bigfive_run_skips_without_weights(genome, monkeypatch):
    """No weights on disk = self-skip with a hint (never a crash, never a network call)."""
    from locus import bigfive, download

    monkeypatch.setattr(download, "bigfive_dir", lambda: genome / "nope")
    monkeypatch.setattr(download, "liftover_chain_path", lambda: genome / "nope" / "chain.gz")
    assert bigfive.run() == []


def test_write_bigfive_refuses_to_wipe_and_is_preserved(genome):
    """Its own table: written by `locus bigfive`, never wiped by an empty compute, and preserved
    across a variant reload exactly like ancestry/pgs. And it must NOT leak into polygenic_risk."""
    from locus import ingest, load, queries
    from locus.bigfive import BigFiveScore
    from locus.config import settings
    from locus.db import connect

    ingest.run(settings.genome_dir, normalize=True)
    load.run()
    assert queries.big_five().scores == [] and "locus bigfive" in queries.big_five().note

    # Synthetic values — never a real person's result.
    load.write_bigfive([BigFiveScore("ext", "Extraversion", 0.5, 75.0, 0.67, "EUR", 1000, 0.99, 0.19)])
    rep = queries.big_five()
    assert [s.trait for s in rep.scores] == ["Extraversion"]
    assert rep.scores[0].expected_shift_sd == round(0.67 * 0.19, 3)
    assert "tilt" in rep.caveat and rep.source
    assert queries.polygenic_risk() == [], "personality indices must stay out of the health PGS answer"

    load.write_bigfive([])   # empty compute keeps the good table
    load.run()               # variant reload preserves it
    with connect(read_only=True) as con:
        assert con.execute("SELECT count(*) FROM personality_pgi").fetchone()[0] == 1


def test_eye_color_blue_allele_is_forward_strand_g():
    """rs12913832: G is the blue allele on the forward strand (GG = blue). It was inverted."""
    from locus import panels

    snp = next(t for t in panels.TAG_SNPS if t.rsid == "rs12913832")
    assert (snp.effect_allele, snp.other_allele) == ("G", "A")
    assert "Blue" in snp.interp[2] and "GG" in snp.interp[2]
    assert "Brown" in snp.interp[0] and "AA" in snp.interp[0]


def test_pgs_percentile_compares_one_variant_set(tmp_path, monkeypatch):
    """PLINK drops some of the sample's variants when scoring the panel; the sample must then be
    re-summed over exactly the panel's kept set, or the percentile compares different sums."""
    import numpy as np

    from locus import pgs

    used = {("1", 100): ("A", 1.0), ("2", 200): ("C", 2.0), ("3", 300): ("G", 50.0)}
    counts = {("1", 100): 1, ("2", 200): 2, ("3", 300): 2}
    ss = pgs.SampleScore(pgs_id="T", raw=105.0, n_total=4, n_used=3, coverage=0.75, used=used, counts=counts)

    vars_file = tmp_path / "T.sscore.vars"
    vars_file.write_text("1:100\n2:200\nX:999\n")  # panel dropped 3:300; X:999 isn't ours
    kept = pgs._scored_variants(vars_file, ss)
    assert kept == {("1", 100), ("2", 200)}
    assert ss.raw_over(kept) == 5.0

    iids = [f"s{i}" for i in range(40)]
    monkeypatch.setattr(pgs, "score_reference", lambda s: (np.arange(40, dtype=float) / 4, kept))
    monkeypatch.setattr(pgs, "_ref_labels", lambda: (iids, {i: "EUR" for i in iids}))
    cmp = pgs.compare_to_reference(ss, "EUR")
    assert cmp.raw == 5.0 and cmp.n_used == 2   # not the 105 summed over a variant the panel lacks
    assert cmp.percentile == 50.0               # 20 of 40 panel scores (0..9.75) fall below 5.0
    cal = pgs.calibrate(ss, "Test", "EUR")
    assert (cal.raw, cal.n_used, cal.coverage) == (5.0, 2, 0.5)


def test_mcp_install_skips_desktop_while_it_is_open(tmp_path, monkeypatch):
    """A running Claude Desktop rewrites its config and silently drops a new entry, so never write it
    then report 'registered'. Non-interactive: skip Desktop (untouched), still register Code."""
    import json

    from locus import mcp_install

    desk, code = tmp_path / "desktop.json", tmp_path / ".mcp.json"
    desk.write_text(json.dumps({"mcpServers": {"other": {"command": "x"}}}))
    monkeypatch.setattr(mcp_install, "desktop_config_path", lambda: desk)
    monkeypatch.setattr(mcp_install, "code_config_path", lambda: code)
    monkeypatch.setattr(mcp_install, "desktop_running", lambda: True)
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)

    assert mcp_install.run() is False
    assert "locus" not in json.loads(desk.read_text())["mcpServers"]   # Desktop left alone
    assert "locus" in json.loads(code.read_text())["mcpServers"]       # Code still registered

    monkeypatch.setattr(mcp_install, "desktop_running", lambda: False)  # once quit, it registers
    assert mcp_install.run() is True
    assert set(json.loads(desk.read_text())["mcpServers"]) == {"other", "locus"}


@pytest.fixture()
def holdback_store(tmp_path):
    """A tiny hand-built store with APOE rows, an APOE-region neighbour, and unrelated rows."""
    import duckdb

    from locus import load
    from locus.config import settings

    base = tmp_path / "data"
    (base / "annotations").mkdir(parents=True)
    settings.data_dir = base
    settings.db_path = base / "locus.duckdb"
    con = duckdb.connect(str(settings.db_path))
    load._create_schema(con)
    con.execute("CREATE TABLE IF NOT EXISTS variants(chrom VARCHAR, pos BIGINT, ref VARCHAR, alt VARCHAR, "
                "rsid VARCHAR, gt VARCHAR, filter VARCHAR, gene VARCHAR, consequence VARCHAR, clnsig VARCHAR, "
                "clndn VARCHAR, clnrevstat VARCHAR, gnomad_af DOUBLE, gnomad_af_grpmax DOUBLE, "
                "am_pathogenicity DOUBLE, am_class VARCHAR)")
    rows = [("chr19", 44908684, "T", "C", "rs429358", "0/1", "PASS", "APOE", "missense", None, None),
            ("chr19", 44909000, "G", "A", "rs999001", "0/1", "PASS", "TOMM40", "intron", None, None),  # in APOE span
            ("chr1", 1000, "A", "G", "rs111", "0/1", "PASS", "GENE1", "missense", "Pathogenic",
             "Alzheimer_disease"),                                                                     # disease keyword
            ("chr7", 117559590, "A", "G", "rs222", "0/1", "PASS", "CFTR", "missense", None, None)]
    con.executemany("INSERT INTO variants (chrom,pos,ref,alt,rsid,gt,filter,gene,consequence,clnsig,clndn) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?)", rows)
    con.executemany("INSERT INTO associations (rsid, chrom, pos, risk_allele, dosage, zygosity, trait, "
                    "mapped_trait, pval, or_beta, pmid) VALUES (?,?,?,?,?,?,?,?,?,?,?)", [
        ("rs7412", "chr19", 44908822, "C", 1, "het", "LDL cholesterol", "LDL cholesterol", 1e-300, 0.5, "1"),
        ("rs555", "chr2", 500, "A", 1, "het", "Late-onset Alzheimer's disease", "Alzheimer disease", 1e-9, 1.1, "2"),
        ("rs666", "chr3", 600, "G", 1, "het", "Height", "body height", 1e-20, 0.1, "3")])
    con.execute("INSERT INTO meta VALUES ('build', 'GRCh38')")
    con.close()

    clinvar = base / "annotations" / "clinvar.chr.vcf"
    clinvar.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr19,length=60000000>\n"
        '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr19\t44905579\t1\tA\tG\t.\t.\tGENEINFO=APOE:348\n"
        "chr19\t44911194\t2\tA\tG\t.\t.\tGENEINFO=APOE:348|APOC1:341\n")
    subprocess.run(["bgzip", "-f", str(clinvar)], check=True)
    return base


def test_holdback_hides_everywhere_and_comes_back(holdback_store):
    from locus import holdback, queries, refresh

    assert queries.lookup_by_gene("APOE").total == 1          # nothing held back by default
    holdback.add_preset("alzheimers")

    page = queries.lookup_by_gene("APOE")
    assert page.total == 0 and "held back" in page.note
    assert "held back" in queries.lookup_by_rsid("rs429358").note
    assert not queries.variant_dossier("rs429358").found
    # Hidden by position (ClinVar's APOE span), by disease keyword — not just by gene label.
    assert queries.lookup_by_rsid("rs999001").total == 0
    assert queries.lookup_by_gene("GENE1").total == 0
    assert queries.lookup_by_gene("CFTR").total == 1          # unrelated rows untouched
    # rs7412 is hidden even under an innocuous trait: its genotype would reveal APOE status.
    traits = {h.trait for h in queries.gwas_associations(max_carrier_freq=None).hits}
    assert traits == {"Height"}
    assert "held back" in queries.gwas_associations(trait="alzheimer").note
    # Raw SQL sees the same filtered store and can't step around it.
    assert queries.run_sql("SELECT count(*) FROM variants")["rows"] == [[1]]
    for bad in ("SELECT * FROM locus.variants", "SELECT * FROM query('select 1')",
                "SELECT * FROM read_csv('x.vcf')", "SELECT * FROM 'data/genome/x.vcf.gz'"):
        with pytest.raises(ValueError):
            queries.run_sql(bad)
    assert "held_back" in queries.overview()
    # Weekly report: stored in full, but held findings aren't written/printed.
    f_held = refresh.Finding(source="pubmed", kind="paper", tier="weak", title="APOE e4 and dementia", gene="APOE")
    f_ok = refresh.Finding(source="pubmed", kind="paper", tier="weak", title="CFTR modifiers", gene="CFTR")
    assert refresh._shown([f_held, f_ok]) == [f_ok]

    assert holdback.remove("alzheimers")
    assert queries.lookup_by_gene("APOE").total == 1 and queries.lookup_by_rsid("rs999001").total == 1


def test_holdback_empty_note_does_not_depend_on_genotype(holdback_store):
    """'Hidden' vs 'shown' must not reveal whether the person carries something: with a holdback on,
    EVERY empty lookup carries the same caveat, held-topic or not."""
    from locus import holdback, queries

    holdback.add_preset("huntington")
    note_absent = queries.lookup_by_rsid("rs123456789").note        # simply not in the store
    assert note_absent and "held back" in note_absent
    assert queries.lookup_by_rsid("rs222").note is None              # a real hit needs no caveat


def test_holdback_custom_topic_validation(holdback_store):
    from locus import holdback

    holdback.add_custom("mine", genes=["cftr"], keywords=["cystic fibrosis"])
    assert holdback.is_held(gene="CFTR") and holdback.is_held(text="Cystic Fibrosis carrier")
    with pytest.raises(ValueError):
        holdback.add_custom("bad", genes=["APOE'; DROP TABLE variants; --"])
    with pytest.raises(ValueError):
        holdback.add_custom("empty")


def test_risk_allele_freq_matching():
    """Risk-allele frequency from split biallelic panel records — never a guess on a mismatch."""
    from locus.gwas import risk_allele_freq

    assert risk_allele_freq([("A", "G", 0.2)], "G") == 0.2                    # risk = ALT
    assert risk_allele_freq([("A", "G", 0.2)], "A") == pytest.approx(0.8)     # risk = REF
    assert risk_allele_freq([("A", "G", 0.2), ("A", "T", 0.1)], "A") == pytest.approx(0.7)  # multiallelic REF
    assert risk_allele_freq([("A", "G", 0.2), ("A", "T", 0.1)], "T") == 0.1
    assert risk_allele_freq([("A", "C", 0.3)], "G") is None                   # not in the panel: unknown, no flip
    assert risk_allele_freq([], "A") is None


def test_annotate_frequencies_panel_and_fallback(monkeypatch):
    from locus import gwas

    def mk(rsid, pos, risk):
        return gwas.Carried(rsid, "chr1", pos, risk, 1, "heterozygous", "T", "t", 1e-9, "1.1", "1")

    carried = [mk("rs1", 10, "G"), mk("rs2", 20, "T")]
    monkeypatch.setattr(gwas, "panel_allele_freqs", lambda pos, sp: {("chr1", 10): [("A", "G", 0.1)]})
    assert gwas.annotate_frequencies(carried, "EUR") == "1000 Genomes EUR"
    assert carried[0].risk_af == 0.1 and carried[0].carrier_freq == pytest.approx(0.19)  # 1-(0.9)^2
    assert carried[1].carrier_freq is None                                              # not in panel

    def no_panel(pos, sp):
        raise FileNotFoundError
    carried = [mk("rs1", 10, "G")]
    monkeypatch.setattr(gwas, "panel_allele_freqs", no_panel)
    monkeypatch.setattr(gwas, "_gnomad_freqs", lambda c: {("chr1", 10, "G"): 0.05})
    assert gwas.annotate_frequencies(carried, "EUR") == "gnomAD (global)"
    assert carried[0].risk_af == 0.05


def test_gwas_rarity_ranking_and_cap(tmp_path):
    """Default view: carried by <= half of people, rarest first; the note counts what it left out."""
    from locus import gwas, load, queries
    from locus.config import settings

    settings.data_dir = tmp_path / "data"
    settings.db_path = settings.data_dir / "locus.duckdb"
    settings.data_dir.mkdir(parents=True)

    def mk(rsid, cf, p):
        return gwas.Carried(rsid, "chr1", int(rsid[2:]), "A", 1, "heterozygous", f"trait {rsid}", "t", p, "1.1",
                            "1", risk_af=None if cf is None else 1 - (1 - cf) ** 0.5, carrier_freq=cf,
                            af_source=None if cf is None else "1000 Genomes EUR")

    load.write_associations([mk("rs1", 0.9, 1e-50), mk("rs2", 0.04, 1e-9), mk("rs3", 0.3, 1e-12),
                             mk("rs4", None, 1e-30)])
    page = queries.gwas_associations()
    assert [h.rsid for h in page.hits] == ["rs2", "rs3"]           # rarest first, common + unknown dropped
    assert "1 more-common and 1 unknown-frequency" in page.note and "1000 Genomes EUR" in page.note
    allp = queries.gwas_associations(max_carrier_freq=None, sort="significance")
    assert [h.rsid for h in allp.hits] == ["rs1", "rs4", "rs3", "rs2"]
    assert [h.rsid for h in queries.gwas_associations(max_carrier_freq=1).hits][-1] == "rs4"  # unknown last
    assert [h.rsid for h in queries.gwas_associations(rsid="rs1", max_carrier_freq=None).hits] == ["rs1"]
    with pytest.raises(ValueError):
        queries.gwas_associations(sort="bogus")


def test_refresh_reads_full_store_despite_holdback(holdback_store):
    """Refresh must keep watching held genes (else un-holding reveals a gap): reads bypass the views."""
    from locus import holdback
    from locus.db import connect

    holdback.add_preset("alzheimers")
    with connect(read_only=True) as con:
        filtered = con.execute("SELECT count(*) FROM variants").fetchone()[0]
    with holdback.bypass(), connect(read_only=True) as con:
        full = con.execute("SELECT count(*) FROM variants").fetchone()[0]
    assert (filtered, full) == (1, 4)


def test_called_alleles_haploid_is_not_read_as_diploid():
    """cyvcf2 haploid calls are [allele, phased]: gt[1] is the phased FLAG, not a second allele."""
    from locus.vcfutils import called_alleles

    assert called_alleles("A", ["G"], [0, 1, False]) == ["A", "G"]
    assert called_alleles("A", ["G"], [1, False]) == ["G"]        # hemizygous ALT — not "A/G"
    assert called_alleles("A", ["G"], [0, True]) == ["A"]         # hemizygous REF — not two copies
    assert called_alleles("A", ["G"], [-1, -1, False]) is None
    assert called_alleles("A", ["G"], [0, 1]) == ["A", "G"]       # no phase flag at all


def test_risk_dosage_hemizygous():
    from locus.gwas import _risk_dosage

    assert _risk_dosage("A", ["G"], [1, False], "G") == 1
    assert _risk_dosage("A", [], [0, False], "A") == 1           # was 2: phased flag read as allele 0


def test_pgs_resolve_effect_never_flips_onto_reference():
    """The GWAS false-carry bug, PGS edition: at a hom-ref site a score pair that doesn't contain REF
    must not be 'rescued' by complementing it onto REF unless the whole score is strand-mixed."""
    from locus.pgs import resolve_effect

    g = lambda *a: [*a, False]  # noqa: E731
    assert resolve_effect("G", [], g(0, 0), "A", "G") == (0, "A")          # forward, REF in pair
    assert resolve_effect("G", [], g(0, 0), "G", "A") == (2, "G")
    assert resolve_effect("G", ["A"], g(0, 1), "A", "G") == (1, "A")
    assert resolve_effect("G", [], g(0, 0), "T", "C") is None              # pair lacks REF; flip off
    assert resolve_effect("G", [], g(0, 0), "T", "C", allow_flip=True) == (0, "A")   # mixed file: flip
    assert resolve_effect("G", [], g(0, 0), "A", "C") is None              # third-allele pair: no fit
    assert resolve_effect("A", ["T"], g(0, 1), "T", "A") == (1, "T")       # palindromic, forward file
    assert resolve_effect("A", ["T"], g(0, 1), "T", "A", keep_palindromic=False) is None
    assert resolve_effect("A", ["G"], [1, False], "G", "A") == (2, "G")    # haploid = homozygous, like PLINK
    assert resolve_effect("A", ["G"], g(0, 1), "G", "") == (1, "G")        # one allele known: forward


def test_pgs_strand_mode():
    from locus.pgs import ScoreVariant, strand_mode

    calls = {("chr1", i): ("G", [], [0, 0, False]) for i in range(1, 201)}
    fwd = [ScoreVariant("chr1", i, "A", "G", 0.1) for i in range(1, 200)] + [ScoreVariant("chr1", 200, "T", "C", 0.1)]
    assert strand_mode(fwd, calls)[0] == "forward"                          # 1 flip in 200 = 0.5%
    rev = [ScoreVariant("chr1", i, "T", "C", 0.1) for i in range(1, 101)] + \
          [ScoreVariant("chr1", i, "A", "G", 0.1) for i in range(101, 201)]
    mode, rate = strand_mode(rev, calls)
    assert mode == "mixed" and rate == 0.5


def test_pgs_parser_skips_unharmonized_positions(tmp_path):
    """An empty hm_pos means 'could not map to GRCh38' — never fall back to the original coordinate."""
    from locus.pgs import parse_scoring_file

    f = tmp_path / "s.txt"
    f.write_text("chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\n"
                 "1\t1000\tA\tG\t0.1\t1\t2000\n"
                 "1\t3000\tC\tT\t0.2\t\t\n")
    vs, _ = parse_scoring_file(f)
    assert [(v.chrom, v.pos) for v in vs] == [("chr1", 2000)]


def test_ancestry_harmonize_no_flip_and_haploid():
    from locus.ancestry import _gt_vs_panel

    assert _gt_vs_panel("A", ["G"], [0, 1, False], "A", "G") == "0/1"
    assert _gt_vs_panel("A", ["C"], [1, 1, False], "A", "G") == "./."   # third allele: was read as 1/1
    assert _gt_vs_panel("A", ["G"], [1, False], "A", "G") == "1/1"      # male X, PLINK's coding
