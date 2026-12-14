"""Locus MCP server — lets Claude query your genome.

A stdio MCP server exposing read-only tools over the DuckDB store. Returns
typed Pydantic models so the SDK emits a precise output schema, and paginates
everything (Claude Code truncates MCP output past ~10k tokens).

Run directly (``python -m locus.mcp_server``) or via ``locus serve mcp``.
Register with Claude Code:

    claude mcp add --scope project --transport stdio locus -- uv run locus-mcp
"""

from __future__ import annotations

from mcp.server.fastmcp import FastMCP
from pydantic import BaseModel, Field

from . import queries
from .db import db_exists

mcp = FastMCP("locus")


# Tools must return an object-typed structured output. A bare ``list[...]`` makes
# FastMCP emit a generic ``{"result": [...]}`` wrapper schema that strict MCP
# clients (e.g. Claude Desktop) refuse to dispatch a call against — the request
# never even reaches the server. Wrap list returns in a named model so the output
# schema matches the working tools (like VariantPage).
class PolygenicRiskReport(BaseModel):
    scores: list[queries.PgsResult] = Field(description="One entry per curated polygenic score")


class StructuralVariantsResult(BaseModel):
    total: int = Field(description="Number of CNV/SV records overlapping the region")
    hits: list[queries.StructuralHit]


class LiteratureHit(BaseModel):
    pmid: str
    title: str
    abstract: str = ""
    journal: str = ""
    year: str = ""
    gene: str = ""
    url: str = Field(description="PubMed link")


class LiteratureResult(BaseModel):
    query: str
    total: int
    hits: list[LiteratureHit]
    note: str


class StudyVariantsResult(BaseModel):
    pmid: str
    total: int = Field(description="Variants the study reported")
    carried: int = Field(description="How many this genome carries a non-reference allele at")
    markers: list[queries.MarkerGenotype]
    note: str


def _require_db() -> str | None:
    if not db_exists():
        return "No Locus database found. Build it first with `locus pipeline`."
    return None


@mcp.tool()
def genome_overview() -> dict:
    """Summarize the loaded genome: variant counts, genome build, and how much is
    annotated (ClinVar, gnomAD, pharmacogenomics). Call this first to see what's available.
    If `held_back` is present, the person has chosen not to see those topics — respect it."""
    err = _require_db()
    if err:
        return {"error": err}
    return queries.overview()


@mcp.tool()
def lookup_variant_by_rsid(rsid: str) -> queries.VariantPage:
    """Look up variant(s) by dbSNP rsID (e.g. 'rs1799853'). Returns the genotype and
    any ClinVar/gnomAD annotations carried for that variant."""
    return queries.lookup_by_rsid(rsid)


@mcp.tool()
def lookup_variants_in_gene(gene: str, limit: int = 100, offset: int = 0) -> queries.VariantPage:
    """List variants in a gene by HGNC symbol (e.g. 'BRCA1'). Paginated — pass offset to page.
    `total` is the full match count. Requires the SnpEff annotation step to have run."""
    return queries.lookup_by_gene(gene, limit=limit, offset=offset)


@mcp.tool()
def lookup_variants_in_region(region: str, limit: int = 200, offset: int = 0) -> queries.VariantPage:
    """List variants in a genomic region. `region` is 'chr7:117480000-117670000' (1-based, chr-prefixed)
    or a single position 'chr7:117559590'. Paginated."""
    return queries.lookup_by_region(region, limit=limit, offset=offset)


@mcp.tool()
def clinical_findings(gene: str = "", significance: str = "", limit: int = 100, offset: int = 0) -> queries.VariantPage:
    """ClinVar clinical findings in this genome. With no args, returns pathogenic / likely-pathogenic
    variants. Optionally filter by `gene` (HGNC symbol) and/or `significance` substring
    (e.g. 'pathogenic', 'risk_factor', 'drug_response'). Always confirm health-relevant hits clinically."""
    return queries.clinical_findings(
        gene=gene or None, significance=significance or None, limit=limit, offset=offset
    )


@mcp.tool()
def pharmacogenomics(gene: str = "", drug: str = "") -> queries.PgxResult:
    """Pharmacogenomic results from PharmCAT: star-allele diplotypes, metabolizer phenotypes, and
    CPIC/DPWG drug guidance. Filter by `gene` (e.g. 'CYP2C19') or `drug` (e.g. 'clopidogrel').
    Some genes report 'Unknown'/'No Result' — notably CYP2D6, whose calling needs copy-number data
    from raw reads that Locus does not process. Treat those as "not determined", not "normal".
    Requires the PharmCAT annotation step to have run."""
    return queries.pharmacogenomics(gene=gene or None, drug=drug or None)


@mcp.tool()
def allele_frequency(region: str) -> queries.VariantPage:
    """How common is a variant? Returns gnomAD allele frequencies for variants at a position/region
    ('chr1:55052000' or 'chr1:55050000-55060000'). Low gnomad_af = rare. Frequencies are carried for
    the variants where rarity is informative — those ClinVar has classified or AlphaMissense calls
    pathogenic; other variants return a null gnomad_af rather than a frequency."""
    return queries.allele_frequency(region)


@mcp.tool()
def structural_variants(region: str, limit: int = 100) -> StructuralVariantsResult:
    """Copy-number (CNV) and structural (SV) events overlapping a region ('chr1:1000000-2000000').
    For CNVs, `cn` is the estimated copy number (2 = normal diploid)."""
    hits = queries.structural_overlap(region, limit=limit)
    return StructuralVariantsResult(total=len(hits), hits=hits)


@mcp.tool()
def predicted_damaging(gene: str = "", limit: int = 100) -> queries.VariantPage:
    """Rare, predicted-damaging missense variants from AlphaMissense — the 'ClinVar is silent' set:
    variants ClinVar has NOT classified but AlphaMissense scores as likely pathogenic. Optionally
    filter by gene. Use this when ClinVar returns nothing for a gene of interest. These are
    computational predictions, not clinical assertions — far weaker evidence than a ClinVar
    pathogenic call, and most are benign in reality. Rarity filtering is best-effort: gnomAD
    frequencies are only carried for some variants, so a hit is not guaranteed to be rare."""
    err = _require_db()
    if err:
        return {"error": err}  # type: ignore[return-value]
    return queries.predicted_damaging(gene=gene or None, limit=limit)


@mcp.tool()
def secondary_findings(limit: int = 100) -> queries.VariantPage:
    """ACMG SF v3.3 secondary (incidental) findings: pathogenic / likely-pathogenic ClinVar variants
    in the 84 medically-actionable genes ACMG recommends reporting (cancer, cardiac, metabolic).
    ACMG's recessive genes are reported only when two P/LP variants are present, so single carriers
    are excluded by design. Empty is the common, reassuring result — but it means "no P/LP ClinVar
    variant in these 84 genes", NOT a clean bill of health: it cannot see variants ClinVar hasn't
    classified, non-coding or structural variants, or any gene off this list. Confirm hits clinically."""
    err = _require_db()
    if err:
        return queries.VariantPage(total=0, limit=limit, offset=0, hits=[])
    return queries.secondary_findings(limit=limit)


@mcp.tool()
def carrier_status(limit: int = 100) -> queries.CarrierReport:
    """Carrier status for common recessive conditions — which ones this person carries ONE
    pathogenic copy of. This is about their children, not their own health: a carrier is
    typically unaffected. It matters when both partners carry the same condition (1-in-4 risk per
    pregnancy), so frame results around family planning and a genetic counselor, never as a
    personal diagnosis. 'likely_affected' = two pathogenic copies (phase unknown from a VCF, so a
    compound-het is presumed, not proven).

    IMPORTANT: always report the `not_assessed` list alongside any result. This is a curated panel
    of VCF-assessable conditions, not a clinical carrier screen — and several of the most
    important screens (SMN1/spinal muscular atrophy, FMR1/Fragile X) CANNOT be answered from this
    data at all. An empty `hits` list is NOT a negative carrier screen; do not present it as one."""
    err = _require_db()
    if err:
        return queries.CarrierReport(total=0, hits=[], not_assessed=[], panel_size=0, note=err)
    return queries.carrier_status(limit=limit)


@mcp.tool()
def traits(category: str = "") -> queries.TraitsReport:
    """Single-SNP traits/wellness (lactose, caffeine, alcohol flush, earwax, eye color, muscle type),
    the HLA-B*57:01 abacavir-hypersensitivity screening proxy, and the mtDNA maternal-lineage
    haplogroup. Filter by `category`: 'wellness' | 'pharmacogenomic' | 'maternal lineage' (the
    haplogroup lives under the last one). Call with no filter to see everything. Informational,
    not diagnostic. Requires `locus traits` to have run."""
    err = _require_db()
    if err:
        return queries.TraitsReport(total=0, traits=[])
    return queries.traits(category=category or None)


@mcp.tool()
def ancestry() -> queries.AncestrySummary:
    """Estimated biogeographic ancestry: continental proportions (k-NN over 1000 Genomes + HGDP) and the
    PCA placement. Continental ancestry is reliable; finer/admixed breakdowns are approximate.
    Requires `locus ancestry` to have run."""
    err = _require_db()
    if err:
        return {"error": err}  # type: ignore[return-value]
    return queries.ancestry()


@mcp.tool()
def polygenic_risk() -> PolygenicRiskReport:
    """Polygenic (aggregate) risk scores for the curated set (coronary artery disease, LDL
    cholesterol, type 2 diabetes, Lp(a)) — call it to see what is actually scored, reported as
    an ancestry-matched percentile where available. Percentiles are only meaningful within the matched
    ancestry; these are research-grade estimates, not diagnoses. Requires `locus ancestry` to have run."""
    err = _require_db()
    if err:
        return PolygenicRiskReport(scores=[])
    return PolygenicRiskReport(scores=queries.polygenic_risk())


@mcp.tool()
def big_five() -> queries.BigFiveReport:
    """Big Five personality polygenic indices — extraversion, agreeableness, conscientiousness,
    neuroticism, openness — from Schwaba et al. (Nature 2026), each as an ancestry-matched percentile
    with a z-score and the expected shift in the actual trait (in SD). Deliberately SEPARATE from
    `polygenic_risk`: a personality index is a weak behavioural tilt (these explain ~1–4% of variance),
    not disease liability — always relay the `caveat`. Requires `locus bigfive` to have run."""
    err = _require_db()
    if err:
        return queries.BigFiveReport(scores=[], note=err)
    return queries.big_five()


@mcp.tool()
def gwas_associations(trait: str = "", limit: int = 100, sort: str = "rarity",
                      max_carrier_freq: float = queries.DEFAULT_MAX_CARRIER_FREQ,
                      new_since: str = "", offset: int = 0) -> queries.AssociationPage:
    """GWAS Catalog risk alleles THIS genome carries (genome-wide significant, p<5e-8), optionally
    filtered by `trait` substring (e.g. 'type 2 diabetes', 'height'). WEAK / EXPLORATORY: single hits
    with tiny effects — do NOT sum them or read them like a calibrated score (use polygenic_risk for
    that). Requires `locus gwas` to have run.

    Default: only risk alleles carried by <= half of people of the person's ancestry (`carrier_freq`),
    rarest first — most people carry about half of all common risk alleles, so the full list is close
    to "everything". `max_carrier_freq=1` shows all; `sort="significance"` orders by p-value. Rare is
    distinctive, not necessarily important: weigh the p-value too.

    `new_since` (ISO date, e.g. '2026-12-01') keeps only associations first seen by a refresh on or
    after that date — the per-variant rows behind `whats_new`'s rolled-up "N new GWAS associations"
    lines. Page with `limit`/`offset`; `total` is the full match."""
    err = _require_db()
    if err:
        return queries.AssociationPage(total=0, limit=limit, offset=0, hits=[])
    return queries.gwas_associations(trait=trait or None, limit=limit, offset=offset, sort=sort,
                                     max_carrier_freq=max_carrier_freq, new_since=new_since or None)


@mcp.tool()
def whats_new(since: str = "", tier: str = "", source: str = "", kind: str = "", run: str = "",
              limit: int = queries.WHATS_NEW_LIMIT, offset: int = 0) -> queries.WhatsNew:
    """What changed about THIS genome — the deterministic changelog written by `locus refresh`
    (e.g. ClinVar variants you carry that were newly classified pathogenic or reclassified).
    Ranked strongest-first.

    SCOPE — by default this covers the LATEST refresh run only. To look further back pass `since`
    (ISO date like '2026-06-01': every run from then on) or `run` (one run's timestamp from the
    `runs` list — a date prefix like '2026-11-08' works — or 'all' for the whole history). `runs`
    lists the last 12 runs with per-tier counts, so check it for strong/moderate lines in earlier
    runs; `whats_new(run='all', tier='strong')` finds them across the whole history.

    FILTERS — `tier` ('strong'|'moderate'|'weak'|'info'), `source` ('clinvar'|'clingen'|'cpic'|
    'gwas'|'litvar'|'pubmed'|'pgs_catalog') and `kind` narrow within the scope.

    COMPLETENESS — `total`, `counts_by_tier` and `groups` always describe everything that matches.
    `findings` is one page of it (`limit`/`offset`), though the first page always includes every
    strong and moderate line. Read `truncated` and `showing` before summarising: if `truncated` is
    true you have NOT seen everything — page with `next_offset` or say what you left out.

    Lines with `n` > 1 are roll-ups: new GWAS associations are one line per paper (get the
    per-variant rows from `gwas_associations(new_since=...)`), and ClinVar relabels within the
    benign range are one line per run. Empty if refresh hasn't run."""
    err = _require_db()
    if err:
        return queries.WhatsNew(total=0, counts_by_tier={}, findings=[], scope=err)
    return queries.whats_new(since=since or None, tier=tier or None, limit=limit, offset=offset,
                             source=source or None, kind=kind or None, run=run or None)


@mcp.tool()
def ask_about(query: str, limit: int = 50) -> queries.AskResult:
    """On-demand: given a condition/trait name OR a paper's rsIDs (space/comma-separated), report what
    THIS genome carries. rsIDs → live genotype lookup at those positions (hom-ref-aware) plus any
    ClinVar/AlphaMissense we already have; a trait name → your carried GWAS associations for it. This is
    the 'keep up with new studies' tool: paste rsIDs from a new paper to see your genotypes. Weak
    single-variant evidence — informational, not diagnostic."""
    import re as _re

    err = _require_db()
    if err:
        return queries.AskResult(query=query, mode="error", markers=[], associations=[], note=err)
    rsids = _re.findall(r"rs\d+", query, _re.IGNORECASE)
    if rsids:
        import contextlib
        import sys

        from . import gwas, holdback

        spec = holdback.load()
        held = [r for r in rsids if holdback.is_held(rsid=r, spec=spec)]
        # markers_genotypes shells out and logs to stdout; redirect to stderr so it can't
        # corrupt the stdio JSON-RPC stream (safe — FastMCP isn't writing during this sync call).
        with contextlib.redirect_stdout(sys.stderr):
            rows = gwas.ask_markers([r for r in rsids if r not in held]) if len(held) < len(rsids) else []
        kept = [r for r in rows if not holdback.is_held(rsid=r.get("rsid"), gene=r.get("gene"),
                                                       chrom=r.get("chrom"), pos=r.get("pos"), spec=spec)]
        held += [r["rsid"] for r in rows if r not in kept]
        markers = [queries.MarkerGenotype(**r) for r in kept]
        note = ("Live genotype lookup at the requested SNPs (Ensembl GRCh38 coords, hom-ref-aware). "
                "Single-variant evidence — confirm context before interpreting."
                if markers else "No genotypes to show for those rsIDs.")
        if held:
            note += " " + holdback.held_message(", ".join(held))
        return queries.AskResult(query=query, mode="rsids", markers=markers, associations=[], note=note)
    page = queries.gwas_associations(trait=query, limit=limit)
    note = page.note if page.hits else ("No carried GWAS associations for that trait. Run `locus gwas` "
                                        "first, or pass rsIDs to genotype specific variants.")
    return queries.AskResult(query=query, mode="trait", markers=[], associations=page.hits, note=note)


@mcp.tool()
def literature_for(query: str, since: str = "") -> LiteratureResult:
    """Latest PubMed research on a gene ('BRCA2'), an rsID ('rs7903146'), or a topic, to read in
    the context of THIS genome. Returns raw paper titles + abstracts + PubMed links for you to
    summarize and relate to the person's variants — it does NOT itself filter by genotype. Optionally
    pass `since` (ISO date like '2026-01-01') to limit to recent papers. Informational, not diagnostic."""
    import contextlib
    import sys

    from . import holdback, literature

    spec = holdback.load()
    if holdback.query_is_held(query, spec):
        return LiteratureResult(query=query, total=0, hits=[], note=holdback.held_message(f"'{query}'"))
    # pubmed_search logs to stdout; keep it off the stdio JSON-RPC stream.
    with contextlib.redirect_stdout(sys.stderr):
        raw = literature.literature_for(query, since=since or None)
    raw = [h for h in raw if not holdback.is_held(gene=h.gene, text=f"{h.title} {h.abstract}", spec=spec)]
    hits = [LiteratureHit(pmid=h.pmid, title=h.title, abstract=h.abstract, journal=h.journal,
                          year=h.year, gene=h.gene, url=h.url) for h in raw]
    note = ("Recent PubMed papers matching the query. Summarize them against the genome's other "
            "findings; single papers are not clinical guidance." if hits
            else "No PubMed papers found (or the lookup failed). Try a broader query or drop `since`.")
    return LiteratureResult(query=query, total=len(hits), hits=hits, note=note)


@mcp.tool()
def variants_in_study(pmid: str) -> StudyVariantsResult:
    """Given the PubMed ID of a GWAS study, pull the variants it reported (via the GWAS Catalog) and
    show which ones THIS genome carries — live, hom-ref-aware genotyping. Answers 'this new paper
    found N variants, which do I have?'. Weak single-variant evidence — informational, not diagnostic."""
    err = _require_db()
    if err:
        return StudyVariantsResult(pmid=pmid, total=0, carried=0, markers=[], note=err)
    import contextlib
    import sys

    from . import holdback, literature

    with contextlib.redirect_stdout(sys.stderr):
        res = literature.study_variants(pmid)
    spec = holdback.load()
    kept = [m for m in res["markers"] if not holdback.is_held(
        rsid=m.get("rsid"), gene=m.get("gene"), chrom=m.get("chrom"), pos=m.get("pos"), spec=spec)]
    n_held = len(res["markers"]) - len(kept)
    markers = [queries.MarkerGenotype(**m) for m in kept]
    note = res["note"]
    if n_held:
        # The study-level counts would leak what's hidden; restate them over what's shown.
        carried = sum(1 for m in kept if literature._is_carried(m.get("genotype"), m.get("ref")))
        note = (f"Showing {len(kept)} of the study's variants; you carry a non-reference allele at {carried} "
                f"of those. {n_held} variant(s) are in topics this person holds back and are not shown.")
        return StudyVariantsResult(pmid=pmid, total=len(kept), carried=carried, markers=markers, note=note)
    return StudyVariantsResult(pmid=pmid, total=res["total"], carried=res["carried"],
                               markers=markers, note=note)


class GeneDiseaseAssertion(BaseModel):
    disease: str
    mondo: str
    inheritance: str = Field(description="Mode of inheritance: AD | AR | XL | …")
    classification: str = Field(description="Definitive > Strong > Moderate > Limited > Disputed > Refuted")
    date: str
    panel: str
    url: str


class GeneDiseaseResult(BaseModel):
    gene: str
    total: int
    assertions: list[GeneDiseaseAssertion]
    note: str


@mcp.tool()
def gene_disease_validity(gene: str) -> GeneDiseaseResult:
    """Is a GENE itself established as causing disease? Returns ClinGen's expert-curated
    gene-disease validity classifications for a gene (Definitive → Strong → Moderate → Limited →
    Disputed → Refuted), strongest first. Use this to judge whether a gene *matters* — distinct
    from whether a specific variant is pathogenic (that's `clinical_findings`/`variant_dossier`).

    A "Definitive" link means the gene-disease relationship is real; it does NOT mean the person's
    particular variant is pathogenic. An empty result means ClinGen hasn't curated this gene, not
    that the gene is benign. Reads a local file — nothing about the genome leaves the machine."""
    from . import clingen, holdback

    if holdback.is_held(gene=gene):
        return GeneDiseaseResult(gene=gene, total=0, assertions=[], note=holdback.held_message(f"Gene {gene}"))
    hits = clingen.for_gene(gene)
    assertions = [GeneDiseaseAssertion(disease=a.disease, mondo=a.mondo, inheritance=a.moi,
                                       classification=a.classification, date=a.date, panel=a.panel,
                                       url=a.url) for a in hits]
    note = ("ClinGen gene-disease VALIDITY — whether the gene causes the disease, not whether this "
            "genome's variant is pathogenic. Confirm any variant-level question separately." if hits
            else f"ClinGen has no curated gene-disease assertion for {gene}. That is 'not curated', "
                 "not 'no disease association' — run `locus download clingen` if you haven't.")
    return GeneDiseaseResult(gene=gene, total=len(assertions), assertions=assertions, note=note)


@mcp.tool()
def variant_dossier(rsid: str) -> queries.VariantDossier:
    """Everything this genome knows about ONE variant, in a single call: genotype/zygosity, gene,
    consequence, the ClinVar call and its review status, the AlphaMissense prediction, gnomAD
    frequency, whether the gene is ACMG-actionable or on the carrier panel, any carried GWAS
    associations, and a literature link.

    Prefer this over assembling a picture from separate lookups. The evidence types routinely
    DISAGREE and only mean something together — an AlphaMissense "pathogenic" call looks alarming
    until you see ClinVar calls it benign and 40% of people carry it. Precedence: ClinVar (with its
    review status) outranks AlphaMissense, which is a prediction and never overrides a benign call;
    a high gnomAD frequency argues strongly against a severe effect regardless of prediction. If
    the fields conflict, say so rather than reporting the scariest one. A variant not found is
    almost certainly homozygous-reference, not 'ruled out'."""
    err = _require_db()
    if err:
        return queries.VariantDossier(rsid=rsid, found=False, literature_url="", note=err)
    return queries.variant_dossier(rsid)


# ── Guided workflows ─────────────────────────────────────────────────────────────
# Prompts, not tools: they don't fetch anything, they tell Claude which tools to combine and how
# to frame the answer. Each encodes the caveats that are easy to omit when improvising, and the
# ordering that keeps a weak signal from being reported like a strong one.
@mcp.prompt(title="Annual genome review")
def annual_review() -> str:
    """A yearly pass over what's changed and what matters."""
    return (
        "Give me an annual review of my genome. Please:\n"
        "1. `whats_new` first, with `since` set to a year ago (its default is only the latest weekly "
        "run) — what changed since the last review (ClinVar reclassifications rank above everything "
        "else; new literature is context, not news). Check `truncated` before summarising.\n"
        "2. `secondary_findings` (ACMG-actionable) and `carrier_status`. For carrier_status, "
        "always report its `not_assessed` list — an empty result is not a negative screen.\n"
        "3. `pharmacogenomics` — flag anything relevant to medications I might be prescribed.\n"
        "4. `polygenic_risk` — percentiles only, and only within my matched ancestry.\n"
        "Lead with anything actionable. If nothing is actionable, say that plainly rather than "
        "padding. Be explicit about what this review cannot see (non-coding, structural, repeat "
        "expansions, anything ClinVar hasn't classified). Not medical advice."
    )


@mcp.prompt(title="Before starting a new medication")
def new_medication(drug: str = "") -> str:
    """Check a drug against this genome's pharmacogenomics."""
    d = drug or "the drug I name"
    return (
        f"I may be prescribed {d}. Check my genome:\n"
        f"1. `pharmacogenomics` filtered by that drug, and by the gene that metabolizes it.\n"
        f"2. Report my diplotype and metabolizer phenotype, then the CPIC/DPWG guidance verbatim "
        f"rather than paraphrasing dosing advice.\n"
        f"3. If the gene reports 'Unknown' or 'No Result' (CYP2D6 often does — it needs "
        f"copy-number data from raw reads that Locus does not process), say the result is NOT "
        f"DETERMINED. Never present that as 'normal'.\n"
        f"This is decision-support for a prescriber, not a reason to change any dose myself."
    )


@mcp.prompt(title="Family planning / carrier check")
def family_planning() -> str:
    """Carrier status framed for a couple, not for me."""
    return (
        "Walk me through my carrier status for family planning.\n"
        "1. `carrier_status`. Explain that carrier = one copy = typically silent for me, and that "
        "it only matters if a partner carries the same condition (1-in-4 risk per pregnancy).\n"
        "2. Report the `not_assessed` list prominently — SMN1 (spinal muscular atrophy) and FMR1 "
        "(Fragile X) are among the most important screens offered and this data CANNOT answer "
        "them. Do not let an empty result read as a clean screen.\n"
        "3. Note that this is a curated panel, not a clinical carrier screen (ACMG's is 113 genes).\n"
        "Recommend real carrier screening through a clinician or genetic counselor — for both "
        "partners — rather than treating this as a substitute."
    )


@mcp.prompt(title="Explain a variant")
def explain_variant(rsid: str = "") -> str:
    """Interpret one variant with the evidence weighed correctly."""
    r = rsid or "the rsID I give you"
    return (
        f"Explain what {r} means for me. Call `variant_dossier` first — it returns the ClinVar "
        f"call, the AlphaMissense prediction, and the gnomAD frequency together, which is the "
        f"only way to read them. Weigh them in that order: ClinVar (check its review status) "
        f"outranks AlphaMissense, which is a computational prediction that is frequently wrong "
        f"and never overrides a benign clinical call; a high population frequency argues against "
        f"a severe effect whatever the prediction says. If they conflict, tell me they conflict. "
        f"If it isn't found, that means homozygous-reference, not 'ruled out' — confirm with "
        f"`ask_about`. Then use `literature_for` if recent research would add anything."
    )


@mcp.tool()
def run_sql(query: str) -> dict:
    """Run a read-only SELECT against the genome database for power queries. Tables: variants
    (chrom,pos,ref,alt,rsid,gt,filter,gene,consequence,clnsig,clndn,clnrevstat,gnomad_af,gnomad_af_grpmax,
    am_pathogenicity,am_class), cnv, sv, pgx_genes, pgx_drugs, meta, traits, associations (carried GWAS
    hits), pgs_scores, ancestry_global, ancestry_pca, watch_findings (the refresh changelog),
    watch_seen_ids, sources. Mutating statements are rejected; results capped at 200 rows."""
    err = _require_db()
    if err:
        return {"error": err}
    try:
        return queries.run_sql(query)
    except ValueError as e:
        return {"error": str(e)}


def main() -> None:
    mcp.run()  # stdio transport (default)


if __name__ == "__main__":
    main()
