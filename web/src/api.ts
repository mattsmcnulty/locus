// Typed client for the Locus FastAPI backend.

export interface Variant {
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  rsid: string | null;
  gt: string | null;
  filter: string | null;
  gene: string | null;
  consequence: string | null;
  clnsig: string | null;
  clndn: string | null;
  clnrevstat: string | null;
  gnomad_af: number | null;
  gnomad_af_grpmax: number | null;
  am_pathogenicity: number | null;
  am_class: string | null;
}

export interface VariantPage {
  total: number;
  limit: number;
  offset: number;
  hits: Variant[];
}

export interface PgxGene {
  gene: string;
  diplotype: string | null;
  phenotype: string | null;
  activity_score: string | null;
}
export interface PgxDrug {
  drug: string;
  gene: string | null;
  source: string | null;
  recommendation: string | null;
}
export interface PgxResult {
  genes: PgxGene[];
  drugs: PgxDrug[];
}

export interface Overview {
  meta: Record<string, string>;
  variants: number;
  clinvar_annotated: number;
  gnomad_annotated: number;
  pgx_genes: number;
  cnv: number;
  sv: number;
}

export interface SqlResult {
  columns: string[];
  rows: unknown[][];
  truncated_to: number;
}

export interface AncestryComponent {
  code: string;
  name: string;
  proportion: number;
}
export interface PcaPoint {
  label: string;
  pc1: number;
  pc2: number;
  is_sample: boolean;
  group: string | null;
}
export interface AncestrySummary {
  components: AncestryComponent[];
  populations: AncestryComponent[];
  pca: PcaPoint[];
  note: string;
}
export interface PgsResult {
  pgs_id: string;
  trait: string;
  raw: number;
  percentile: number | null;
  ancestry: string | null;
  n_used: number;
  coverage: number;
}

export interface WatchFinding {
  ts: string;
  source: string;
  kind: string;
  tier: string;
  title: string;
  detail: string | null;
  chrom: string | null;
  pos: number | null;
  gene: string | null;
  rsid: string | null;
  old_value: string | null;
  new_value: string | null;
  release: string | null;
  url: string | null;
  n: number;
}
export interface ChangelogRun {
  ts: string;
  lines: number;
  items: number;
  strong: number;
  moderate: number;
  weak: number;
  info: number;
}
export interface ChangelogGroup {
  source: string;
  kind: string;
  tier: string;
  lines: number;
  items: number;
}
export interface WhatsNew {
  total: number;
  items: number;
  scope: string;
  since: string | null;
  run: string | null;
  counts_by_tier: Record<string, number>;
  groups: ChangelogGroup[];
  runs: ChangelogRun[];
  limit: number;
  offset: number;
  returned: number;
  truncated: boolean;
  next_offset: number | null;
  showing: string;
  findings: WatchFinding[];
  note: string;
}
export interface WhatsNewQuery {
  run?: string;
  tier?: string;
  limit?: number;
  offset?: number;
}

export interface TraitResult {
  rsid: string;
  category: string;
  trait: string;
  genotype: string;
  dosage: number | null;
  effect_allele: string;
  interpretation: string;
  note: string | null;
}
export interface TraitsReport {
  total: number;
  traits: TraitResult[];
  note: string;
}

export interface Association {
  rsid: string;
  chrom: string;
  pos: number;
  risk_allele: string;
  dosage: number;
  zygosity: string;
  trait: string;
  mapped_trait: string;
  pval: number;
  or_beta: string | null;
  pmid: string | null;
  risk_af: number | null;
  carrier_freq: number | null;
  af_source: string | null;
}
export interface AssociationPage {
  total: number;
  limit: number;
  offset: number;
  trait: string | null;
  hits: Association[];
  note: string;
}

async function get<T>(path: string): Promise<T> {
  const r = await fetch(path);
  if (!r.ok) throw new Error((await r.json().catch(() => ({ detail: r.statusText }))).detail ?? r.statusText);
  return r.json();
}

export const api = {
  overview: () => get<Overview>("/api/overview"),
  byRsid: (rsid: string) => get<VariantPage>(`/api/variant/rsid/${encodeURIComponent(rsid)}`),
  byGene: (gene: string) => get<VariantPage>(`/api/gene/${encodeURIComponent(gene)}`),
  byRegion: (region: string) => get<VariantPage>(`/api/region?region=${encodeURIComponent(region)}`),
  clinical: (gene = "", significance = "") =>
    get<VariantPage>(`/api/clinical?gene=${encodeURIComponent(gene)}&significance=${encodeURIComponent(significance)}`),
  pgx: (gene = "", drug = "") =>
    get<PgxResult>(`/api/pgx?gene=${encodeURIComponent(gene)}&drug=${encodeURIComponent(drug)}`),
  ancestry: () => get<AncestrySummary>("/api/ancestry"),
  pgs: () => get<PgsResult[]>("/api/pgs"),
  whatsNew: (q: WhatsNewQuery = {}) => {
    const p = new URLSearchParams();
    if (q.run) p.set("run", q.run);
    if (q.tier) p.set("tier", q.tier);
    if (q.limit) p.set("limit", String(q.limit));
    if (q.offset) p.set("offset", String(q.offset));
    return get<WhatsNew>(`/api/whats_new?${p.toString()}`);
  },
  traits: () => get<TraitsReport>("/api/traits"),
  secondaryFindings: () => get<VariantPage>("/api/secondary_findings"),
  gwas: (trait: string, rareOnly = true) =>
    get<AssociationPage>(
      `/api/gwas?trait=${encodeURIComponent(trait)}&limit=100` +
        (rareOnly ? "" : "&sort=significance&max_carrier_freq=1"),
    ),
  sql: async (query: string): Promise<SqlResult> => {
    const r = await fetch("/api/sql", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ query }),
    });
    if (!r.ok) throw new Error((await r.json().catch(() => ({ detail: r.statusText }))).detail ?? r.statusText);
    return r.json();
  },
};

// Heuristic: decide which lookup to run from a free-text query.
export function classifyQuery(q: string): "rsid" | "region" | "gene" {
  const s = q.trim();
  if (/^rs\d+$/i.test(s)) return "rsid";
  if (/^(chr)?[\w]+:[\d,]+(-[\d,]+)?$/i.test(s)) return "region";
  return "gene";
}
