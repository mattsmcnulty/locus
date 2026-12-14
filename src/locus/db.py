"""DuckDB access for Locus.

A single ``locus.duckdb`` file is the source of truth. The pipeline writes it
(``load`` phase); the MCP server and the FastAPI app open it **read-only** so
multiple readers can share it safely while you query.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import duckdb

from .config import settings

# Schema is versioned so we can detect/upgrade an old store.
# v2: added sources + watch_seen_ids + watch_findings (the "living" refresh spine).
# v3: traits + associations tables; ancestry_pca gained a `group` (continent) column.
# v4: watch_findings gained a `url` column (clickable citations for PubMed/GWAS findings).
# v5: personality_pgi table (Big Five PGIs — its own spot, separate from pgs_scores).
# v6: associations gained risk_af / carrier_freq / af_source (rarity ranking of carried GWAS hits).
# v7: watch_findings gained `n` (items a rolled-up changelog line stands for); association_first_seen
#     (when each carried GWAS association first appeared); watch_findings_raw (pre-rollup archive).
SCHEMA_VERSION = 7


@contextmanager
def connect(read_only: bool = False, db_path: Path | None = None) -> Iterator[duckdb.DuckDBPyConnection]:
    """Yield a DuckDB connection to the Locus store.

    Use ``read_only=True`` from the MCP server and the API so several processes
    can query concurrently. The writer (load phase) opens with ``read_only=False``.
    """
    path = Path(db_path or settings.db_path)
    if read_only and not path.exists():
        raise FileNotFoundError(
            f"Locus DB not found at {path}. Run `locus pipeline` (or `locus load`) first."
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = duckdb.connect(str(path), read_only=read_only)
    try:
        if read_only:
            # Every reader (MCP, API/SPA, report, run_sql) sees held-back topics filtered out.
            # Writers (load/refresh) see everything, so removing a holdback brings it all back.
            from .holdback import install_views

            install_views(conn)
        yield conn
    finally:
        conn.close()


def db_exists(db_path: Path | None = None) -> bool:
    return Path(db_path or settings.db_path).exists()
