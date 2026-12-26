"""Database connections, configuration paths, and lazy search singletons for FastAPI."""

from __future__ import annotations

import os
import re
import sqlite3
from functools import lru_cache
from pathlib import Path
from typing import Iterator

from elitargetdb.search import ChemicalSearchEngine, SequenceSearchEngine

ROOT = Path(__file__).resolve().parents[3]
DB_PATH = Path(os.environ.get("ELITARGETDB_SQLITE", str(ROOT / "data" / "processed" / "elitargetdb.sqlite")))
SUBMISSIONS_DB_PATH = Path(
    os.environ.get("ELITARGETDB_SUBMISSIONS_SQLITE", str(ROOT / "data" / "processed" / "submissions.sqlite"))
)
RELEASE_DIR = ROOT / "data" / "release_v1"
STRUCTURES_DIR = ROOT / "data" / "structures"
WEB_DIR = ROOT / "web"

FTS_TOKEN_RE = re.compile(r"[A-Za-z0-9_.\-]+")


def make_fts_query(raw: str) -> str:
    """Safely convert free-text user input into an FTS5 prefix MATCH expression."""
    tokens = [t for t in FTS_TOKEN_RE.findall((raw or "").strip()) if t]
    if not tokens:
        return ""
    return " AND ".join(f'"{t.replace(chr(34), "")}"*' for t in tokens[:10])


def get_ro_conn() -> Iterator[sqlite3.Connection]:
    """Yield a read-only SQLite connection to the main EliTargetDB database."""
    conn = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True, check_same_thread=False)
    conn.row_factory = sqlite3.Row
    try:
        yield conn
    finally:
        conn.close()


def ensure_submissions_table(path: Path = SUBMISSIONS_DB_PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(path))
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS submissions (
            submission_id   INTEGER PRIMARY KEY AUTOINCREMENT,
            submitter_name  TEXT NOT NULL,
            submitter_email TEXT NOT NULL,
            institution     TEXT,
            target_gene     TEXT NOT NULL,
            target_species  TEXT NOT NULL,
            target_uniprot  TEXT,
            elicitor_name   TEXT NOT NULL,
            elicitor_smiles TEXT,
            assay_type      TEXT NOT NULL,
            metric_summary  TEXT,
            pmid_or_doi     TEXT NOT NULL,
            evidence_quote  TEXT NOT NULL,
            notes           TEXT,
            status          TEXT NOT NULL DEFAULT 'pending_review',
            created_at      TEXT NOT NULL DEFAULT (datetime('now'))
        );
        """
    )
    conn.commit()
    conn.close()


@lru_cache(maxsize=1)
def get_sequence_engine() -> SequenceSearchEngine:
    return SequenceSearchEngine(str(DB_PATH))


@lru_cache(maxsize=1)
def get_chemical_engine() -> ChemicalSearchEngine:
    return ChemicalSearchEngine(str(DB_PATH))
