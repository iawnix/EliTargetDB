#!/usr/bin/env python3
"""Pipeline 12: Build SQLite FTS5 full-text search indexes & community submissions DB.

Creates/rebuilds:
  - `fts_candidate_targets` (FTS5 index over all 51,593 Layer 0 proteins)
  - `fts_targets` (FTS5 index over Layer 1 validated targets)
  - `fts_elicitors` (FTS5 index over Layer 1 small-molecule elicitors)
  - Additional B-tree indexes for fast API filtering
  - Separate `data/processed/submissions.sqlite` database for community literature submissions
    (keeps the primary `elitargetdb.sqlite` safely read-only in production).
"""

from __future__ import annotations

import sqlite3
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "processed" / "elitargetdb.sqlite"
SUBMISSIONS_DB_PATH = ROOT / "data" / "processed" / "submissions.sqlite"


def build_fts_indexes(db_path: Path = DB_PATH) -> dict[str, int]:
    t0 = time.perf_counter()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode = WAL;")

    # Useful B-tree indexes for API faceted filters
    conn.execute("CREATE INDEX IF NOT EXISTS idx_targets_pathway ON targets(immune_pathway);")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_targets_class ON targets(target_class);")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_interactions_scope ON interactions(elicitor_scope);")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_interactions_source ON interactions(data_source);")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_elicitors_cas ON elicitors(cas_number);")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_cand_species ON candidate_targets(species_name);")

    # 1. FTS5 over Layer 0 candidate_targets (all 51,593 proteins)
    conn.execute("DROP TABLE IF EXISTS fts_candidate_targets;")
    conn.execute(
        """
        CREATE VIRTUAL TABLE fts_candidate_targets USING fts5(
            uniprot_id UNINDEXED,
            gene_symbol,
            protein_name,
            species_name,
            druggable_family,
            pfam_domains,
            go_biological_process,
            keywords,
            tokenize = 'unicode61 remove_diacritics 2'
        );
        """
    )
    conn.execute(
        """
        INSERT INTO fts_candidate_targets (
            uniprot_id, gene_symbol, protein_name, species_name,
            druggable_family, pfam_domains, go_biological_process, keywords
        )
        SELECT
            uniprot_id,
            COALESCE(gene_symbol, ''),
            COALESCE(protein_name, ''),
            COALESCE(species_name, ''),
            COALESCE(druggable_family, ''),
            COALESCE(pfam_domains, ''),
            COALESCE(go_biological_process, ''),
            COALESCE(keywords, '')
        FROM candidate_targets;
        """
    )

    # 2. FTS5 over Layer 1 targets
    conn.execute("DROP TABLE IF EXISTS fts_targets;")
    conn.execute(
        """
        CREATE VIRTUAL TABLE fts_targets USING fts5(
            target_id UNINDEXED,
            gene_symbol,
            gene_aliases,
            protein_name,
            species_name,
            uniprot_id,
            immune_pathway,
            sub_pathway,
            pfam_domains,
            notes,
            tokenize = 'unicode61 remove_diacritics 2'
        );
        """
    )
    conn.execute(
        """
        INSERT INTO fts_targets (
            target_id, gene_symbol, gene_aliases, protein_name, species_name,
            uniprot_id, immune_pathway, sub_pathway, pfam_domains, notes
        )
        SELECT
            target_id,
            COALESCE(gene_symbol, ''),
            COALESCE(gene_aliases, ''),
            COALESCE(protein_name, ''),
            COALESCE(species_name, ''),
            COALESCE(uniprot_id, ''),
            COALESCE(immune_pathway, ''),
            COALESCE(sub_pathway, ''),
            COALESCE(pfam_domains, ''),
            COALESCE(notes, '')
        FROM targets;
        """
    )

    # 3. FTS5 over Layer 1 elicitors
    conn.execute("DROP TABLE IF EXISTS fts_elicitors;")
    conn.execute(
        """
        CREATE VIRTUAL TABLE fts_elicitors USING fts5(
            elicitor_id UNINDEXED,
            name,
            synonyms,
            chemical_class,
            frac_group,
            cas_number,
            inchikey,
            chembl_id,
            notes,
            tokenize = 'unicode61 remove_diacritics 2'
        );
        """
    )
    conn.execute(
        """
        INSERT INTO fts_elicitors (
            elicitor_id, name, synonyms, chemical_class, frac_group,
            cas_number, inchikey, chembl_id, notes
        )
        SELECT
            elicitor_id,
            COALESCE(name, ''),
            COALESCE(synonyms, ''),
            COALESCE(chemical_class, ''),
            COALESCE(frac_group, ''),
            COALESCE(cas_number, ''),
            COALESCE(inchikey, ''),
            COALESCE(chembl_id, ''),
            COALESCE(notes, '')
        FROM elicitors;
        """
    )

    conn.execute("ANALYZE;")
    conn.commit()
    # Checkpoint and switch back to DELETE journal mode so the DB can be safely
    # mounted read-only (:ro) inside Docker/Podman containers without -wal/-shm files.
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE);")
    conn.execute("PRAGMA journal_mode = DELETE;")

    counts = {
        "fts_candidate_targets": conn.execute("SELECT COUNT(*) FROM fts_candidate_targets").fetchone()[0],
        "fts_targets": conn.execute("SELECT COUNT(*) FROM fts_targets").fetchone()[0],
        "fts_elicitors": conn.execute("SELECT COUNT(*) FROM fts_elicitors").fetchone()[0],
        "journal_mode": conn.execute("PRAGMA journal_mode").fetchone()[0],
        "elapsed_ms": int((time.perf_counter() - t0) * 1000),
    }
    conn.close()
    return counts


def init_submissions_db(path: Path = SUBMISSIONS_DB_PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(path), timeout=10.0)
    conn.execute("PRAGMA journal_mode = WAL;")
    conn.execute("PRAGMA busy_timeout = 5000;")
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


def main() -> int:
    counts = build_fts_indexes()
    init_submissions_db()
    print(f"[OK] Built SQLite FTS5 indexes in {counts['elapsed_ms']} ms: {counts}")
    print(f"[OK] Initialized submissions DB -> {SUBMISSIONS_DB_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
