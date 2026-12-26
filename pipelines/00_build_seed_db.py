#!/usr/bin/env python3
"""Pipeline 00: Validate curated seed dataset, build SQLite DB, and export TSV slices."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.db import export_view_to_tsv, ingest_seed_bundle, init_db, summarize_db
from elitargetdb.validator import validate_seed_bundle


def main() -> int:
    seed_path = ROOT / "data" / "curated" / "seed_small_molecule_elicitors.json"
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    processed_dir = ROOT / "data" / "processed"

    print(f"[1/4] Loading seed bundle: {seed_path}")
    bundle = json.loads(seed_path.read_text(encoding="utf-8"))

    print("[2/4] Validating schema rules, FKs, prodrug links, and SMILES syntax...")
    errors = validate_seed_bundle(bundle)
    if errors:
        print("Validation FAILED:")
        for err in errors:
            print(f"  - {err}")
        return 1
    print("  Validation PASSED (0 errors).")

    print(f"[3/4] Initializing SQLite DB and ingesting records -> {db_path}")
    conn = init_db(db_path, overwrite=True)
    counts = ingest_seed_bundle(conn, bundle)
    print(f"  Ingested: {counts}")

    print("[4/4] Exporting standardized TSV views...")
    exports = {
        "targets": processed_dir / "targets.tsv",
        "elicitors": processed_dir / "elicitors.tsv",
        "v_ai_core_dataset": processed_dir / "ai_core_dataset.tsv",
        "v_docking_gold_candidates": processed_dir / "docking_gold_candidates.tsv",
    }
    for view_name, out_path in exports.items():
        n_rows = export_view_to_tsv(conn, view_name, out_path)
        print(f"  Exported {n_rows:3d} rows -> {out_path.relative_to(ROOT)}")

    summary = summarize_db(conn)
    summary_path = processed_dir / "seed_qc_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n=== EliTargetDB Seed QC Summary ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
