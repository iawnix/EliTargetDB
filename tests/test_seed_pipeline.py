"""Unit tests for EliTargetDB schema, validator, and seed ingestion."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.db import ingest_seed_bundle, init_db, summarize_db
from elitargetdb.validator import check_smiles_syntax, compute_p_activity, validate_seed_bundle


class TestEliTargetDBSeed(unittest.TestCase):
    def setUp(self) -> None:
        self.seed_path = ROOT / "data" / "curated" / "seed_small_molecule_elicitors.json"
        self.bundle = json.loads(self.seed_path.read_text(encoding="utf-8"))

    def test_seed_bundle_passes_validation(self) -> None:
        errors = validate_seed_bundle(self.bundle)
        self.assertEqual(errors, [], f"Unexpected validation errors: {errors}")

    def test_compute_p_activity(self) -> None:
        # 45.7 nM -> -log10(45.7e-9) = 7.340
        self.assertAlmostEqual(compute_p_activity("Kd", 45.7, "nM") or 0.0, 7.340, places=3)
        self.assertAlmostEqual(compute_p_activity("IC50", 1.0, "uM") or 0.0, 6.0, places=3)
        self.assertIsNone(compute_p_activity("Binary", None, "None"))

    def test_smiles_syntax_checker(self) -> None:
        ok, _ = check_smiles_syntax("O=C(O)c1ccccc1O")
        self.assertTrue(ok)
        bad_ok, _ = check_smiles_syntax("O=C(O(c1ccccc1O")
        self.assertFalse(bad_ok)

    def test_sqlite_ingestion_and_views(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = Path(tmpdir) / "test.sqlite"
            conn = init_db(db_path, overwrite=True)
            counts = ingest_seed_bundle(conn, self.bundle)

            self.assertEqual(counts["targets"], len(self.bundle["targets"]))
            self.assertEqual(counts["elicitors"], len(self.bundle["elicitors"]))
            self.assertEqual(counts["interactions"], len(self.bundle["interactions"]))

            summary = summarize_db(conn)
            self.assertGreater(summary["by_activity_label"]["active"], 20)
            self.assertGreaterEqual(summary["by_activity_label"]["true_negative"], 4)
            self.assertGreaterEqual(summary["prodrug_elicitors"], 5)

            # Verify docking gold view excludes Tier 2
            gold_tiers = {
                row["confidence_tier"]
                for row in conn.execute("SELECT DISTINCT confidence_tier FROM v_docking_gold_candidates")
            }
            self.assertTrue(gold_tiers.issubset({"Tier1_Structural", "Tier1_Biophysical"}))

            # Verify stereochemical negative control (S)-BABA -> IBI1
            row = conn.execute(
                """
                SELECT activity_label, confidence_tier FROM v_ai_core_dataset
                WHERE gene_symbol = 'IBI1' AND elicitor_name = '(S)-beta-Aminobutyric acid'
                """
            ).fetchone()
            self.assertIsNotNone(row)
            self.assertEqual(row["activity_label"], 0)
            conn.close()


if __name__ == "__main__":
    unittest.main()
