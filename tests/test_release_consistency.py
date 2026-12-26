"""Automated data integrity, split-leakage, release_v1, and web-portal consistency tests."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sqlite3
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "processed" / "elitargetdb.sqlite"
REL_DIR = ROOT / "data" / "release_v1"
WEB_DIR = ROOT / "web"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 256), b""):
            h.update(chunk)
    return h.hexdigest()


@unittest.skipUnless(DB_PATH.exists(), "Built SQLite database not present")
class TestReleaseConsistency(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.conn = sqlite3.connect(str(DB_PATH))
        cls.conn.row_factory = sqlite3.Row

    @classmethod
    def tearDownClass(cls) -> None:
        cls.conn.close()

    def test_sqlite_foreign_keys_and_uniqueness(self) -> None:
        cur = self.conn.cursor()
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM interactions i LEFT JOIN targets t ON i.target_id=t.target_id WHERE t.target_id IS NULL"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM interactions i LEFT JOIN elicitors e ON i.elicitor_id=e.elicitor_id WHERE e.elicitor_id IS NULL"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM benchmark_splits b LEFT JOIN interactions i ON b.interaction_id=i.interaction_id WHERE i.interaction_id IS NULL"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM orthologs o LEFT JOIN targets t ON o.source_target_id=t.target_id WHERE t.target_id IS NULL"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM ortholog_interactions oi LEFT JOIN orthologs o ON oi.ortholog_id=o.ortholog_id WHERE o.ortholog_id IS NULL"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM (SELECT uniprot_id FROM targets WHERE uniprot_id IS NOT NULL GROUP BY uniprot_id HAVING COUNT(*) > 1)"
            ).fetchone()[0],
            0,
        )
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM (SELECT inchikey FROM elicitors WHERE inchikey IS NOT NULL GROUP BY inchikey HAVING COUNT(*) > 1)"
            ).fetchone()[0],
            0,
        )

    def test_v1_1_purification_invariants(self) -> None:
        cur = self.conn.cursor()
        # Layer 1 completeness
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM targets WHERE sequence IS NULL OR sequence=''").fetchone()[0], 0)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM targets WHERE pfam_domains IS NULL").fetchone()[0], 0)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM elicitors WHERE canonical_smiles IS NULL OR canonical_smiles=''").fetchone()[0], 0)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM elicitors WHERE inchikey IS NULL OR inchikey=''").fetchone()[0], 0)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM elicitors WHERE molecular_weight IS NULL").fetchone()[0], 0)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM interactions WHERE evidence_quote IS NULL OR evidence_quote=''").fetchone()[0], 0)

        # Layer 0 purification: no tiny (<50 aa) fragments or ambiguous residues
        self.assertEqual(
            cur.execute("SELECT COUNT(*) FROM candidate_targets WHERE seq_length < 50 OR sequence GLOB '*[XBZU*]*'").fetchone()[0],
            0,
        )

        # Prodrugs linked to valid active metabolites
        prodrugs = cur.execute("SELECT elicitor_id, active_metabolite_id, inchikey FROM elicitors WHERE is_prodrug=1").fetchall()
        self.assertEqual(len(prodrugs), 6)
        for p in prodrugs:
            self.assertIsNotNone(p["active_metabolite_id"])
            self.assertIsNotNone(p["inchikey"])

    def test_v1_2_curation_and_ontology_invariants(self) -> None:
        cur = self.conn.cursor()
        # 0 unclassified 'Other' targets
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM targets WHERE target_class='Other'").fetchone()[0], 0)
        # Controlled 10-class immune_pathway vocabulary
        allowed_pathways = {
            "SA_SAR", "JA_ISR", "PTI_DAMP", "ETI_SecondMessenger", "Defense_Priming",
            "ABA_Stomatal_Immunity", "ET_Defense", "Hormone_Crosstalk", "Redox_ROS_Defense",
            "Secondary_Metabolism_Defense",
        }
        actual_pathways = {r[0] for r in cur.execute("SELECT DISTINCT immune_pathway FROM targets")}
        self.assertTrue(actual_pathways.issubset(allowed_pathways), f"Unexpected pathways: {actual_pathways - allowed_pathways}")
        # Every interaction has a valid elicitor_scope
        self.assertEqual(
            cur.execute(
                "SELECT COUNT(*) FROM interactions WHERE elicitor_scope NOT IN ('Core_Immune_Elicitor','Defense_Phytohormone_Modulator','Structural_Pocket_Analog') OR elicitor_scope IS NULL"
            ).fetchone()[0],
            0,
        )
        # No residual PDB crystallization solvents/buffers
        for banned in ("1,3-BUTANEDIOL", "1,4-BUTANEDIOL", "1,4-DIETHYLENE DIOXIDE", "N-OCTANE", "CITRATE ANION"):
            self.assertEqual(
                cur.execute("SELECT COUNT(*) FROM elicitors WHERE UPPER(name)=?", (banned,)).fetchone()[0],
                0,
                f"Banned crystallization artifact still present: {banned}",
            )
        # CAS numbers backfilled and LLM records expert-verified
        self.assertGreaterEqual(cur.execute("SELECT COUNT(*) FROM elicitors WHERE cas_number IS NOT NULL AND cas_number!=''").fetchone()[0], 110)
        self.assertEqual(cur.execute("SELECT COUNT(*) FROM interactions WHERE curation_status='auto_mined_unverified'").fetchone()[0], 0)

    def test_benchmark_splits_have_zero_leakage(self) -> None:
        cur = self.conn.cursor()
        n_inter = cur.execute("SELECT COUNT(*) FROM interactions").fetchone()[0]
        for scheme in ("cold_target", "cold_scaffold"):
            n_assigned = cur.execute(
                "SELECT COUNT(DISTINCT interaction_id) FROM benchmark_splits WHERE split_scheme=?", (scheme,)
            ).fetchone()[0]
            self.assertEqual(n_assigned, n_inter, f"Missing split assignments for {scheme}")

        self.assertEqual(
            cur.execute(
                """
                SELECT COUNT(*) FROM (
                    SELECT protein_cluster_id FROM benchmark_splits
                    WHERE split_scheme='cold_target'
                    GROUP BY protein_cluster_id HAVING COUNT(DISTINCT fold_name) > 1
                )
                """
            ).fetchone()[0],
            0,
            "cold_target cluster leakage detected",
        )
        self.assertEqual(
            cur.execute(
                """
                SELECT COUNT(*) FROM (
                    SELECT scaffold_smiles FROM benchmark_splits
                    WHERE split_scheme='cold_scaffold' AND scaffold_smiles IS NOT NULL AND scaffold_smiles != ''
                    GROUP BY scaffold_smiles HAVING COUNT(DISTINCT fold_name) > 1
                )
                """
            ).fetchone()[0],
            0,
            "cold_scaffold leakage detected",
        )

    def test_release_v1_manifest_hashes_and_counts(self) -> None:
        manifest_path = REL_DIR / "release_manifest.json"
        self.assertTrue(manifest_path.exists())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["release"], "EliTargetDB_v1.2")
        self.assertEqual(len(manifest["files"]), 14)

        cur = self.conn.cursor()
        expected_counts = {
            "01_proteins_layer1_validated.tsv": cur.execute("SELECT COUNT(*) FROM targets").fetchone()[0],
            "02_elicitors_small_molecules.tsv": cur.execute("SELECT COUNT(*) FROM elicitors").fetchone()[0],
            "03_interactions_layer1_core.tsv": cur.execute("SELECT COUNT(*) FROM interactions").fetchone()[0],
            "04_interactions_dta_quantitative.tsv": cur.execute("SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL").fetchone()[0],
            "05_proteins_layer2_crop_orthologs.tsv": cur.execute("SELECT COUNT(*) FROM orthologs WHERE transfer_confidence IN ('High','Medium')").fetchone()[0],
            "06_interactions_layer2_crop_expanded.tsv": cur.execute("SELECT COUNT(*) FROM ortholog_interactions").fetchone()[0],
            "07_targetome_priority_candidates.tsv": cur.execute("SELECT COUNT(*) FROM candidate_targets WHERE elicitor_target_priority IN ('Priority_1_HighPotential','Priority_2_Druggable_Immune')").fetchone()[0],
            "08_targetome_full_viridiplantae.tsv.gz": cur.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0],
            "09_benchmark_splits_layer1.tsv": cur.execute("SELECT COUNT(*) FROM benchmark_splits").fetchone()[0],
        }

        for entry in manifest["files"]:
            fpath = REL_DIR / entry["file"]
            self.assertTrue(fpath.exists(), f"Missing release file: {fpath}")
            self.assertEqual(fpath.stat().st_size, entry["size_bytes"], f"Size mismatch: {entry['file']}")
            self.assertEqual(_sha256(fpath), entry["sha256"], f"SHA-256 mismatch: {entry['file']}")
            if entry["file"] in expected_counts:
                self.assertEqual(entry["rows_or_records"], expected_counts[entry["file"]], f"Count mismatch: {entry['file']}")

    def test_processed_snapshots_synced_with_sqlite(self) -> None:
        cur = self.conn.cursor()
        pdir = ROOT / "data" / "processed"
        summary = json.loads((pdir / "final_database_summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["version"], "EliTargetDB v1.2")
        self.assertEqual(summary["targets_count"], cur.execute("SELECT COUNT(*) FROM targets").fetchone()[0])
        self.assertEqual(summary["elicitors_count"], cur.execute("SELECT COUNT(*) FROM elicitors").fetchone()[0])
        self.assertEqual(summary["interactions_count"], cur.execute("SELECT COUNT(*) FROM interactions").fetchone()[0])
        self.assertEqual(summary["candidate_targets_total"], cur.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0])

        with (pdir / "candidate_targets_priority.tsv").open(encoding="utf-8", newline="") as fh:
            prio_rows = sum(1 for _ in csv.reader(fh, delimiter="\t")) - 1
        self.assertEqual(prio_rows, summary["candidate_targets_priority12"])

        with gzip.open(pdir / "candidate_targets_full.tsv.gz", "rt", encoding="utf-8", newline="") as fh:
            full_rows = sum(1 for _ in csv.reader(fh, delimiter="\t")) - 1
        self.assertEqual(full_rows, summary["candidate_targets_total"])

    def test_web_portal_json_and_html_consistency(self) -> None:
        cur = self.conn.cursor()
        summary = json.loads((WEB_DIR / "data" / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["version"], "EliTargetDB v1.2")
        kpis = summary["kpis"]
        self.assertEqual(kpis["layer1_targets"], cur.execute("SELECT COUNT(*) FROM targets").fetchone()[0])
        self.assertEqual(kpis["layer1_elicitors"], cur.execute("SELECT COUNT(*) FROM elicitors").fetchone()[0])
        self.assertEqual(kpis["layer1_interactions"], cur.execute("SELECT COUNT(*) FROM interactions").fetchone()[0])
        self.assertEqual(kpis["targetome_total"], cur.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0])
        self.assertEqual(kpis["layer2_pairs"], cur.execute("SELECT COUNT(*) FROM ortholog_interactions").fetchone()[0])

        html = (WEB_DIR / "index.html").read_text(encoding="utf-8")
        self.assertIn("EliTargetDB v2.0", html)
        for required_el in ("3Dmol-min.js", "tab-entities", "tab-tools", "tab-about", "submission-form", "btn-run-seq-search", "btn-run-smi-search"):
            self.assertIn(required_el, html, f"Missing v2.0 web portal element: {required_el}")
        for stale in ("54,995", "42,110", "14,374", "1,120", "628", "4,859", "1,437", "2,122", "16,742", "EliTargetDB v1.0", "EliTargetDB v1.1"):
            self.assertNotIn(stale, html, f"Stale pre-v2.0 string found in web/index.html: {stale}")


if __name__ == "__main__":
    unittest.main()
