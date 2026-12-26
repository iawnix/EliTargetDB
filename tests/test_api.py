"""Automated FastAPI REST backend, FTS5 search, sequence/SMILES search, and submissions tests."""

from __future__ import annotations

import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

DB_PATH = ROOT / "data" / "processed" / "elitargetdb.sqlite"

try:
    from fastapi.testclient import TestClient
    from elitargetdb.api import main as api_main

    HAS_FASTAPI = True
except Exception:
    HAS_FASTAPI = False


@unittest.skipUnless(HAS_FASTAPI and DB_PATH.exists(), "FastAPI or SQLite DB not available")
class TestEliTargetDBAPI(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.client = TestClient(api_main.app)

    def test_health_stats_and_openapi(self) -> None:
        r = self.client.get("/api/v1/health")
        self.assertEqual(r.status_code, 200)
        body = r.json()
        self.assertEqual(body["status"], "ok")
        self.assertTrue(body["fts5_enabled"])
        self.assertEqual(body["layer0_targetome"], 51593)

        r2 = self.client.get("/api/v1/stats")
        self.assertEqual(r2.status_code, 200)
        stats = r2.json()
        self.assertEqual(stats["version"], "EliTargetDB v1.2")
        self.assertEqual(stats["kpis"]["layer1_targets"], 112)
        self.assertEqual(len(stats["release_files"]), 14)

        r3 = self.client.get("/openapi.json")
        self.assertEqual(r3.status_code, 200)
        self.assertIn("/api/v1/search/sequence", r3.json()["paths"])

    def test_web_portal_and_downloads_mounts(self) -> None:
        r_root = self.client.get("/", follow_redirects=False)
        self.assertIn(r_root.status_code, (302, 307))
        self.assertEqual(r_root.headers["location"], "/web/")

        r_web = self.client.get("/web/")
        self.assertEqual(r_web.status_code, 200)
        self.assertIn("EliTargetDB v2.0", r_web.text)

        r_js = self.client.get("/web/assets/portal_v2.js")
        self.assertEqual(r_js.status_code, 200)
        self.assertIn("createPortalV2", r_js.text)

        r_dl = self.client.get("/downloads/release_manifest.json")
        self.assertEqual(r_dl.status_code, 200)
        self.assertEqual(r_dl.json()["release"], "EliTargetDB_v1.2")

    def test_targets_list_and_entity_detail(self) -> None:
        r = self.client.get("/api/v1/targets", params={"q": "NPR1", "pathway": "SA_SAR"})
        self.assertEqual(r.status_code, 200)
        data = r.json()
        self.assertGreaterEqual(data["total"], 1)
        genes = [item["gene_symbol"] for item in data["items"]]
        self.assertIn("NPR1", genes)

        d = self.client.get("/api/v1/targets/ETDB_T0001")
        self.assertEqual(d.status_code, 200)
        detail = d.json()
        self.assertEqual(detail["target"]["gene_symbol"], "NPR1")
        self.assertGreaterEqual(len(detail["interactions"]), 4)

        # COI1 has rich conserved cross-crop orthologs
        d2 = self.client.get("/api/v1/targets/ETDB_T0006")
        self.assertEqual(d2.status_code, 200)
        self.assertGreaterEqual(len(d2.json()["orthologs"]), 20)

        missing = self.client.get("/api/v1/targets/ETDB_DOES_NOT_EXIST")
        self.assertEqual(missing.status_code, 404)

    def test_elicitors_cas_search_and_prodrug_card(self) -> None:
        r = self.client.get("/api/v1/elicitors", params={"q": "69-72-7"})
        self.assertEqual(r.status_code, 200)
        self.assertGreaterEqual(r.json()["total"], 1)
        self.assertEqual(r.json()["items"][0]["name"], "Salicylic acid")

        # BTH prodrug card should link to active metabolite Acibenzolar acid
        d = self.client.get("/api/v1/elicitors/ETDB_E0004")
        self.assertEqual(d.status_code, 200)
        detail = d.json()
        self.assertTrue(detail["elicitor"]["is_prodrug"])
        self.assertIsNotNone(detail["active_metabolite"])
        self.assertEqual(detail["active_metabolite"]["elicitor_id"], "ETDB_E0003")

    def test_interactions_filtering_and_tsv_export(self) -> None:
        r = self.client.get("/api/v1/interactions", params={"scope": "Core_Immune_Elicitor", "only_quant": True})
        self.assertEqual(r.status_code, 200)
        body = r.json()
        self.assertGreaterEqual(body["total"], 10)
        for it in body["items"]:
            self.assertEqual(it["elicitor_scope"], "Core_Immune_Elicitor")
            self.assertIsNotNone(it["p_activity"])

        tsv = self.client.get("/api/v1/interactions", params={"scope": "Core_Immune_Elicitor", "export_tsv": True})
        self.assertEqual(tsv.status_code, 200)
        self.assertIn("text/tab-separated-values", tsv.headers["content-type"])
        self.assertIn("interaction_id\ttarget_id", tsv.text)

    def test_targetome_full_51k_fts5_search(self) -> None:
        r_all = self.client.get("/api/v1/targetome", params={"page": 1, "page_size": 10})
        self.assertEqual(r_all.status_code, 200)
        self.assertEqual(r_all.json()["total"], 51593)

        r_q = self.client.get("/api/v1/targetome", params={"q": "WRKY", "only_brake": True})
        self.assertEqual(r_q.status_code, 200)
        self.assertGreaterEqual(r_q.json()["total"], 1)

        acc = r_q.json()["items"][0]["uniprot_id"]
        det = self.client.get(f"/api/v1/targetome/{acc}")
        self.assertEqual(det.status_code, 200)
        self.assertEqual(det.json()["uniprot_id"], acc)
        self.assertTrue(len(det.json()["sequence"]) >= 50)

    def test_structures_pdb_and_pocket(self) -> None:
        p = self.client.get("/api/v1/structures/pocket/ETDB_T0003")
        self.assertEqual(p.status_code, 200)
        pdata = p.json()
        self.assertEqual(pdata["pdb_id"], "6WPG")
        self.assertTrue(pdata["has_local_pdb"])

        pdb = self.client.get("/api/v1/structures/pdb/6WPG")
        self.assertEqual(pdb.status_code, 200)
        self.assertIn("ATOM", pdb.text)

    def test_sequence_similarity_search(self) -> None:
        conn = sqlite3.connect(str(DB_PATH))
        npr1_seq = conn.execute("SELECT sequence FROM targets WHERE target_id='ETDB_T0001'").fetchone()[0]
        conn.close()

        # Query with a 150-aa slice of NPR1 in FASTA format
        r = self.client.post(
            "/api/v1/search/sequence",
            json={"sequence": f">query_crop_npr1\n{npr1_seq[50:220]}", "scope": "layer1", "top_k": 5},
        )
        self.assertEqual(r.status_code, 200)
        body = r.json()
        self.assertGreaterEqual(len(body["hits"]), 1)
        top = body["hits"][0]
        self.assertEqual(top["gene_symbol"], "NPR1")
        self.assertGreaterEqual(top["identity"], 0.90)
        elic_names = [e["name"] for e in top["known_elicitors"]]
        self.assertIn("Salicylic acid", elic_names)

        # Also test Layer 2 crop ortholog search using COI1 (conserved across 16 crops)
        conn = sqlite3.connect(str(DB_PATH))
        coi1_seq = conn.execute("SELECT sequence FROM targets WHERE target_id='ETDB_T0006'").fetchone()[0]
        conn.close()
        r2 = self.client.post(
            "/api/v1/search/sequence",
            json={"sequence": coi1_seq[50:220], "scope": "layer2", "top_k": 5},
        )
        self.assertEqual(r2.status_code, 200)
        self.assertGreaterEqual(len(r2.json()["hits"]), 1)
        self.assertGreaterEqual(r2.json()["hits"][0]["identity"], 0.60)

    def test_smiles_similarity_search(self) -> None:
        r = self.client.post(
            "/api/v1/search/smiles",
            json={"smiles": "O=C(O)c1ccccc1O", "top_k": 10, "min_similarity": 0.2},
        )
        self.assertEqual(r.status_code, 200)
        body = r.json()
        self.assertGreaterEqual(len(body["hits"]), 1)
        self.assertEqual(body["hits"][0]["name"], "Salicylic acid")
        self.assertEqual(body["hits"][0]["tanimoto"], 1.0)
        self.assertEqual(body["hits"][0]["match_type"], "exact")
        self.assertGreaterEqual(len(body["hits"][0]["known_targets"]), 5)

    def test_community_submission_endpoint(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_sub = Path(tmpdir) / "test_submissions.sqlite"
            with mock.patch.object(api_main, "SUBMISSIONS_DB_PATH", tmp_sub):
                r = self.client.post(
                    "/api/v1/submissions",
                    json={
                        "submitter_name": "Dr. Plant Immunologist",
                        "submitter_email": "researcher@university.edu",
                        "institution": "Institute of Plant Science",
                        "target_gene": "AtWRKY70",
                        "target_species": "Arabidopsis thaliana",
                        "elicitor_name": "Test Elicitor X",
                        "elicitor_smiles": "O=C(O)c1ccccc1O",
                        "assay_type": "ITC",
                        "metric_summary": "Kd = 1.2 uM",
                        "pmid_or_doi": "10.1038/example",
                        "evidence_quote": "ITC assays confirmed direct binding of Test Elicitor X to purified AtWRKY70 with Kd = 1.2 uM.",
                    },
                )
                self.assertEqual(r.status_code, 200)
                self.assertEqual(r.json()["status"], "pending_review")
                self.assertEqual(r.json()["submission_id"], 1)

                cnt = self.client.get("/api/v1/submissions/count")
                self.assertEqual(cnt.status_code, 200)
                self.assertEqual(cnt.json()["total_submissions"], 1)


if __name__ == "__main__":
    unittest.main()
