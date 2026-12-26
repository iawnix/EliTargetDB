"""Security, anti-abuse, read-only container compatibility & reliability tests for EliTargetDB v2.0.1."""

from __future__ import annotations

import os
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
    from elitargetdb.api import deps as api_deps
    from elitargetdb.api import main as api_main

    HAS_FASTAPI = True
except Exception:
    HAS_FASTAPI = False


@unittest.skipUnless(HAS_FASTAPI and DB_PATH.exists(), "FastAPI or SQLite DB not available")
class TestWebSecurityAndEngineering(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.client = TestClient(api_main.app)

    def tearDown(self) -> None:
        api_main.search_rate_limiter.reset()
        api_main.submission_rate_limiter.reset()

    def test_sqlite_delete_journal_and_immutable_readonly_mode(self) -> None:
        conn = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
        mode = conn.execute("PRAGMA journal_mode").fetchone()[0].lower()
        conn.close()
        self.assertEqual(mode, "delete", "Main SQLite DB must use DELETE journal mode for :ro container mounts")

        with mock.patch.dict(os.environ, {"ELITARGETDB_IMMUTABLE": "1"}):
            uri = api_deps.get_ro_sqlite_uri(DB_PATH)
            self.assertIn("immutable=1", uri)
            c2 = sqlite3.connect(uri, uri=True)
            self.assertEqual(c2.execute("SELECT COUNT(*) FROM targets").fetchone()[0], 112)
            c2.close()

    def test_http_security_headers_and_self_hosted_3dmol(self) -> None:
        r = self.client.get("/web/")
        self.assertEqual(r.status_code, 200)
        self.assertEqual(r.headers.get("x-content-type-options"), "nosniff")
        self.assertEqual(r.headers.get("x-frame-options"), "DENY")
        self.assertIn("strict-origin", r.headers.get("referrer-policy", ""))
        self.assertIn("default-src 'self'", r.headers.get("content-security-policy", ""))
        # Ensure zero third-party script tags in index.html
        self.assertNotIn("https://3Dmol.org", r.text)
        self.assertIn("assets/vendor/3Dmol-min.js", r.text)

        # Self-hosted 3Dmol-min.js is served cleanly
        r_vendor = self.client.get("/web/assets/vendor/3Dmol-min.js")
        self.assertEqual(r_vendor.status_code, 200)
        self.assertGreater(len(r_vendor.content), 400_000)

    def test_fts5_hyphen_and_injection_safety(self) -> None:
        for q in ("WRKY-1", "69-72-7", "OR", "NOT", 'a"b', "NPR1 OR 1=1", "((()))"):
            r = self.client.get("/api/v1/targetome", params={"q": q, "page_size": 5})
            self.assertEqual(r.status_code, 200, f"FTS5 query failed for {q!r}")

        # Hyphenated CAS lookup works cleanly via FTS5
        r_cas = self.client.get("/api/v1/elicitors", params={"q": "69-72-7"})
        self.assertEqual(r_cas.status_code, 200)
        self.assertGreaterEqual(r_cas.json()["total"], 1)

    def test_pdb_path_traversal_rejected(self) -> None:
        for bad in ("..%2F..%2Fetc", "abc", "12345", "12-4"):
            r = self.client.get(f"/api/v1/structures/pdb/{bad}")
            self.assertIn(r.status_code, (400, 404))

    def test_sequence_dos_length_limit_and_rate_limiting(self) -> None:
        # Over-long sequence rejected at schema validation layer
        r_big = self.client.post("/api/v1/search/sequence", json={"sequence": "A" * 4000, "scope": "layer1"})
        self.assertEqual(r_big.status_code, 422)

        # Sliding-window rate limiter enforces 429 + Retry-After
        with mock.patch.object(api_main.search_rate_limiter, "max_requests", 2):
            api_main.search_rate_limiter.reset()
            payload = {"smiles": "O=C(O)c1ccccc1O"}
            self.assertEqual(self.client.post("/api/v1/search/smiles", json=payload).status_code, 200)
            self.assertEqual(self.client.post("/api/v1/search/smiles", json=payload).status_code, 200)
            r3 = self.client.post("/api/v1/search/smiles", json=payload)
            self.assertEqual(r3.status_code, 429)
            self.assertIn("retry-after", r3.headers)

    def test_submission_email_honeypot_and_rate_limit(self) -> None:
        base_payload = {
            "submitter_name": "Researcher",
            "submitter_email": "valid@lab.edu",
            "target_gene": "AtNPR1",
            "target_species": "Arabidopsis thaliana",
            "elicitor_name": "Compound Z",
            "assay_type": "ITC",
            "pmid_or_doi": "10.1038/example",
            "evidence_quote": "ITC assays confirmed direct binding of Compound Z to purified AtNPR1.",
        }

        # Invalid email rejected
        bad_email = {**base_payload, "submitter_email": "not-an-email"}
        self.assertEqual(self.client.post("/api/v1/submissions", json=bad_email).status_code, 422)

        # Honeypot filled -> rejected
        bot_payload = {**base_payload, "website": "https://spam.example.com"}
        self.assertEqual(self.client.post("/api/v1/submissions", json=bot_payload).status_code, 422)

        # Rate limit on valid submissions
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_sub = Path(tmpdir) / "sub.sqlite"
            with mock.patch.object(api_main, "SUBMISSIONS_DB_PATH", tmp_sub), mock.patch.object(
                api_main.submission_rate_limiter, "max_requests", 1
            ):
                api_main.submission_rate_limiter.reset()
                self.assertEqual(self.client.post("/api/v1/submissions", json=base_payload).status_code, 200)
                self.assertEqual(self.client.post("/api/v1/submissions", json=base_payload).status_code, 429)

    def test_dockerfile_uses_non_root_user(self) -> None:
        df = (ROOT / "Dockerfile").read_text(encoding="utf-8")
        self.assertIn("USER appuser", df)
        self.assertIn("ELITARGETDB_IMMUTABLE=1", df)


if __name__ == "__main__":
    unittest.main()
