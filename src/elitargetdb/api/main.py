"""EliTargetDB REST API & Full-Stack Web Server (FastAPI + SQLite FTS5)."""

from __future__ import annotations

import csv
import io
import json
import math
import os
import re
import sqlite3
import threading
import time
from collections import deque
from pathlib import Path
from typing import Any

from fastapi import Depends, FastAPI, HTTPException, Query, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.responses import PlainTextResponse, RedirectResponse
from fastapi.staticfiles import StaticFiles
from starlette.middleware.base import BaseHTTPMiddleware

from elitargetdb.api.deps import (
    DB_PATH,
    RELEASE_DIR,
    STRUCTURES_DIR,
    SUBMISSIONS_DB_PATH,
    WEB_DIR,
    ensure_submissions_table,
    get_chemical_engine,
    get_ro_conn,
    get_sequence_engine,
    make_fts_query,
)
from elitargetdb.api.schemas import (
    PaginatedResponse,
    SequenceSearchRequest,
    SmilesSearchRequest,
    SubmissionCreate,
    SubmissionResponse,
)

APP_VERSION = "2.0.1"
MAX_STORED_SUBMISSIONS = int(os.environ.get("ELITARGETDB_MAX_SUBMISSIONS", "5000"))


class SlidingWindowRateLimiter:
    """Thread-safe in-memory per-IP sliding-window rate limiter."""

    def __init__(self, max_requests: int, window_seconds: int) -> None:
        self.max_requests = max_requests
        self.window_seconds = window_seconds
        self._hits: dict[str, deque[float]] = {}
        self._lock = threading.Lock()

    def check(self, key: str) -> None:
        now = time.monotonic()
        cutoff = now - self.window_seconds
        with self._lock:
            dq = self._hits.setdefault(key, deque())
            while dq and dq[0] < cutoff:
                dq.popleft()
            if len(dq) >= self.max_requests:
                retry_after = max(1, int(self.window_seconds - (now - dq[0])))
                raise HTTPException(
                    status_code=429,
                    detail=f"Rate limit exceeded ({self.max_requests} requests per {self.window_seconds}s). Retry after {retry_after}s.",
                    headers={"Retry-After": str(retry_after)},
                )
            dq.append(now)

    def reset(self) -> None:
        with self._lock:
            self._hits.clear()


search_rate_limiter = SlidingWindowRateLimiter(
    max_requests=int(os.environ.get("ELITARGETDB_SEARCH_RPM", "20")),
    window_seconds=60,
)
submission_rate_limiter = SlidingWindowRateLimiter(
    max_requests=int(os.environ.get("ELITARGETDB_SUBMISSION_RPH", "5")),
    window_seconds=3600,
)


def _client_ip(request: Request) -> str:
    fwd = request.headers.get("x-forwarded-for")
    if fwd:
        return fwd.split(",")[0].strip()
    return request.client.host if request.client else "unknown"


class SecurityHeadersMiddleware(BaseHTTPMiddleware):
    """Attach standard HTTP security headers across all responses."""

    async def dispatch(self, request: Request, call_next):  # type: ignore[override]
        response = await call_next(request)
        response.headers.setdefault("X-Content-Type-Options", "nosniff")
        response.headers.setdefault("X-Frame-Options", "DENY")
        response.headers.setdefault("Referrer-Policy", "strict-origin-when-cross-origin")
        response.headers.setdefault("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
        if request.url.path.startswith(("/docs", "/redoc")):
            # Swagger UI / ReDoc require inline scripts & CDN assets
            response.headers.setdefault(
                "Content-Security-Policy",
                "default-src 'self' https://cdn.jsdelivr.net; img-src 'self' data: https://fastapi.tiangolo.com; style-src 'self' 'unsafe-inline' https://cdn.jsdelivr.net; script-src 'self' 'unsafe-inline' https://cdn.jsdelivr.net;",
            )
        else:
            response.headers.setdefault(
                "Content-Security-Policy",
                "default-src 'self'; "
                "script-src 'self' 'unsafe-eval'; "
                "style-src 'self' 'unsafe-inline'; "
                "img-src 'self' data: https://pubchem.ncbi.nlm.nih.gov; "
                "connect-src 'self' https://files.rcsb.org https://alphafold.ebi.ac.uk; "
                "frame-ancestors 'none'; base-uri 'self';",
            )
        return response


app = FastAPI(
    title="EliTargetDB API",
    version=APP_VERSION,
    description=(
        "REST API for **EliTargetDB** — a curated multi-layer database of small-molecule plant immune "
        "elicitors, defense priming agents, experimental plant targets (Layer 1), pocket-conserved crop "
        "orthologs (Layer 2), leakage-free benchmark splits (Layer 3), and the 51,593-protein plant "
        "potential immune targetome (Layer 0)."
    ),
    docs_url="/docs",
    redoc_url="/redoc",
)

app.add_middleware(SecurityHeadersMiddleware)
app.add_middleware(GZipMiddleware, minimum_size=1024)
_cors_raw = os.environ.get("ELITARGETDB_CORS_ORIGINS", "*").strip()
_cors_origins = ["*"] if _cors_raw == "*" else [o.strip() for o in _cors_raw.split(",") if o.strip()]
app.add_middleware(
    CORSMiddleware,
    allow_origins=_cors_origins,
    allow_credentials=False,
    allow_methods=["GET", "POST", "OPTIONS"],
    allow_headers=["*"],
)


def _source_url(data_source: str | None, pmid: str | None, doi: str | None, citation_short: str | None) -> str:
    if pmid:
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    if doi:
        return f"https://doi.org/{doi}"
    cs = citation_short or ""
    if "AID:" in cs:
        m = re.search(r"AID:(\d+)", cs)
        if m:
            return f"https://pubchem.ncbi.nlm.nih.gov/bioassay/{m.group(1)}"
    if "PDB:" in cs:
        m = re.search(r"PDB:([A-Za-z0-9]{4})", cs)
        if m:
            return f"https://www.rcsb.org/structure/{m.group(1)}"
    if "CHEMBL" in cs:
        m = re.search(r"(CHEMBL\d+)", cs)
        if m:
            return f"https://www.ebi.ac.uk/chembl/assay_report_card/{m.group(1)}/"
    return ""


def _parse_json_list(val: str | None) -> list[str]:
    if not val:
        return []
    try:
        parsed = json.loads(val)
        return parsed if isinstance(parsed, list) else []
    except Exception:
        return [x.strip() for x in val.split(";") if x.strip()]


# ============================================================================
# Health & Stats
# ============================================================================
@app.get("/api/v1/health", tags=["System"])
def health(conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    n_targets = conn.execute("SELECT COUNT(*) FROM targets").fetchone()[0]
    n_cand = conn.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0]
    has_fts = (
        conn.execute("SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name='fts_candidate_targets'").fetchone()[0]
        == 1
    )
    return {
        "status": "ok",
        "version": f"EliTargetDB v{APP_VERSION}",
        "db_path": str(DB_PATH.name),
        "layer1_targets": n_targets,
        "layer0_targetome": n_cand,
        "fts5_enabled": has_fts,
    }


@app.get("/api/v1/stats", tags=["Overview"])
def get_stats(conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    kpis = {
        "targetome_total": conn.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0],
        "targetome_priority1": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE elicitor_target_priority='Priority_1_HighPotential'"
        ).fetchone()[0],
        "targetome_priority12": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE elicitor_target_priority IN ('Priority_1_HighPotential','Priority_2_Druggable_Immune')"
        ).fetchone()[0],
        "targetome_brakes": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE is_negative_regulator_brake=1"
        ).fetchone()[0],
        "targetome_alphafold": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE alphafold_id IS NOT NULL"
        ).fetchone()[0],
        "targetome_swissprot": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE targetome_source IN ('SwissProt_Viridiplantae','Both_SwissProt_And_Crop7Immune')"
        ).fetchone()[0],
        "targetome_crop7": conn.execute(
            "SELECT COUNT(*) FROM candidate_targets WHERE targetome_source IN ('Crop7_Immune_TrEMBL','Both_SwissProt_And_Crop7Immune')"
        ).fetchone()[0],
        "layer1_targets": conn.execute("SELECT COUNT(*) FROM targets").fetchone()[0],
        "layer1_species": conn.execute("SELECT COUNT(DISTINCT species_name) FROM targets").fetchone()[0],
        "layer1_pockets": conn.execute("SELECT COUNT(*) FROM targets WHERE pocket_center_x IS NOT NULL").fetchone()[0],
        "layer1_elicitors": conn.execute("SELECT COUNT(*) FROM elicitors").fetchone()[0],
        "layer1_prodrugs": conn.execute("SELECT COUNT(*) FROM elicitors WHERE is_prodrug=1").fetchone()[0],
        "layer1_cas_filled": conn.execute(
            "SELECT COUNT(*) FROM elicitors WHERE cas_number IS NOT NULL AND cas_number != ''"
        ).fetchone()[0],
        "layer1_interactions": conn.execute("SELECT COUNT(*) FROM interactions").fetchone()[0],
        "layer1_dta_quantitative": conn.execute(
            "SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL"
        ).fetchone()[0],
        "layer1_true_negatives": conn.execute(
            "SELECT COUNT(*) FROM interactions WHERE activity_label=0"
        ).fetchone()[0],
        "layer1_with_pmid": conn.execute(
            "SELECT COUNT(*) FROM interactions WHERE pmid IS NOT NULL"
        ).fetchone()[0],
        "layer1_expert_verified": conn.execute(
            "SELECT COUNT(*) FROM interactions WHERE curation_status='expert_verified'"
        ).fetchone()[0],
        "layer1_core_scope": conn.execute(
            "SELECT COUNT(*) FROM interactions WHERE elicitor_scope='Core_Immune_Elicitor'"
        ).fetchone()[0],
        "layer2_orthologs_conserved": conn.execute(
            "SELECT COUNT(*) FROM orthologs WHERE transfer_confidence IN ('High','Medium')"
        ).fetchone()[0],
        "layer2_pairs": conn.execute("SELECT COUNT(*) FROM ortholog_interactions").fetchone()[0],
        "layer2_crops": conn.execute(
            "SELECT COUNT(DISTINCT species_name) FROM orthologs WHERE transfer_confidence IN ('High','Medium')"
        ).fetchone()[0],
    }

    charts = {
        "druggable_families": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute(
                "SELECT druggable_family, COUNT(*) n FROM candidate_targets WHERE druggable_family!='Other_Plant_Protein' GROUP BY druggable_family ORDER BY n DESC"
            )
        ],
        "confidence_tiers": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute("SELECT confidence_tier, COUNT(*) n FROM interactions GROUP BY confidence_tier ORDER BY n DESC")
        ],
        "data_sources": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute("SELECT data_source, COUNT(*) n FROM interactions GROUP BY data_source ORDER BY n DESC")
        ],
        "elicitor_scopes": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute("SELECT elicitor_scope, COUNT(*) n FROM interactions GROUP BY elicitor_scope ORDER BY n DESC")
        ],
        "immune_pathways": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute(
                "SELECT t.immune_pathway, COUNT(*) n FROM interactions i JOIN targets t ON i.target_id=t.target_id GROUP BY t.immune_pathway ORDER BY n DESC"
            )
        ],
        "crop_orthologs": [
            {"species": r[0], "high": r[1], "medium": r[2], "total": r[3]}
            for r in conn.execute(
                """
                SELECT species_name,
                       SUM(CASE WHEN transfer_confidence='High' THEN 1 ELSE 0 END),
                       SUM(CASE WHEN transfer_confidence='Medium' THEN 1 ELSE 0 END),
                       COUNT(*)
                FROM orthologs WHERE transfer_confidence IN ('High','Medium')
                GROUP BY species_name ORDER BY COUNT(*) DESC
                """
            )
        ],
        "targetome_priorities": [
            {"name": r[0], "count": r[1]}
            for r in conn.execute(
                "SELECT elicitor_target_priority, COUNT(*) n FROM candidate_targets GROUP BY elicitor_target_priority ORDER BY n DESC"
            )
        ],
    }

    pacts = [float(r[0]) for r in conn.execute("SELECT p_activity FROM interactions WHERE p_activity IS NOT NULL")]
    pact_hist = []
    for i in range(13):
        lo, hi = 3.0 + 0.5 * i, 3.5 + 0.5 * i
        cnt = sum(1 for v in pacts if (lo <= v < hi) or (hi == 9.5 and v >= hi))
        pact_hist.append({"label": f"{lo:.1f}-{hi:.1f}", "lo": lo, "hi": hi, "count": cnt})
    charts["p_activity_histogram"] = pact_hist

    splits: dict[str, dict[str, int]] = {}
    for scheme, fold, cnt in conn.execute(
        "SELECT split_scheme, fold_name, COUNT(*) FROM benchmark_splits GROUP BY split_scheme, fold_name"
    ):
        splits.setdefault(scheme, {})[fold] = cnt
    charts["benchmark_splits"] = splits

    manifest_path = RELEASE_DIR / "release_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {"files": []}

    return {
        "version": "EliTargetDB v1.2",
        "kpis": kpis,
        "charts": charts,
        "release_files": manifest.get("files", []),
    }


# ============================================================================
# Targets (Entity-Centric Layer 1)
# ============================================================================
@app.get("/api/v1/targets", response_model=PaginatedResponse, tags=["Layer 1: Targets"])
def list_targets(
    q: str | None = Query(default=None, description="Full-text search across gene, protein name, UniProt, species, Pfam."),
    pathway: str | None = Query(default=None),
    target_class: str | None = Query(default=None),
    species: str | None = Query(default=None),
    has_pocket: bool | None = Query(default=None),
    page: int = Query(default=1, ge=1),
    page_size: int = Query(default=25, ge=1, le=200),
    conn: sqlite3.Connection = Depends(get_ro_conn),
) -> PaginatedResponse:
    wheres: list[str] = []
    params: list[Any] = []
    join_fts = ""

    if q and q.strip():
        fts_q = make_fts_query(q)
        if fts_q:
            join_fts = "JOIN fts_targets f ON t.target_id = f.target_id"
            wheres.append("fts_targets MATCH ?")
            params.append(fts_q)
    if pathway:
        wheres.append("t.immune_pathway = ?")
        params.append(pathway)
    if target_class:
        wheres.append("t.target_class = ?")
        params.append(target_class)
    if species:
        wheres.append("t.species_name = ?")
        params.append(species)
    if has_pocket is True:
        wheres.append("t.pocket_center_x IS NOT NULL")

    where_sql = ("WHERE " + " AND ".join(wheres)) if wheres else ""
    total = conn.execute(f"SELECT COUNT(*) FROM targets t {join_fts} {where_sql}", params).fetchone()[0]
    offset = (page - 1) * page_size
    rows = conn.execute(
        f"""
        SELECT t.target_id, t.gene_symbol, t.protein_name, t.species_name, t.taxon_id,
               t.uniprot_id, t.target_class, t.immune_pathway, t.sub_pathway,
               t.subcellular_location, t.docking_ph, t.pdb_id, t.alphafold_id,
               t.structure_source, t.pocket_source, t.pfam_domains,
               (t.pocket_center_x IS NOT NULL) AS has_pocket,
               (SELECT COUNT(*) FROM interactions i WHERE i.target_id = t.target_id) AS interaction_count,
               (SELECT COUNT(*) FROM orthologs o WHERE o.source_target_id = t.target_id AND o.transfer_confidence IN ('High','Medium')) AS ortholog_count
        FROM targets t {join_fts} {where_sql}
        ORDER BY interaction_count DESC, t.target_id
        LIMIT ? OFFSET ?
        """,
        params + [page_size, offset],
    ).fetchall()

    return PaginatedResponse(
        total=total,
        page=page,
        page_size=page_size,
        total_pages=max(1, math.ceil(total / page_size)),
        items=[dict(r) for r in rows],
    )


@app.get("/api/v1/targets/{target_id}", tags=["Layer 1: Targets"])
def get_target_detail(target_id: str, conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    row = conn.execute("SELECT * FROM targets WHERE target_id = ? OR uniprot_id = ?", (target_id, target_id)).fetchone()
    if not row:
        raise HTTPException(status_code=404, detail=f"Target '{target_id}' not found.")
    t = dict(row)
    tid = t["target_id"]
    t["gene_aliases"] = _parse_json_list(t.get("gene_aliases"))
    t["required_cofactors"] = _parse_json_list(t.get("required_cofactors"))
    t["partner_proteins"] = _parse_json_list(t.get("partner_proteins"))
    t["pocket_residues"] = _parse_json_list(t.get("pocket_residues"))
    t["uniprot_url"] = f"https://www.uniprot.org/uniprotkb/{t['uniprot_id']}" if t.get("uniprot_id") else None
    t["alphafold_url"] = f"https://alphafold.ebi.ac.uk/entry/{t['uniprot_id']}" if t.get("uniprot_id") else None
    t["pdb_url"] = f"https://www.rcsb.org/structure/{t['pdb_id']}" if t.get("pdb_id") else None
    t["has_local_pdb"] = bool(t.get("pdb_id") and (STRUCTURES_DIR / "receptors" / f"{t['pdb_id'].upper()}.pdb").exists())

    # Linked interactions + elicitors
    int_rows = conn.execute(
        """
        SELECT i.*, e.name AS elicitor_name, e.cas_number, e.frac_group, e.is_prodrug,
               COALESCE(e.canonical_smiles, e.active_smiles) AS canonical_smiles, e.pubchem_cid
        FROM interactions i
        JOIN elicitors e ON i.elicitor_id = e.elicitor_id
        WHERE i.target_id = ?
        ORDER BY i.activity_label DESC, (i.p_activity IS NULL), i.p_activity DESC, i.interaction_id
        """,
        (tid,),
    ).fetchall()
    interactions = []
    for r in int_rows:
        d = dict(r)
        d["source_url"] = _source_url(d["data_source"], d["pmid"], d["doi"], d["citation_short"])
        interactions.append(d)

    # Layer 2 conserved crop orthologs
    ortho_rows = conn.execute(
        """
        SELECT ortholog_id, species_name, taxon_id, gene_id, global_seq_identity,
               pocket_seq_identity, key_residues_conserved, transfer_confidence, LENGTH(sequence) AS seq_length
        FROM orthologs
        WHERE source_target_id = ? AND transfer_confidence IN ('High','Medium')
        ORDER BY transfer_confidence, global_seq_identity DESC
        """,
        (tid,),
    ).fetchall()

    return {
        "target": t,
        "interactions": interactions,
        "orthologs": [dict(r) for r in ortho_rows],
    }


# ============================================================================
# Elicitors (Entity-Centric Layer 1)
# ============================================================================
@app.get("/api/v1/elicitors", response_model=PaginatedResponse, tags=["Layer 1: Elicitors"])
def list_elicitors(
    q: str | None = Query(default=None, description="Search by name, synonym, CAS, FRAC, InChIKey, ChEMBL."),
    frac_group: str | None = Query(default=None),
    source_type: str | None = Query(default=None),
    commercial_status: str | None = Query(default=None),
    only_prodrug: bool = Query(default=False),
    only_cas: bool = Query(default=False),
    page: int = Query(default=1, ge=1),
    page_size: int = Query(default=25, ge=1, le=200),
    conn: sqlite3.Connection = Depends(get_ro_conn),
) -> PaginatedResponse:
    wheres: list[str] = []
    params: list[Any] = []
    join_fts = ""

    if q and q.strip():
        fts_q = make_fts_query(q)
        if fts_q:
            join_fts = "JOIN fts_elicitors f ON e.elicitor_id = f.elicitor_id"
            wheres.append("fts_elicitors MATCH ?")
            params.append(fts_q)
    if frac_group:
        wheres.append("e.frac_group = ?")
        params.append(frac_group)
    if source_type:
        wheres.append("e.source_type = ?")
        params.append(source_type)
    if commercial_status:
        wheres.append("e.commercial_status = ?")
        params.append(commercial_status)
    if only_prodrug:
        wheres.append("e.is_prodrug = 1")
    if only_cas:
        wheres.append("e.cas_number IS NOT NULL AND e.cas_number != ''")

    where_sql = ("WHERE " + " AND ".join(wheres)) if wheres else ""
    total = conn.execute(f"SELECT COUNT(*) FROM elicitors e {join_fts} {where_sql}", params).fetchone()[0]
    offset = (page - 1) * page_size
    rows = conn.execute(
        f"""
        SELECT e.elicitor_id, e.name, e.modality, e.frac_group, e.chemical_class,
               e.source_type, e.commercial_status, e.is_prodrug, e.active_metabolite_id,
               COALESCE(e.canonical_smiles, e.active_smiles) AS canonical_smiles,
               e.inchikey, e.cas_number, e.pubchem_cid, e.chembl_id,
               e.molecular_formula, e.molecular_weight, e.xlogp,
               (SELECT COUNT(*) FROM interactions i WHERE i.elicitor_id = e.elicitor_id) AS interaction_count
        FROM elicitors e {join_fts} {where_sql}
        ORDER BY e.is_prodrug DESC, interaction_count DESC, e.elicitor_id
        LIMIT ? OFFSET ?
        """,
        params + [page_size, offset],
    ).fetchall()

    return PaginatedResponse(
        total=total,
        page=page,
        page_size=page_size,
        total_pages=max(1, math.ceil(total / page_size)),
        items=[dict(r) for r in rows],
    )


@app.get("/api/v1/elicitors/{elicitor_id}", tags=["Layer 1: Elicitors"])
def get_elicitor_detail(elicitor_id: str, conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    row = conn.execute(
        "SELECT * FROM elicitors WHERE elicitor_id = ? OR inchikey = ? OR cas_number = ?",
        (elicitor_id, elicitor_id, elicitor_id),
    ).fetchone()
    if not row:
        raise HTTPException(status_code=404, detail=f"Elicitor '{elicitor_id}' not found.")
    e = dict(row)
    eid = e["elicitor_id"]
    e["synonyms"] = _parse_json_list(e.get("synonyms"))
    e["pubchem_url"] = f"https://pubchem.ncbi.nlm.nih.gov/compound/{e['pubchem_cid']}" if e.get("pubchem_cid") else None
    e["chembl_url"] = (
        f"https://www.ebi.ac.uk/chembl/compound_report_card/{e['chembl_id']}/" if e.get("chembl_id") else None
    )

    active_metabolite = None
    if e.get("active_metabolite_id"):
        m = conn.execute(
            "SELECT elicitor_id, name, cas_number, COALESCE(canonical_smiles, active_smiles) AS canonical_smiles, pubchem_cid FROM elicitors WHERE elicitor_id = ?",
            (e["active_metabolite_id"],),
        ).fetchone()
        active_metabolite = dict(m) if m else None

    parent_prodrugs = [
        dict(r)
        for r in conn.execute(
            "SELECT elicitor_id, name, cas_number, frac_group, parent_smiles, pubchem_cid FROM elicitors WHERE active_metabolite_id = ?",
            (eid,),
        ).fetchall()
    ]

    int_rows = conn.execute(
        """
        SELECT i.*, t.gene_symbol, t.protein_name, t.species_name, t.uniprot_id, t.immune_pathway, t.pdb_id
        FROM interactions i
        JOIN targets t ON i.target_id = t.target_id
        WHERE i.elicitor_id = ?
        ORDER BY i.activity_label DESC, (i.p_activity IS NULL), i.p_activity DESC, i.interaction_id
        """,
        (eid,),
    ).fetchall()
    interactions = []
    for r in int_rows:
        d = dict(r)
        d["source_url"] = _source_url(d["data_source"], d["pmid"], d["doi"], d["citation_short"])
        interactions.append(d)

    return {
        "elicitor": e,
        "active_metabolite": active_metabolite,
        "parent_prodrugs": parent_prodrugs,
        "interactions": interactions,
    }


# ============================================================================
# Interactions (Layer 1 Core)
# ============================================================================
@app.get("/api/v1/interactions", tags=["Layer 1: Interactions"])
def list_interactions(
    q: str | None = Query(default=None),
    tier: str | None = Query(default=None),
    source: str | None = Query(default=None),
    scope: str | None = Query(default=None),
    pathway: str | None = Query(default=None),
    only_quant: bool = Query(default=False),
    only_neg: bool = Query(default=False),
    only_prodrug: bool = Query(default=False),
    export_tsv: bool = Query(default=False),
    page: int = Query(default=1, ge=1),
    page_size: int = Query(default=25, ge=1, le=500),
    conn: sqlite3.Connection = Depends(get_ro_conn),
) -> Any:
    wheres: list[str] = []
    params: list[Any] = []

    if q and q.strip():
        like = f"%{q.strip()}%"
        wheres.append(
            "(t.gene_symbol LIKE ? OR t.protein_name LIKE ? OR t.species_name LIKE ? OR t.uniprot_id LIKE ? "
            "OR e.name LIKE ? OR COALESCE(e.cas_number,'') LIKE ? OR COALESCE(e.canonical_smiles,'') LIKE ? "
            "OR COALESCE(i.pmid,'') LIKE ? OR COALESCE(i.host_pathogen_system,'') LIKE ? OR i.evidence_quote LIKE ?)"
        )
        params.extend([like] * 10)
    if tier:
        wheres.append("i.confidence_tier = ?")
        params.append(tier)
    if source:
        wheres.append("i.data_source = ?")
        params.append(source)
    if scope:
        wheres.append("i.elicitor_scope = ?")
        params.append(scope)
    if pathway:
        wheres.append("t.immune_pathway = ?")
        params.append(pathway)
    if only_quant:
        wheres.append("i.p_activity IS NOT NULL")
    if only_neg:
        wheres.append("i.activity_label = 0")
    if only_prodrug:
        wheres.append("e.is_prodrug = 1")

    where_sql = ("WHERE " + " AND ".join(wheres)) if wheres else ""
    base_from = "FROM interactions i JOIN targets t ON i.target_id=t.target_id JOIN elicitors e ON i.elicitor_id=e.elicitor_id"
    total = conn.execute(f"SELECT COUNT(*) {base_from} {where_sql}", params).fetchone()[0]

    limit_clause = "" if export_tsv else "LIMIT ? OFFSET ?"
    query_params = params if export_tsv else params + [page_size, (page - 1) * page_size]

    rows = conn.execute(
        f"""
        SELECT i.interaction_id, i.target_id, t.gene_symbol, t.protein_name, t.species_name, t.uniprot_id,
               t.target_class, t.immune_pathway, t.sub_pathway, t.pdb_id, t.alphafold_id,
               i.elicitor_id, e.name AS elicitor_name, e.cas_number, e.frac_group, e.is_prodrug,
               COALESCE(e.canonical_smiles, e.active_smiles) AS canonical_smiles, e.pubchem_cid,
               i.elicitor_scope, i.interaction_type, i.mode_of_action, i.activity_label, i.confidence_tier,
               i.assay_type, i.metric_type, i.metric_relation, i.metric_value, i.metric_unit, i.p_activity,
               i.mutagenesis_validated, i.mutagenesis_notes, i.immune_phenotype, i.host_pathogen_system,
               i.pmid, i.doi, i.publication_year, i.citation_short, i.evidence_quote, i.data_source, i.curation_status
        {base_from} {where_sql}
        ORDER BY CASE WHEN i.p_activity IS NOT NULL THEN 0 ELSE 1 END,
                 CASE i.confidence_tier WHEN 'Tier1_Structural' THEN 1 WHEN 'Tier1_Biophysical' THEN 2 ELSE 3 END,
                 i.interaction_id
        {limit_clause}
        """,
        query_params,
    ).fetchall()

    items = []
    for r in rows:
        d = dict(r)
        d["source_url"] = _source_url(d["data_source"], d["pmid"], d["doi"], d["citation_short"])
        items.append(d)

    if export_tsv:
        buf = io.StringIO()
        if items:
            cols = list(items[0].keys())
            w = csv.DictWriter(buf, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(items)
        return PlainTextResponse(
            buf.getvalue(),
            media_type="text/tab-separated-values",
            headers={"Content-Disposition": "attachment; filename=elitargetdb_interactions_filtered.tsv"},
        )

    return PaginatedResponse(
        total=total,
        page=page,
        page_size=page_size,
        total_pages=max(1, math.ceil(total / page_size)),
        items=items,
    )


# ============================================================================
# Layer 0 Full 51,593 Plant Targetome (FTS5 Real-Time Search!)
# ============================================================================
@app.get("/api/v1/targetome", response_model=PaginatedResponse, tags=["Layer 0: Targetome"])
def list_targetome(
    q: str | None = Query(default=None, description="FTS5 instant search across all 51,593 plant proteins."),
    priority: str | None = Query(default=None),
    family: str | None = Query(default=None),
    species: str | None = Query(default=None),
    only_brake: bool = Query(default=False),
    only_novel: bool = Query(default=False),
    only_pdb: bool = Query(default=False),
    page: int = Query(default=1, ge=1),
    page_size: int = Query(default=25, ge=1, le=200),
    conn: sqlite3.Connection = Depends(get_ro_conn),
) -> PaginatedResponse:
    wheres: list[str] = []
    params: list[Any] = []
    join_fts = ""

    if q and q.strip():
        fts_q = make_fts_query(q)
        if fts_q:
            join_fts = "JOIN fts_candidate_targets f ON c.uniprot_id = f.uniprot_id"
            wheres.append("fts_candidate_targets MATCH ?")
            params.append(fts_q)
    if priority:
        wheres.append("c.elicitor_target_priority = ?")
        params.append(priority)
    if family:
        wheres.append("c.druggable_family = ?")
        params.append(family)
    if species:
        wheres.append("c.species_name = ?")
        params.append(species)
    if only_brake:
        wheres.append("c.is_negative_regulator_brake = 1")
    if only_novel:
        wheres.append("c.in_layer1_validated = 0")
    if only_pdb:
        wheres.append("c.pdb_ids IS NOT NULL AND c.pdb_ids != ''")

    where_sql = ("WHERE " + " AND ".join(wheres)) if wheres else ""
    total = conn.execute(f"SELECT COUNT(*) FROM candidate_targets c {join_fts} {where_sql}", params).fetchone()[0]
    offset = (page - 1) * page_size
    rows = conn.execute(
        f"""
        SELECT c.uniprot_id, c.entry_name, c.reviewed, c.gene_symbol, c.protein_name,
               c.species_name, c.taxon_id, c.seq_length, c.in_layer1_validated,
               c.targetome_source, c.is_immune_related, c.is_hormone_related,
               c.is_negative_regulator_brake, c.druggable_family,
               c.elicitor_target_priority, c.priority_score, c.docking_ph,
               c.pdb_ids, c.alphafold_id, c.pfam_domains, c.go_biological_process
        FROM candidate_targets c {join_fts} {where_sql}
        ORDER BY c.priority_score DESC, c.reviewed DESC, c.uniprot_id
        LIMIT ? OFFSET ?
        """,
        params + [page_size, offset],
    ).fetchall()

    return PaginatedResponse(
        total=total,
        page=page,
        page_size=page_size,
        total_pages=max(1, math.ceil(total / page_size)),
        items=[dict(r) for r in rows],
    )


@app.get("/api/v1/targetome/{uniprot_id}", tags=["Layer 0: Targetome"])
def get_targetome_detail(uniprot_id: str, conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    row = conn.execute("SELECT * FROM candidate_targets WHERE uniprot_id = ?", (uniprot_id,)).fetchone()
    if not row:
        raise HTTPException(status_code=404, detail=f"Candidate protein '{uniprot_id}' not found.")
    d = dict(row)
    d["uniprot_url"] = f"https://www.uniprot.org/uniprotkb/{d['uniprot_id']}"
    d["alphafold_url"] = f"https://alphafold.ebi.ac.uk/entry/{d['uniprot_id']}"
    return d


# ============================================================================
# Layer 2 Cross-Crop Orthologs
# ============================================================================
@app.get("/api/v1/orthologs/{source_target_id}", tags=["Layer 2: Crop Orthologs"])
def get_target_orthologs(source_target_id: str, conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    src = conn.execute(
        "SELECT target_id, gene_symbol, species_name, uniprot_id, immune_pathway FROM targets WHERE target_id = ?",
        (source_target_id,),
    ).fetchone()
    if not src:
        raise HTTPException(status_code=404, detail=f"Source target '{source_target_id}' not found.")
    rows = conn.execute(
        """
        SELECT ortholog_id, species_name, taxon_id, gene_id, global_seq_identity,
               pocket_seq_identity, key_residues_conserved, transfer_confidence, sequence
        FROM orthologs
        WHERE source_target_id = ? AND transfer_confidence IN ('High','Medium')
        ORDER BY transfer_confidence, global_seq_identity DESC
        """,
        (source_target_id,),
    ).fetchall()
    return {"source_target": dict(src), "orthologs": [dict(r) for r in rows]}


# ============================================================================
# 3D Structures & Binding Pockets (Powers 3Dmol.js in frontend)
# ============================================================================
@app.get("/api/v1/structures/pdb/{pdb_id}", tags=["3D Structures"])
def get_pdb_structure(pdb_id: str) -> PlainTextResponse:
    clean = re.sub(r"[^A-Za-z0-9]", "", pdb_id).upper()
    if len(clean) != 4:
        raise HTTPException(status_code=400, detail="Invalid 4-character PDB ID.")
    path = STRUCTURES_DIR / "receptors" / f"{clean}.pdb"
    if not path.exists():
        raise HTTPException(status_code=404, detail=f"Local PDB file '{clean}.pdb' not cached.")
    return PlainTextResponse(path.read_text(encoding="utf-8", errors="replace"), media_type="chemical/x-pdb")


@app.get("/api/v1/structures/pocket/{target_id}", tags=["3D Structures"])
def get_target_pocket(target_id: str, conn: sqlite3.Connection = Depends(get_ro_conn)) -> dict[str, Any]:
    row = conn.execute(
        """
        SELECT target_id, gene_symbol, pdb_id, pdb_chain, pdb_ligand_id, alphafold_id,
               structure_source, pocket_source, pocket_center_x, pocket_center_y, pocket_center_z,
               pocket_size_x, pocket_size_y, pocket_size_z, pocket_residues
        FROM targets WHERE target_id = ?
        """,
        (target_id,),
    ).fetchone()
    if not row:
        raise HTTPException(status_code=404, detail=f"Target '{target_id}' not found.")
    d = dict(row)
    d["pocket_residues"] = _parse_json_list(d.get("pocket_residues"))
    d["has_local_pdb"] = bool(d.get("pdb_id") and (STRUCTURES_DIR / "receptors" / f"{d['pdb_id'].upper()}.pdb").exists())
    return d


# ============================================================================
# Interactive Search Tools (Sequence & SMILES)
# ============================================================================
@app.post("/api/v1/search/sequence", tags=["Search Tools"])
def search_by_sequence(req: SequenceSearchRequest, request: Request) -> dict[str, Any]:
    search_rate_limiter.check(_client_ip(request))
    try:
        return get_sequence_engine().search(
            query_raw=req.sequence,
            scope=req.scope,
            top_k=req.top_k,
            min_identity=req.min_identity,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@app.post("/api/v1/search/smiles", tags=["Search Tools"])
def search_by_smiles(req: SmilesSearchRequest, request: Request) -> dict[str, Any]:
    search_rate_limiter.check(_client_ip(request))
    try:
        return get_chemical_engine().search(
            query_smiles=req.smiles,
            top_k=req.top_k,
            min_similarity=req.min_similarity,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


# ============================================================================
# Community Literature Submissions (FAIR Governance)
# ============================================================================
@app.post("/api/v1/submissions", response_model=SubmissionResponse, tags=["Community"])
def create_submission(payload: SubmissionCreate, request: Request) -> SubmissionResponse:
    submission_rate_limiter.check(_client_ip(request))
    # Anti-bot honeypot check: reject automated form fillers
    if payload.website and payload.website.strip():
        raise HTTPException(status_code=422, detail="Submission rejected by anti-spam validation.")

    ensure_submissions_table(SUBMISSIONS_DB_PATH)
    conn = sqlite3.connect(str(SUBMISSIONS_DB_PATH), timeout=10.0)
    conn.execute("PRAGMA busy_timeout = 5000;")
    try:
        current_total = conn.execute("SELECT COUNT(*) FROM submissions").fetchone()[0]
        if current_total >= MAX_STORED_SUBMISSIONS:
            raise HTTPException(
                status_code=503,
                detail="Submission queue is temporarily full; please contact the database curators directly.",
            )
        cur = conn.execute(
            """
            INSERT INTO submissions (
                submitter_name, submitter_email, institution,
                target_gene, target_species, target_uniprot,
                elicitor_name, elicitor_smiles, assay_type,
                metric_summary, pmid_or_doi, evidence_quote, notes
            ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)
            """,
            (
                payload.submitter_name.strip(),
                payload.submitter_email.strip(),
                (payload.institution or "").strip() or None,
                payload.target_gene.strip(),
                payload.target_species.strip(),
                (payload.target_uniprot or "").strip() or None,
                payload.elicitor_name.strip(),
                (payload.elicitor_smiles or "").strip() or None,
                payload.assay_type.strip(),
                (payload.metric_summary or "").strip() or None,
                payload.pmid_or_doi.strip(),
                payload.evidence_quote.strip(),
                (payload.notes or "").strip() or None,
            ),
        )
        sub_id = int(cur.lastrowid)
        conn.commit()
    finally:
        conn.close()
    return SubmissionResponse(
        submission_id=sub_id,
        status="pending_review",
        message=f"Thank you! Submission #{sub_id} has been recorded for curator verification.",
    )


@app.get("/api/v1/submissions/count", tags=["Community"])
def submissions_count() -> dict[str, int]:
    ensure_submissions_table(SUBMISSIONS_DB_PATH)
    conn = sqlite3.connect(str(SUBMISSIONS_DB_PATH))
    cnt = conn.execute("SELECT COUNT(*) FROM submissions").fetchone()[0]
    conn.close()
    return {"total_submissions": cnt}


# ============================================================================
# Static Frontend & Release Bundle Mounts
# ============================================================================
if RELEASE_DIR.exists():
    app.mount("/data/release_v1", StaticFiles(directory=str(RELEASE_DIR)), name="release_v1")
    app.mount("/downloads", StaticFiles(directory=str(RELEASE_DIR)), name="downloads")

if WEB_DIR.exists():
    app.mount("/web", StaticFiles(directory=str(WEB_DIR), html=True), name="web")

    @app.get("/", include_in_schema=False)
    def root_redirect() -> RedirectResponse:
        return RedirectResponse(url="/web/")
