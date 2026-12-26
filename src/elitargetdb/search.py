"""Lightweight protein sequence & SMILES chemical similarity search engines for EliTargetDB."""

from __future__ import annotations

import os
import re
import sqlite3
import threading
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from typing import Any

# Optional RDKit acceleration for Morgan FP + SMARTS substructure matching
try:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem

    HAS_RDKIT = True
except Exception:
    HAS_RDKIT = False

AA_CLEAN_RE = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")
SMILES_TOKEN_RE = re.compile(r"Cl|Br|Si|Na|Ca|Mg|Zn|Fe|\[[^\]]+\]|@@?|%\d{2}|.")


def parse_fasta_sequence(raw: str) -> str:
    """Extract clean uppercase amino-acid sequence from raw text or FASTA input."""
    lines = [ln.strip() for ln in (raw or "").strip().splitlines() if ln.strip() and not ln.strip().startswith(">")]
    seq = "".join(lines).upper()
    return AA_CLEAN_RE.sub("", seq)


def _kmers(seq: str, k: int = 4) -> set[str]:
    if len(seq) < k:
        return {seq} if seq else set()
    return {seq[i : i + k] for i in range(len(seq) - k + 1)}


def _align_metrics(query: str, target: str) -> tuple[float, float, int]:
    """Fast C-accelerated local sequence similarity using dense matching-block clustering."""
    sm = SequenceMatcher(None, query, target, autojunk=False)
    blocks = [b for b in sm.get_matching_blocks() if b.size > 0]
    if not blocks:
        return 0.0, 0.0, 0
    # Anchor around the longest matching block to avoid far-away 1-aa noise inflating span
    anchor = max(blocks, key=lambda b: b.size)
    max_window = int(len(query) * 1.4) + 20
    local_blocks = [
        b for b in blocks if abs((b.b - anchor.b) - (b.a - anchor.a)) <= max_window
    ] or [anchor]
    matched = sum(b.size for b in local_blocks)
    q_span = max(1, (local_blocks[-1].a + local_blocks[-1].size) - local_blocks[0].a)
    t_span = max(1, (local_blocks[-1].b + local_blocks[-1].size) - local_blocks[0].b)
    aligned_len = max(q_span, min(t_span, int(q_span * 1.25) + 5), matched)
    identity = min(1.0, matched / aligned_len)
    q_cov = min(1.0, q_span / max(1, len(query)))
    return round(identity, 4), round(q_cov, 4), matched


def _ro_uri(db_path: str) -> str:
    imm = os.environ.get("ELITARGETDB_IMMUTABLE", "0").strip().lower() in ("1", "true", "yes")
    return f"file:{db_path}?mode=ro&immutable=1" if imm else f"file:{db_path}?mode=ro"


class SequenceSearchEngine:
    """Thread-safe in-memory 4-mer/5-mer inverted index over Layer 1, Layer 2, and Layer 0 sequences."""

    MAX_QUERY_AA = 3000
    MAX_TARGET_ALIGN_AA = 3500

    def __init__(self, db_path: str) -> None:
        self.db_path = db_path
        self._lock = threading.Lock()
        self._loaded: set[str] = set()
        self._records: dict[str, list[dict[str, Any]]] = {}
        self._index: dict[str, dict[str, list[int]]] = {}
        self._l1_elicitors: dict[str, list[dict[str, Any]]] = {}

    def _ensure_l1_elicitors(self, conn: sqlite3.Connection) -> None:
        if self._l1_elicitors:
            return
        rows = conn.execute(
            """
            SELECT DISTINCT i.target_id, e.elicitor_id, e.name, i.activity_label, i.confidence_tier, i.p_activity
            FROM interactions i
            JOIN elicitors e ON i.elicitor_id = e.elicitor_id
            ORDER BY i.activity_label DESC, i.p_activity DESC
            """
        ).fetchall()
        for r in rows:
            self._l1_elicitors.setdefault(r["target_id"], []).append(
                {
                    "elicitor_id": r["elicitor_id"],
                    "name": r["name"],
                    "activity_label": r["activity_label"],
                    "confidence_tier": r["confidence_tier"],
                    "p_activity": r["p_activity"],
                }
            )

    def _load_scope(self, scope: str) -> None:
        if scope in self._loaded:
            return
        with self._lock:
            if scope in self._loaded:
                return
            conn = sqlite3.connect(_ro_uri(self.db_path), uri=True, timeout=5.0)
            conn.row_factory = sqlite3.Row
            self._ensure_l1_elicitors(conn)

            recs: list[dict[str, Any]] = []
            inv: dict[str, list[int]] = defaultdict(list)

            if scope == "layer1":
                rows = conn.execute(
                    """
                    SELECT target_id, gene_symbol, protein_name, species_name, uniprot_id,
                           target_class, immune_pathway, pdb_id, alphafold_id, sequence
                    FROM targets WHERE sequence IS NOT NULL AND sequence != ''
                    """
                ).fetchall()
                for r in rows:
                    seq = r["sequence"].upper()
                    idx = len(recs)
                    recs.append(
                        {
                            "layer": "Layer 1",
                            "record_id": r["target_id"],
                            "uniprot_id": r["uniprot_id"],
                            "gene_symbol": r["gene_symbol"],
                            "protein_name": r["protein_name"],
                            "species_name": r["species_name"],
                            "pathway_or_family": r["immune_pathway"],
                            "seq_length": len(seq),
                            "sequence": seq,
                            "known_elicitors": self._l1_elicitors.get(r["target_id"], [])[:8],
                        }
                    )
                    for km in _kmers(seq, 4):
                        inv[km].append(idx)

            elif scope == "layer2":
                rows = conn.execute(
                    """
                    SELECT o.ortholog_id, o.source_target_id, t.gene_symbol AS src_gene,
                           o.species_name, o.gene_id, o.transfer_confidence, o.global_seq_identity,
                           o.sequence, t.immune_pathway
                    FROM orthologs o
                    JOIN targets t ON o.source_target_id = t.target_id
                    WHERE o.transfer_confidence IN ('High', 'Medium')
                      AND o.sequence IS NOT NULL AND o.sequence != ''
                    """
                ).fetchall()
                for r in rows:
                    seq = r["sequence"].upper()
                    idx = len(recs)
                    recs.append(
                        {
                            "layer": "Layer 2",
                            "record_id": r["ortholog_id"],
                            "source_target_id": r["source_target_id"],
                            "uniprot_id": r["gene_id"],
                            "gene_symbol": f"{r['src_gene']} ortholog ({r['gene_id']})",
                            "protein_name": f"{r['src_gene']} conserved crop ortholog ({r['transfer_confidence']})",
                            "species_name": r["species_name"],
                            "pathway_or_family": r["immune_pathway"],
                            "seq_length": len(seq),
                            "sequence": seq,
                            "known_elicitors": self._l1_elicitors.get(r["source_target_id"], [])[:6],
                        }
                    )
                    for km in _kmers(seq, 4):
                        inv[km].append(idx)

            elif scope in ("layer0_priority", "layer0_all"):
                where = (
                    "WHERE elicitor_target_priority IN ('Priority_1_HighPotential','Priority_2_Druggable_Immune')"
                    if scope == "layer0_priority"
                    else ""
                )
                rows = conn.execute(
                    f"""
                    SELECT uniprot_id, gene_symbol, protein_name, species_name, druggable_family,
                           elicitor_target_priority, priority_score, is_negative_regulator_brake, sequence
                    FROM candidate_targets {where}
                    """
                ).fetchall()
                for r in rows:
                    seq = r["sequence"].upper()
                    idx = len(recs)
                    recs.append(
                        {
                            "layer": "Layer 0",
                            "record_id": r["uniprot_id"],
                            "uniprot_id": r["uniprot_id"],
                            "gene_symbol": r["gene_symbol"] or r["uniprot_id"],
                            "protein_name": r["protein_name"],
                            "species_name": r["species_name"],
                            "pathway_or_family": r["druggable_family"],
                            "priority_tier": r["elicitor_target_priority"],
                            "priority_score": r["priority_score"],
                            "is_brake": bool(r["is_negative_regulator_brake"]),
                            "seq_length": len(seq),
                            "sequence": seq,
                            "known_elicitors": [],
                        }
                    )
                    k = 5 if scope == "layer0_all" else 4
                    for km in _kmers(seq, k):
                        inv[km].append(idx)

            conn.close()
            self._records[scope] = recs
            self._index[scope] = dict(inv)
            self._loaded.add(scope)

    def search(self, query_raw: str, scope: str = "layer1", top_k: int = 20, min_identity: float = 0.25) -> dict[str, Any]:
        query = parse_fasta_sequence(query_raw)
        if len(query) < 12:
            raise ValueError("Query sequence must contain at least 12 valid standard amino acids.")
        if len(query) > self.MAX_QUERY_AA:
            raise ValueError(f"Query sequence exceeds maximum allowed length of {self.MAX_QUERY_AA} amino acids.")

        valid_scopes = {"layer1", "layer2", "layer0_priority", "layer0_all"}
        if scope not in valid_scopes:
            raise ValueError(f"Invalid scope '{scope}'. Choose from {sorted(valid_scopes)}.")

        self._load_scope(scope)
        recs = self._records[scope]
        inv = self._index[scope]
        k = 5 if scope == "layer0_all" else 4
        q_kmers = _kmers(query, k)

        votes: Counter[int] = Counter()
        for km in q_kmers:
            postings = inv.get(km)
            if postings:
                if scope == "layer0_all" and len(postings) > 800:
                    continue
                for idx in postings:
                    votes[idx] += 1

        # Cap candidates evaluated with exact alignment to keep latency bounded under load
        cand_indices = [idx for idx, _ in votes.most_common(min(50, max(30, top_k * 2)))]
        if scope == "layer1" and len(cand_indices) < 20:
            cand_indices = list(range(len(recs)))

        hits: list[dict[str, Any]] = []
        for idx in cand_indices:
            rec = recs[idx]
            target_seq = rec["sequence"][: self.MAX_TARGET_ALIGN_AA]
            ident, q_cov, matched = _align_metrics(query, target_seq)
            if ident < min_identity:
                continue
            kmer_jaccard = round(votes.get(idx, 0) / max(1, len(q_kmers)), 4)
            combined_score = round(ident * 0.65 + q_cov * 0.25 + min(1.0, kmer_jaccard) * 0.10, 4)
            hits.append(
                {
                    "layer": rec["layer"],
                    "record_id": rec["record_id"],
                    "source_target_id": rec.get("source_target_id"),
                    "uniprot_id": rec["uniprot_id"],
                    "gene_symbol": rec["gene_symbol"],
                    "protein_name": rec["protein_name"],
                    "species_name": rec["species_name"],
                    "pathway_or_family": rec["pathway_or_family"],
                    "seq_length": rec["seq_length"],
                    "identity": ident,
                    "query_coverage": q_cov,
                    "matched_residues": matched,
                    "score": combined_score,
                    "known_elicitors": rec["known_elicitors"],
                }
            )

        hits.sort(key=lambda x: (x["score"], x["identity"], x["matched_residues"]), reverse=True)
        return {
            "query_length": len(query),
            "scope": scope,
            "database_size": len(recs),
            "total_hits": len(hits),
            "hits": hits[:top_k],
        }


def _smiles_feature_set(smi: str) -> set[str]:
    """Chemistry-aware aromatic/Kekule-invariant fingerprint (pure-Python fallback)."""
    s = (smi or "").strip()
    if not s:
        return set()
    # Canonicalize aromatic vs Kekule forms: strip stereo, ring numbers, double bonds inside rings, lowercase
    norm = s.replace("@", "").replace("/", "").replace("\\", "")
    ske = re.sub(r"[0-9=#]", "", norm).upper()
    toks = SMILES_TOKEN_RE.findall(ske)
    feats: set[str] = set()
    for n in (2, 3, 4):
        for i in range(max(0, len(toks) - n + 1)):
            feats.add(f"{n}:" + "".join(toks[i : i + n]))
    # Atom composition counts (binned)
    upper_atoms = re.findall(r"CL|BR|SI|[CNOSPFIB]", norm.upper())
    counts = Counter(upper_atoms)
    for atom, cnt in counts.items():
        for step in (1, 2, 4, 8):
            if cnt >= step:
                feats.add(f"A:{atom}>={step}")
    # Key pharmacophore motifs (both Kekule and aromatic forms)
    for patterns, tag in [
        (("C(=O)O", "O=C(O)"), "COOH"),
        (("C(=O)N", "O=C(N)"), "AMIDE"),
        (("S(=O)(=O)", "O=S(=O)"), "SULFONYL"),
        (("c1ccccc1", "C1=CC=CC=C1", "C1=CC=C("), "BENZENE"),
        (("n", "N=C"), "NITROGEN_HETERO"),
        (("s", "S1", "s1"), "SULFUR_RING"),
        (("Cl",), "CHLORO"),
        (("F",), "FLUORO"),
        (("P(=O)",), "PHOSPHATE"),
    ]:
        if any(p in norm for p in patterns):
            feats.add(f"M:{tag}")
    return feats


class ChemicalSearchEngine:
    """Thread-safe SMILES similarity search over all Layer 1 small-molecule elicitors."""

    def __init__(self, db_path: str) -> None:
        self.db_path = db_path
        self._lock = threading.Lock()
        self._loaded = False
        self._elicitors: list[dict[str, Any]] = []

    def _load(self) -> None:
        if self._loaded:
            return
        with self._lock:
            if self._loaded:
                return
            conn = sqlite3.connect(_ro_uri(self.db_path), uri=True, timeout=5.0)
            conn.row_factory = sqlite3.Row

            targets_by_eid: dict[str, list[dict[str, Any]]] = defaultdict(list)
            for r in conn.execute(
                """
                SELECT DISTINCT i.elicitor_id, t.target_id, t.gene_symbol, t.species_name,
                                t.immune_pathway, i.activity_label, i.confidence_tier, i.p_activity
                FROM interactions i
                JOIN targets t ON i.target_id = t.target_id
                ORDER BY i.activity_label DESC, i.p_activity DESC
                """
            ):
                targets_by_eid[r["elicitor_id"]].append(
                    {
                        "target_id": r["target_id"],
                        "gene_symbol": r["gene_symbol"],
                        "species_name": r["species_name"],
                        "immune_pathway": r["immune_pathway"],
                        "activity_label": r["activity_label"],
                        "confidence_tier": r["confidence_tier"],
                        "p_activity": r["p_activity"],
                    }
                )

            loaded_list: list[dict[str, Any]] = []
            for r in conn.execute(
                """
                SELECT elicitor_id, name, active_smiles,
                       COALESCE(canonical_smiles, active_smiles) AS smi,
                       inchikey, cas_number, frac_group, chemical_class, source_type,
                       commercial_status, is_prodrug, molecular_weight, pubchem_cid
                FROM elicitors WHERE COALESCE(canonical_smiles, active_smiles) IS NOT NULL
                ORDER BY elicitor_id
                """
            ):
                smi = r["smi"]
                act_smi = r["active_smiles"] or smi
                rec: dict[str, Any] = {
                    "elicitor_id": r["elicitor_id"],
                    "name": r["name"],
                    "smiles": smi,
                    "_active_smiles": act_smi,
                    "inchikey": r["inchikey"],
                    "cas_number": r["cas_number"],
                    "frac_group": r["frac_group"],
                    "chemical_class": r["chemical_class"],
                    "commercial_status": r["commercial_status"],
                    "is_prodrug": bool(r["is_prodrug"]),
                    "molecular_weight": r["molecular_weight"],
                    "pubchem_cid": r["pubchem_cid"],
                    "known_targets": targets_by_eid.get(r["elicitor_id"], []),
                }
                if HAS_RDKIT:
                    mol = Chem.MolFromSmiles(smi)
                    rec["_mol"] = mol
                    rec["_fp"] = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048) if mol else None
                else:
                    rec["_feats"] = _smiles_feature_set(smi) | _smiles_feature_set(act_smi)
                loaded_list.append(rec)

            conn.close()
            self._elicitors = loaded_list
            self._loaded = True

    def search(self, query_smiles: str, top_k: int = 20, min_similarity: float = 0.20) -> dict[str, Any]:
        q = (query_smiles or "").strip()
        if len(q) < 3:
            raise ValueError("Query SMILES must be at least 3 characters.")

        self._load()
        hits: list[dict[str, Any]] = []

        if HAS_RDKIT:
            q_mol = Chem.MolFromSmiles(q)
            if q_mol is None:
                raise ValueError("Invalid SMILES string (could not be parsed by RDKit).")
            q_fp = AllChem.GetMorganFingerprintAsBitVect(q_mol, 2, nBits=2048)
            q_can = Chem.MolToSmiles(q_mol, isomericSmiles=True)
            engine_name = "rdkit_morgan_r2"
            for rec in self._elicitors:
                if rec["_fp"] is None:
                    continue
                sim = float(DataStructs.TanimotoSimilarity(q_fp, rec["_fp"]))
                is_sub = bool(rec["_mol"] and rec["_mol"].HasSubstructMatch(q_mol))
                if sim < min_similarity and not is_sub:
                    continue
                match_type = "exact" if rec["smiles"] == q_can else ("substructure" if is_sub else "similarity")
                hits.append(
                    {
                        **{k: v for k, v in rec.items() if not k.startswith("_")},
                        "tanimoto": round(sim, 4),
                        "match_type": match_type,
                    }
                )
        else:
            q_feats = _smiles_feature_set(q)
            if not q_feats:
                raise ValueError("Could not extract chemical features from query SMILES.")
            engine_name = "smiles_shingle_tanimoto"
            q_norm = q.replace("@", "").replace("/", "").replace("\\", "")
            for rec in self._elicitors:
                r_feats = rec["_feats"]
                inter = len(q_feats & r_feats)
                union = len(q_feats | r_feats)
                sim = inter / union if union else 0.0
                r_norm = rec["smiles"].replace("@", "").replace("/", "").replace("\\", "")
                a_norm = rec["_active_smiles"].replace("@", "").replace("/", "").replace("\\", "")
                exact = rec["smiles"] == q or rec["_active_smiles"] == q or r_norm == q_norm or a_norm == q_norm
                if exact:
                    sim = 1.0
                is_sub = (q_norm in r_norm or q_norm in a_norm) and len(q_norm) >= 5
                if sim < min_similarity and not is_sub:
                    continue
                match_type = "exact" if exact else ("substructure" if is_sub else "similarity")
                hits.append(
                    {
                        **{k: v for k, v in rec.items() if not k.startswith("_")},
                        "tanimoto": round(sim, 4),
                        "match_type": match_type,
                    }
                )

        hits.sort(key=lambda x: (1 if x["match_type"] == "exact" else 0, x["tanimoto"]), reverse=True)
        return {
            "query_smiles": q,
            "engine": engine_name,
            "database_size": len(self._elicitors),
            "total_hits": len(hits),
            "hits": hits[:top_k],
        }
