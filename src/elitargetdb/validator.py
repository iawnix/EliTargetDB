"""Validation and standardization utilities for EliTargetDB records."""

from __future__ import annotations

import math
import re
from typing import Any

UNIT_TO_MOLAR: dict[str, float] = {
    "pM": 1e-12,
    "nM": 1e-9,
    "uM": 1e-6,
    "mM": 1e-3,
}

CONFIDENCE_TIERS = {
    "Tier1_Structural",
    "Tier1_Biophysical",
    "Tier2_GeneticBiochemical",
    "Tier3_PathwayOmics",
}

TARGET_CLASSES = {
    "Intracellular_Receptor",
    "PRR_RLK",
    "PRR_RLP",
    "Co_Receptor",
    "Metabolic_Enzyme",
    "Glycosyltransferase",
    "tRNA_Synthetase",
    "E3_Ubiquitin_Ligase_Complex",
    "Esterase_Hydrolase",
    "Redox_Enzyme",
    "Kinase",
    "Transcription_Factor",
    "Epigenetic_Regulator",
    "Chaperone_Binding_Protein",
    "Negative_Regulator",
    "Other",
}

SUBCELLULAR_PH_DEFAULTS = {
    "apoplast_extracellular": 5.5,
    "plasma_membrane_ectodomain": 5.5,
    "plasma_membrane_kinase_domain": 7.2,
    "cytoplasm": 7.3,
    "nucleus": 7.3,
    "cytoplasm_nucleus": 7.3,
    "chloroplast_stroma": 8.0,
    "mitochondria": 7.8,
    "vacuole": 5.5,
    "unknown": 7.3,
}

SMILES_ALLOWED_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)\\/=#%\.\*\$:~]+$")


def compute_p_activity(
    metric_type: str | None,
    metric_value: float | None,
    metric_unit: str | None,
) -> float | None:
    """Convert quantitative molar affinity (Kd/Ki/IC50/EC50) to pActivity (-log10 M)."""
    if metric_type not in {"Kd", "Ki", "IC50", "EC50"}:
        return None
    if metric_value is None or metric_value <= 0 or metric_unit not in UNIT_TO_MOLAR:
        return None
    molar = metric_value * UNIT_TO_MOLAR[metric_unit]
    return round(-math.log10(molar), 3)


def check_smiles_syntax(smiles: str) -> tuple[bool, str]:
    """Basic SMILES syntax and bracket/parenthesis balance check (uses RDKit if installed)."""
    if not smiles or not isinstance(smiles, str):
        return False, "Empty SMILES"
    smiles = smiles.strip()
    if not SMILES_ALLOWED_RE.match(smiles):
        return False, f"Illegal characters in SMILES: {smiles}"

    # Parenthesis and bracket balance check
    paren = 0
    bracket = 0
    for ch in smiles:
        if ch == "(":
            paren += 1
        elif ch == ")":
            paren -= 1
            if paren < 0:
                return False, f"Unbalanced parentheses in SMILES: {smiles}"
        elif ch == "[":
            bracket += 1
        elif ch == "]":
            bracket -= 1
            if bracket < 0:
                return False, f"Unbalanced brackets in SMILES: {smiles}"
    if paren != 0 or bracket != 0:
        return False, f"Unclosed parentheses/brackets in SMILES: {smiles}"

    try:
        from rdkit import Chem  # type: ignore

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False, f"RDKit failed to parse SMILES: {smiles}"
    except ImportError:
        pass

    return True, "ok"


def try_canonicalize_smiles(smiles: str) -> tuple[str | None, str | None, float | None]:
    """Return (canonical_smiles, inchikey, mw) when RDKit is installed; else (None, None, None)."""
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Chem import Descriptors, inchi  # type: ignore

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None, None, None
        can_smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        ikey = inchi.MolToInchiKey(mol)
        mw = round(float(Descriptors.MolWt(mol)), 2)
        return can_smi, ikey, mw
    except ImportError:
        return None, None, None


def validate_seed_bundle(bundle: dict[str, Any]) -> list[str]:
    """Validate cross-table integrity, biological constraints, and SMILES syntax."""
    errors: list[str] = []

    targets = bundle.get("targets", [])
    elicitors = bundle.get("elicitors", [])
    interactions = bundle.get("interactions", [])

    target_ids: set[str] = set()
    for t in targets:
        tid = t.get("target_id")
        if not tid:
            errors.append("Target missing target_id")
            continue
        if tid in target_ids:
            errors.append(f"Duplicate target_id: {tid}")
        target_ids.add(tid)

        if t.get("target_class") not in TARGET_CLASSES:
            errors.append(f"{tid}: invalid target_class={t.get('target_class')}")
        loc = t.get("subcellular_location")
        if loc not in SUBCELLULAR_PH_DEFAULTS:
            errors.append(f"{tid}: invalid subcellular_location={loc}")
        if not isinstance(t.get("taxon_id"), int):
            errors.append(f"{tid}: taxon_id must be integer")

    elicitor_ids: set[str] = set()
    for e in elicitors:
        eid = e.get("elicitor_id")
        if not eid:
            errors.append("Elicitor missing elicitor_id")
            continue
        if eid in elicitor_ids:
            errors.append(f"Duplicate elicitor_id: {eid}")
        elicitor_ids.add(eid)

        ok, msg = check_smiles_syntax(e.get("active_smiles", ""))
        if not ok:
            errors.append(f"{eid}: active_smiles invalid ({msg})")
        if e.get("parent_smiles"):
            ok_p, msg_p = check_smiles_syntax(e["parent_smiles"])
            if not ok_p:
                errors.append(f"{eid}: parent_smiles invalid ({msg_p})")
        if e.get("is_prodrug") and not e.get("active_metabolite_id") and e.get("parent_smiles") == e.get("active_smiles"):
            errors.append(f"{eid}: marked as prodrug but active_smiles equals parent_smiles without metabolite link")

    # Verify active_metabolite_id foreign keys
    for e in elicitors:
        mid = e.get("active_metabolite_id")
        if mid and mid not in elicitor_ids:
            errors.append(f"{e.get('elicitor_id')}: active_metabolite_id {mid} not found in elicitors")

    interaction_ids: set[str] = set()
    seen_pairs: set[tuple[str, str, str]] = set()
    for it in interactions:
        iid = it.get("interaction_id")
        if not iid:
            errors.append("Interaction missing interaction_id")
            continue
        if iid in interaction_ids:
            errors.append(f"Duplicate interaction_id: {iid}")
        interaction_ids.add(iid)

        tid = it.get("target_id")
        eid = it.get("elicitor_id")
        if tid not in target_ids:
            errors.append(f"{iid}: target_id {tid} not found")
        if eid not in elicitor_ids:
            errors.append(f"{iid}: elicitor_id {eid} not found")
        if it.get("confidence_tier") not in CONFIDENCE_TIERS:
            errors.append(f"{iid}: invalid confidence_tier={it.get('confidence_tier')}")
        if it.get("activity_label") not in {0, 1}:
            errors.append(f"{iid}: activity_label must be 0 or 1")
        if not it.get("evidence_quote"):
            errors.append(f"{iid}: missing evidence_quote")

        # Prevent silent duplication of exact (target, elicitor, interaction_type)
        key = (str(tid), str(eid), str(it.get("interaction_type")))
        if key in seen_pairs:
            errors.append(f"{iid}: duplicate (target_id, elicitor_id, interaction_type)={key}")
        seen_pairs.add(key)

    return errors
