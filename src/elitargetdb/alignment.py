"""Lightweight protein alignment and binding-pocket residue conservation mapper."""

from __future__ import annotations

import re
from typing import Any

# Standard 3-letter to 1-letter amino acid mapping
AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

# Conservative physicochemical substitution groups for binding-pocket tolerance checks
CONSERVATIVE_GROUPS: list[set[str]] = [
    {"R", "K", "H"},        # Positive
    {"D", "E"},             # Negative
    {"S", "T", "N", "Q"},   # Polar uncharged
    {"F", "Y", "W"},        # Aromatic
    {"I", "L", "V", "M"},   # Hydrophobic aliphatic
    {"A", "G"},             # Small
]


def is_conservative_sub(a: str, b: str) -> bool:
    if a == b:
        return True
    return any(a in g and b in g for g in CONSERVATIVE_GROUPS)


def parse_pocket_residue_token(token: str) -> tuple[str | None, int | None]:
    """Parse tokens like 'A:ARG419' or 'R419' into (one_letter_aa, 1-based residue_number)."""
    raw = token.split(":")[-1].strip().upper()
    m3 = re.match(r"^([A-Z]{3})(\d+)$", raw)
    if m3:
        return AA3_TO_1.get(m3.group(1)), int(m3.group(2))
    m1 = re.match(r"^([A-Z])(\d+)$", raw)
    if m1:
        return m1.group(1), int(m1.group(2))
    return None, None


def compute_pocket_conservation_from_aligned_pair(
    ref_aligned: str,
    ortho_aligned: str,
    pocket_tokens: list[str],
) -> dict[str, Any]:
    """
    Given two gapped aligned sequences (e.g. from Ensembl Compara homology alignment)
    and reference pocket residue tokens (1-based positions on ungapped ref sequence),
    compute global identity, pocket sequence identity, and key contact conservation.
    """
    if len(ref_aligned) != len(ortho_aligned) or not ref_aligned:
        raise ValueError("Aligned sequences must be non-empty and equal length")

    # Global sequence identity over aligned non-gap positions
    aligned_cols = 0
    identical_cols = 0
    ref_pos_to_col: dict[int, int] = {}
    ref_idx = 0
    for col, (ra, oa) in enumerate(zip(ref_aligned, ortho_aligned)):
        if ra != "-":
            ref_idx += 1
            ref_pos_to_col[ref_idx] = col
        if ra != "-" and oa != "-":
            aligned_cols += 1
            if ra == oa:
                identical_cols += 1

    global_identity = round(identical_cols / aligned_cols, 4) if aligned_cols else 0.0

    # Map pocket residues
    pocket_total = 0
    pocket_identical = 0
    pocket_conservative = 0
    disruptive_mutations: list[str] = []
    mapped_details: list[dict[str, Any]] = []

    for tok in pocket_tokens:
        aa, pos = parse_pocket_residue_token(tok)
        if not pos or pos not in ref_pos_to_col:
            continue
        col = ref_pos_to_col[pos]
        ref_aa = ref_aligned[col]
        ortho_aa = ortho_aligned[col]
        # Only count if reference residue matches expected amino acid (guards PDB numbering offset)
        if aa and ref_aa != aa:
            continue
        pocket_total += 1
        same = ref_aa == ortho_aa
        cons = is_conservative_sub(ref_aa, ortho_aa) if ortho_aa != "-" else False
        if same:
            pocket_identical += 1
        if cons:
            pocket_conservative += 1
        else:
            disruptive_mutations.append(f"{ref_aa}{pos}->{ortho_aa}")
        mapped_details.append(
            {"ref": f"{ref_aa}{pos}", "ortho": ortho_aa, "identical": same, "conservative": cons}
        )

    pocket_identity = round(pocket_identical / pocket_total, 4) if pocket_total else None
    key_conserved = int(len(disruptive_mutations) == 0) if pocket_total else 0

    if pocket_identity is not None:
        if pocket_identity >= 0.80 and key_conserved == 1 and global_identity >= 0.40:
            tier = "High"
        elif pocket_identity >= 0.65 and global_identity >= 0.40:
            tier = "Medium"
        else:
            tier = "Low_Excluded"
    else:
        # Fallback when reference target has AlphaFold/no cocrystal pocket yet:
        # require stricter global identity until pocket-level 3D mapping is completed.
        if global_identity >= 0.70:
            tier = "Medium"
        else:
            tier = "Low_Excluded"

    return {
        "global_seq_identity": global_identity,
        "pocket_residues_mapped": pocket_total,
        "pocket_seq_identity": pocket_identity,
        "pocket_conservative_ratio": round(pocket_conservative / pocket_total, 4) if pocket_total else None,
        "key_residues_conserved": key_conserved,
        "disruptive_mutations": disruptive_mutations,
        "transfer_confidence": tier,
    }
