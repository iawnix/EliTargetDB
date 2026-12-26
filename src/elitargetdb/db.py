"""SQLite database creation, ingestion, and export helpers for EliTargetDB."""

from __future__ import annotations

import csv
import json
import sqlite3
from pathlib import Path
from typing import Any

from .validator import SUBCELLULAR_PH_DEFAULTS, compute_p_activity, try_canonicalize_smiles

SCHEMA_PATH = Path(__file__).with_name("schema.sql")


def init_db(db_path: Path, overwrite: bool = False) -> sqlite3.Connection:
    """Create or open an EliTargetDB SQLite database and apply the schema."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if overwrite and db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
    conn.commit()
    return conn


def _json_or_none(value: Any) -> str | None:
    if value is None:
        return None
    if isinstance(value, str):
        return value
    return json.dumps(value, ensure_ascii=False)


def ingest_seed_bundle(conn: sqlite3.Connection, bundle: dict[str, Any]) -> dict[str, int]:
    """Insert targets, elicitors (metabolites first for FK), and interactions."""
    counts = {"targets": 0, "elicitors": 0, "interactions": 0}

    for t in bundle.get("targets", []):
        loc = t["subcellular_location"]
        docking_ph = t.get("docking_ph", SUBCELLULAR_PH_DEFAULTS.get(loc, 7.3))
        conn.execute(
            """
            INSERT OR REPLACE INTO targets (
                target_id, gene_symbol, gene_aliases, protein_name, species_name, taxon_id,
                gene_id, uniprot_id, target_class, subcellular_location, docking_ph,
                sequence, oligomer_state, required_cofactors, partner_proteins,
                pdb_id, pdb_chain, pdb_ligand_id, alphafold_id, structure_source,
                pocket_source, pocket_center_x, pocket_center_y, pocket_center_z,
                pocket_size_x, pocket_size_y, pocket_size_z, pocket_residues,
                immune_pathway, growth_defense_tradeoff, enrichment_status, notes
            ) VALUES (
                ?, ?, ?, ?, ?, ?,
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?, ?
            )
            """,
            (
                t["target_id"],
                t["gene_symbol"],
                _json_or_none(t.get("gene_aliases")),
                t["protein_name"],
                t["species_name"],
                t["taxon_id"],
                t.get("gene_id"),
                t.get("uniprot_id"),
                t["target_class"],
                loc,
                docking_ph,
                t.get("sequence"),
                t.get("oligomer_state", "monomer"),
                _json_or_none(t.get("required_cofactors")),
                _json_or_none(t.get("partner_proteins")),
                t.get("pdb_id"),
                t.get("pdb_chain"),
                t.get("pdb_ligand_id"),
                t.get("alphafold_id"),
                t.get("structure_source", "Pending"),
                t.get("pocket_source", "Pending"),
                t.get("pocket_center_x"),
                t.get("pocket_center_y"),
                t.get("pocket_center_z"),
                t.get("pocket_size_x"),
                t.get("pocket_size_y"),
                t.get("pocket_size_z"),
                _json_or_none(t.get("pocket_residues")),
                t["immune_pathway"],
                t.get("growth_defense_tradeoff", "Unknown"),
                t.get("enrichment_status", "pending_api_enrichment"),
                t.get("notes"),
            ),
        )
        counts["targets"] += 1

    # Insert non-prodrugs first so active_metabolite_id FKs resolve cleanly
    elicitors = sorted(bundle.get("elicitors", []), key=lambda x: int(bool(x.get("is_prodrug", 0))))
    for e in elicitors:
        can_smi, ikey, mw = try_canonicalize_smiles(e["active_smiles"])
        conn.execute(
            """
            INSERT OR REPLACE INTO elicitors (
                elicitor_id, name, synonyms, modality, frac_group, chemical_class,
                source_type, commercial_status, is_prodrug, active_metabolite_id,
                parent_smiles, active_smiles, canonical_smiles, inchikey,
                stereochemistry_note, pubchem_cid, chembl_id, cas_number,
                molecular_weight, enrichment_status, notes
            ) VALUES (
                ?, ?, ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?, ?,
                ?, ?, ?
            )
            """,
            (
                e["elicitor_id"],
                e["name"],
                _json_or_none(e.get("synonyms")),
                e.get("modality", "Small_Molecule"),
                e.get("frac_group"),
                e["chemical_class"],
                e["source_type"],
                e["commercial_status"],
                int(bool(e.get("is_prodrug", 0))),
                e.get("active_metabolite_id"),
                e.get("parent_smiles"),
                e["active_smiles"],
                e.get("canonical_smiles") or can_smi,
                e.get("inchikey") or ikey,
                e.get("stereochemistry_note"),
                e.get("pubchem_cid"),
                e.get("chembl_id"),
                e.get("cas_number"),
                e.get("molecular_weight") or mw,
                e.get("enrichment_status", "pending_api_enrichment"),
                e.get("notes"),
            ),
        )
        counts["elicitors"] += 1

    for it in bundle.get("interactions", []):
        p_act = it.get("p_activity")
        if p_act is None:
            p_act = compute_p_activity(
                it.get("metric_type"),
                it.get("metric_value"),
                it.get("metric_unit"),
            )
        conn.execute(
            """
            INSERT OR REPLACE INTO interactions (
                interaction_id, target_id, elicitor_id, interaction_type, mode_of_action,
                activity_label, confidence_tier, assay_type, metric_type, metric_relation,
                metric_value, metric_unit, p_activity, mutagenesis_validated, mutagenesis_notes,
                immune_phenotype, host_pathogen_system, pmid, doi, publication_year,
                citation_short, evidence_quote, data_source, curation_status
            ) VALUES (
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?, ?,
                ?, ?, ?, ?
            )
            """,
            (
                it["interaction_id"],
                it["target_id"],
                it["elicitor_id"],
                it["interaction_type"],
                it["mode_of_action"],
                int(it["activity_label"]),
                it["confidence_tier"],
                it["assay_type"],
                it.get("metric_type"),
                it.get("metric_relation"),
                it.get("metric_value"),
                it.get("metric_unit"),
                p_act,
                int(bool(it.get("mutagenesis_validated", 0))),
                it.get("mutagenesis_notes"),
                it.get("immune_phenotype"),
                it.get("host_pathogen_system"),
                it.get("pmid"),
                it.get("doi"),
                it.get("publication_year"),
                it.get("citation_short"),
                it["evidence_quote"],
                it.get("data_source", "Curated_Seed"),
                it.get("curation_status", "seed_curated"),
            ),
        )
        counts["interactions"] += 1

    conn.commit()
    return counts


def export_view_to_tsv(conn: sqlite3.Connection, view_name: str, output_path: Path) -> int:
    """Export a SQLite table or view to a UTF-8 TSV file."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    cur = conn.execute(f"SELECT * FROM {view_name}")
    rows = cur.fetchall()
    headers = [d[0] for d in cur.description]
    with output_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(headers)
        for row in rows:
            writer.writerow([row[h] for h in headers])
    return len(rows)


def summarize_db(conn: sqlite3.Connection) -> dict[str, Any]:
    """Return structured statistics for quick QC inspection."""
    summary: dict[str, Any] = {}
    for tbl in ("targets", "elicitors", "interactions", "orthologs", "ortholog_interactions"):
        summary[f"{tbl}_count"] = conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]

    tier_rows = conn.execute(
        "SELECT confidence_tier, COUNT(*) AS n FROM interactions GROUP BY confidence_tier ORDER BY n DESC"
    ).fetchall()
    summary["by_confidence_tier"] = {r["confidence_tier"]: r["n"] for r in tier_rows}

    label_rows = conn.execute(
        "SELECT activity_label, COUNT(*) AS n FROM interactions GROUP BY activity_label"
    ).fetchall()
    summary["by_activity_label"] = {
        ("active" if r["activity_label"] == 1 else "true_negative"): r["n"] for r in label_rows
    }

    prodrug_count = conn.execute("SELECT COUNT(*) FROM elicitors WHERE is_prodrug = 1").fetchone()[0]
    summary["prodrug_elicitors"] = prodrug_count

    species_rows = conn.execute(
        "SELECT species_name, COUNT(*) AS n FROM targets GROUP BY species_name ORDER BY n DESC"
    ).fetchall()
    summary["targets_by_species"] = {r["species_name"]: r["n"] for r in species_rows}

    return summary
