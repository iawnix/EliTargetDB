#!/usr/bin/env python3
"""Pipeline 09: Export optimized layered JSON payloads from `elitargetdb.sqlite`
and `data/release_v1/release_manifest.json` to power the static EliTargetDB web portal."""

from __future__ import annotations

import json
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
WEB_DIR = ROOT / "web"
WEB_DATA_DIR = WEB_DIR / "data"


def make_source_url(data_source: str, pmid: str | None, doi: str | None, citation_short: str | None) -> str:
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


def write_compact_json(path: Path, obj: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
    path.write_text(text, encoding="utf-8")
    return path.stat().st_size


def main() -> int:
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    manifest_path = ROOT / "data" / "release_v1" / "release_manifest.json"
    if not db_path.exists():
        print(f"Database not found: {db_path}", file=sys.stderr)
        return 1

    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row

    # ------------------------------------------------------------------
    # 1. summary.json — KPIs & pre-aggregated analytics charts (~15 KB)
    # ------------------------------------------------------------------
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
        "layer1_interactions": conn.execute("SELECT COUNT(*) FROM interactions").fetchone()[0],
        "layer1_dta_quantitative": conn.execute("SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL").fetchone()[0],
        "layer1_true_negatives": conn.execute("SELECT COUNT(*) FROM interactions WHERE activity_label=0").fetchone()[0],
        "layer1_with_pmid": conn.execute("SELECT COUNT(*) FROM interactions WHERE pmid IS NOT NULL").fetchone()[0],
        "layer1_expert_verified": conn.execute("SELECT COUNT(*) FROM interactions WHERE curation_status='expert_verified'").fetchone()[0],
        "layer1_core_scope": conn.execute("SELECT COUNT(*) FROM interactions WHERE elicitor_scope='Core_Immune_Elicitor'").fetchone()[0],
        "layer1_cas_filled": conn.execute("SELECT COUNT(*) FROM elicitors WHERE cas_number IS NOT NULL AND cas_number != ''").fetchone()[0],
        "layer2_orthologs_conserved": conn.execute(
            "SELECT COUNT(*) FROM orthologs WHERE transfer_confidence IN ('High','Medium')"
        ).fetchone()[0],
        "layer2_pairs": conn.execute("SELECT COUNT(*) FROM ortholog_interactions").fetchone()[0],
        "layer2_crops": conn.execute(
            "SELECT COUNT(DISTINCT species_name) FROM orthologs WHERE transfer_confidence IN ('High','Medium')"
        ).fetchone()[0],
    }

    by_family = [
        {"name": r[0], "count": r[1]}
        for r in conn.execute(
            """
            SELECT druggable_family, COUNT(*) AS n
            FROM candidate_targets
            WHERE druggable_family != 'Other_Plant_Protein'
            GROUP BY druggable_family ORDER BY n DESC
            """
        )
    ]

    by_tier = [
        {"name": r[0], "count": r[1]}
        for r in conn.execute(
            "SELECT confidence_tier, COUNT(*) AS n FROM interactions GROUP BY confidence_tier ORDER BY n DESC"
        )
    ]

    by_source = [
        {"name": r[0], "count": r[1]}
        for r in conn.execute(
            "SELECT data_source, COUNT(*) AS n FROM interactions GROUP BY data_source ORDER BY n DESC"
        )
    ]

    by_pathway = [
        {"name": r[0], "count": r[1]}
        for r in conn.execute(
            """
            SELECT t.immune_pathway, COUNT(*) AS n
            FROM interactions i JOIN targets t ON i.target_id=t.target_id
            GROUP BY t.immune_pathway ORDER BY n DESC LIMIT 12
            """
        )
    ]

    # pActivity histogram bins (3.0 to 9.5 in 0.5-unit steps)
    pacts = [
        float(r[0])
        for r in conn.execute("SELECT p_activity FROM interactions WHERE p_activity IS NOT NULL")
    ]
    bins = [(3.0 + 0.5 * i, 3.5 + 0.5 * i) for i in range(13)]
    pact_hist = []
    for lo, hi in bins:
        cnt = sum(1 for v in pacts if (lo <= v < hi) or (hi == 9.5 and v >= hi))
        pact_hist.append({"label": f"{lo:.1f}-{hi:.1f}", "lo": lo, "hi": hi, "count": cnt})

    by_crop = [
        {"species": r[0], "high": r[1], "medium": r[2], "total": r[3]}
        for r in conn.execute(
            """
            SELECT species_name,
                   SUM(CASE WHEN transfer_confidence='High' THEN 1 ELSE 0 END) AS hi,
                   SUM(CASE WHEN transfer_confidence='Medium' THEN 1 ELSE 0 END) AS med,
                   COUNT(*) AS tot
            FROM orthologs
            WHERE transfer_confidence IN ('High','Medium')
            GROUP BY species_name ORDER BY tot DESC
            """
        )
    ]

    by_priority = [
        {"name": r[0], "count": r[1]}
        for r in conn.execute(
            "SELECT elicitor_target_priority, COUNT(*) AS n FROM candidate_targets GROUP BY elicitor_target_priority ORDER BY n DESC"
        )
    ]

    splits_summary = {}
    for r in conn.execute(
        "SELECT split_scheme, fold_name, COUNT(*) FROM benchmark_splits GROUP BY split_scheme, fold_name"
    ):
        splits_summary.setdefault(r[0], {})[r[1]] = r[2]

    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {"files": []}

    summary_payload = {
        "version": "EliTargetDB v1.2",
        "kpis": kpis,
        "charts": {
            "druggable_families": by_family,
            "confidence_tiers": by_tier,
            "data_sources": by_source,
            "immune_pathways": by_pathway,
            "p_activity_histogram": pact_hist,
            "crop_orthologs": by_crop,
            "targetome_priorities": by_priority,
            "benchmark_splits": splits_summary,
        },
        "release_files": manifest.get("files", []),
    }
    sz_sum = write_compact_json(WEB_DATA_DIR / "summary.json", summary_payload)
    print(f"  [OK] web/data/summary.json ({sz_sum / 1024:.1f} KB)")

    # ------------------------------------------------------------------
    # 2. layer1_core.json — targets, elicitors & interactions (complete)
    # ------------------------------------------------------------------
    targets_map: dict[str, dict[str, Any]] = {}
    for r in conn.execute(
        """
        SELECT target_id, gene_symbol, gene_id, uniprot_id, protein_name, species_name, taxon_id,
               target_class, immune_pathway, sub_pathway, subcellular_location, docking_ph, growth_defense_tradeoff,
               oligomer_state, required_cofactors, partner_proteins,
               pfam_domains, interpro_domains, go_biological_process, go_molecular_function,
               pdb_id, pdb_ligand_id, alphafold_id, structure_source, pocket_source,
               pocket_center_x, pocket_center_y, pocket_center_z, pocket_residues,
               annotation_source, notes, sequence
        FROM targets ORDER BY target_id
        """
    ):
        targets_map[r["target_id"]] = {
            "id": r["target_id"],
            "gene": r["gene_symbol"],
            "gene_id": r["gene_id"],
            "uniprot": r["uniprot_id"],
            "name": r["protein_name"],
            "species": r["species_name"],
            "taxon": r["taxon_id"],
            "tclass": r["target_class"],
            "pathway": r["immune_pathway"],
            "sub_pathway": r["sub_pathway"],
            "subloc": r["subcellular_location"],
            "ph": r["docking_ph"],
            "tradeoff": r["growth_defense_tradeoff"],
            "oligomer": r["oligomer_state"],
            "cofactors": r["required_cofactors"],
            "partners": r["partner_proteins"],
            "pfam": r["pfam_domains"],
            "interpro": r["interpro_domains"],
            "go_bp": r["go_biological_process"],
            "go_mf": r["go_molecular_function"],
            "pdb": r["pdb_id"],
            "pdb_lig": r["pdb_ligand_id"],
            "af": r["alphafold_id"],
            "struct_src": r["structure_source"],
            "pocket_src": r["pocket_source"],
            "has_pocket": r["pocket_center_x"] is not None,
            "pocket_res": r["pocket_residues"],
            "ann_src": r["annotation_source"],
            "notes": r["notes"],
            "seq": r["sequence"],
        }

    elicitors_map: dict[str, dict[str, Any]] = {}
    for r in conn.execute(
        """
        SELECT elicitor_id, name, synonyms, frac_group, chemical_class, source_type,
               commercial_status, is_prodrug, active_metabolite_id, parent_smiles, active_smiles,
               COALESCE(canonical_smiles, active_smiles) AS canonical_smiles, inchikey,
               pubchem_cid, chembl_id, cas_number, molecular_formula, molecular_weight, xlogp,
               hbd, hba, tpsa, rotatable_bonds, iupac_name, stereochemistry_note, notes
        FROM elicitors ORDER BY elicitor_id
        """
    ):
        elicitors_map[r["elicitor_id"]] = {
            "id": r["elicitor_id"],
            "name": r["name"],
            "synonyms": r["synonyms"],
            "frac": r["frac_group"],
            "cclass": r["chemical_class"],
            "src_type": r["source_type"],
            "comm": r["commercial_status"],
            "prodrug": bool(r["is_prodrug"]),
            "met_id": r["active_metabolite_id"],
            "parent_smi": r["parent_smiles"],
            "smiles": r["canonical_smiles"],
            "inchikey": r["inchikey"],
            "cid": r["pubchem_cid"],
            "chembl": r["chembl_id"],
            "cas": r["cas_number"],
            "formula": r["molecular_formula"],
            "mw": r["molecular_weight"],
            "logp": r["xlogp"],
            "hbd": r["hbd"],
            "hba": r["hba"],
            "tpsa": r["tpsa"],
            "rotb": r["rotatable_bonds"],
            "iupac": r["iupac_name"],
            "stereo": r["stereochemistry_note"],
            "notes": r["notes"],
        }

    interactions_list: list[dict[str, Any]] = []
    for r in conn.execute(
        """
        SELECT interaction_id, target_id, elicitor_id, interaction_type, mode_of_action,
               activity_label, confidence_tier, assay_type, metric_type, metric_relation,
               metric_value, metric_unit, p_activity, mutagenesis_validated, mutagenesis_notes,
               immune_phenotype, host_pathogen_system, pmid, doi, publication_year,
               citation_short, evidence_quote, data_source, curation_status, elicitor_scope
        FROM interactions ORDER BY
          CASE WHEN p_activity IS NOT NULL THEN 0 ELSE 1 END,
          CASE confidence_tier WHEN 'Tier1_Structural' THEN 1 WHEN 'Tier1_Biophysical' THEN 2 ELSE 3 END,
          interaction_id
        """
    ):
        interactions_list.append(
            {
                "id": r["interaction_id"],
                "tid": r["target_id"],
                "eid": r["elicitor_id"],
                "itype": r["interaction_type"],
                "moa": r["mode_of_action"],
                "label": r["activity_label"],
                "tier": r["confidence_tier"],
                "assay": r["assay_type"],
                "mtype": r["metric_type"],
                "mrel": r["metric_relation"],
                "mval": r["metric_value"],
                "munit": r["metric_unit"],
                "pact": r["p_activity"],
                "mut": bool(r["mutagenesis_validated"]),
                "mut_note": r["mutagenesis_notes"],
                "pheno": r["immune_phenotype"],
                "host_path": r["host_pathogen_system"],
                "pmid": r["pmid"],
                "doi": r["doi"],
                "year": r["publication_year"],
                "cite": r["citation_short"],
                "quote": r["evidence_quote"],
                "source": r["data_source"],
                "status": r["curation_status"],
                "scope": r["elicitor_scope"],
                "url": make_source_url(r["data_source"], r["pmid"], r["doi"], r["citation_short"]),
            }
        )

    sz_l1 = write_compact_json(
        WEB_DATA_DIR / "layer1_core.json",
        {"targets": targets_map, "elicitors": elicitors_map, "interactions": interactions_list},
    )
    print(f"  [OK] web/data/layer1_core.json ({sz_l1 / 1024:.1f} KB)")

    # ------------------------------------------------------------------
    # 3. targetome_p1.json — all Priority 1 candidates (with sequences!)
    # ------------------------------------------------------------------
    p1_rows = []
    for r in conn.execute(
        """
        SELECT uniprot_id, gene_symbol, protein_name, species_name, taxon_id, reviewed, seq_length,
               in_layer1_validated, targetome_source, is_immune_related, is_hormone_related,
               is_negative_regulator_brake, druggable_family, priority_score, docking_ph,
               pdb_ids, alphafold_id, pfam_domains, go_biological_process, sequence
        FROM candidate_targets
        WHERE elicitor_target_priority = 'Priority_1_HighPotential'
        ORDER BY priority_score DESC, reviewed DESC, uniprot_id
        """
    ):
        p1_rows.append(
            {
                "acc": r["uniprot_id"],
                "gene": r["gene_symbol"],
                "name": r["protein_name"],
                "sp": r["species_name"],
                "tax": r["taxon_id"],
                "rev": r["reviewed"],
                "len": r["seq_length"],
                "in_l1": r["in_layer1_validated"],
                "src": r["targetome_source"],
                "imm": r["is_immune_related"],
                "hor": r["is_hormone_related"],
                "brk": r["is_negative_regulator_brake"],
                "fam": r["druggable_family"],
                "score": r["priority_score"],
                "ph": r["docking_ph"],
                "pdb": r["pdb_ids"],
                "af": r["alphafold_id"],
                "pfam": r["pfam_domains"],
                "go_bp": r["go_biological_process"],
                "seq": r["sequence"],
            }
        )
    sz_p1 = write_compact_json(WEB_DATA_DIR / "targetome_p1.json", p1_rows)
    print(f"  [OK] web/data/targetome_p1.json ({len(p1_rows)} rows, {sz_p1 / 1024:.1f} KB)")

    # ------------------------------------------------------------------
    # 4. layer2_orthologs.json — grouped by source Layer-1 target
    # ------------------------------------------------------------------
    ortho_by_source: dict[str, dict[str, Any]] = {}
    for r in conn.execute(
        """
        SELECT o.ortholog_id, o.source_target_id, t.gene_symbol, t.species_name AS src_species,
               t.uniprot_id AS src_uniprot, t.immune_pathway,
               o.species_name, o.taxon_id, o.gene_id, o.global_seq_identity,
               o.pocket_seq_identity, o.key_residues_conserved, o.transfer_confidence,
               o.sequence
        FROM orthologs o
        JOIN targets t ON o.source_target_id = t.target_id
        WHERE o.transfer_confidence IN ('High', 'Medium')
        ORDER BY o.source_target_id, o.transfer_confidence, o.global_seq_identity DESC
        """
    ):
        sid = r["source_target_id"]
        if sid not in ortho_by_source:
            elics = [
                {"eid": er[0], "name": er[1], "label": er[2]}
                for er in conn.execute(
                    """
                    SELECT DISTINCT e.elicitor_id, e.name, i.activity_label
                    FROM interactions i JOIN elicitors e ON i.elicitor_id = e.elicitor_id
                    WHERE i.target_id = ? AND i.confidence_tier IN ('Tier1_Structural', 'Tier1_Biophysical')
                    """,
                    (sid,),
                )
            ]
            ortho_by_source[sid] = {
                "tid": sid,
                "gene": r["gene_symbol"],
                "src_species": r["src_species"],
                "src_uniprot": r["src_uniprot"],
                "pathway": r["immune_pathway"],
                "elicitors": elics,
                "orthologs": [],
            }
        ortho_by_source[sid]["orthologs"].append(
            {
                "oid": r["ortholog_id"],
                "sp": r["species_name"],
                "gid": r["gene_id"],
                "g_id": r["global_seq_identity"],
                "p_id": r["pocket_seq_identity"],
                "key_ok": r["key_residues_conserved"],
                "conf": r["transfer_confidence"],
                "seq": r["sequence"],
            }
        )

    ortho_list = sorted(ortho_by_source.values(), key=lambda x: len(x["orthologs"]), reverse=True)
    sz_l2 = write_compact_json(WEB_DATA_DIR / "layer2_orthologs.json", ortho_list)
    print(f"  [OK] web/data/layer2_orthologs.json ({len(ortho_list)} source targets, {sz_l2 / 1024:.1f} KB)")

    conn.close()
    print("\nWeb portal data export complete.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
