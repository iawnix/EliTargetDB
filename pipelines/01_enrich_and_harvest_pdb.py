#!/usr/bin/env python3
"""Pipeline 01: Enrich seed DB via UniProt/PubChem/RCSB PDB + harvest plant immune Holo complexes."""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.apis import APIClient, extract_pdb_binding_pocket, filter_biological_ligands
from elitargetdb.db import export_view_to_tsv, summarize_db

# Priority ligand CCD IDs for canonical seed plant immune targets
PREFERRED_CCDS: set[str] = {
    "SAL", "AIN", "JAI", "JA1", "COR", "ATP", "ACP", "ANP", "AMP", "ADP",
    "NAD", "NAP", "NAI", "UDP", "U2F", "UPG", "ASP", "ABA", "PIP", "NHP",
    "BTH", "INA", "HEM", "HEC", "FAD",
}


def pick_best_holo_entry(entries: list[dict[str, Any]]) -> tuple[dict[str, Any], dict[str, Any]] | None:
    """Select the highest-quality Holo PDB entry + biologically relevant ligand."""
    candidates: list[tuple[int, float, dict[str, Any], dict[str, Any]]] = []
    for entry in entries:
        ligs = filter_biological_ligands(entry.get("nonpolymer_entities"))
        if not ligs:
            continue
        res_list = (entry.get("rcsb_entry_info") or {}).get("resolution_combined") or [99.0]
        res = float(res_list[0]) if res_list and res_list[0] is not None else 99.0
        for lig in ligs:
            priority = 0 if lig["ccd_id"] in PREFERRED_CCDS else 1
            candidates.append((priority, res, entry, lig))
    if not candidates:
        return None
    candidates.sort(key=lambda x: (x[0], x[1]))
    _, _, best_entry, best_lig = candidates[0]
    return best_entry, best_lig


def enrich_targets(conn: sqlite3.Connection, client: APIClient) -> dict[str, int]:
    rows = conn.execute(
        "SELECT target_id, gene_symbol, protein_name, taxon_id, gene_id FROM targets ORDER BY target_id"
    ).fetchall()
    stats = {"uniprot_resolved": 0, "pdb_holo_found": 0, "pockets_extracted": 0}
    receptors_dir = ROOT / "data" / "structures" / "receptors"
    pockets_dir = ROOT / "data" / "structures" / "pockets"
    pockets_dir.mkdir(parents=True, exist_ok=True)

    for row in rows:
        tid = row["target_id"]
        gene = row["gene_symbol"]
        taxon = row["taxon_id"]
        gene_id = row["gene_id"]
        pname = row["protein_name"]

        up = client.lookup_uniprot_target(gene, taxon, gene_id=gene_id, protein_name=pname)
        if not up or not up.get("uniprot_id"):
            print(f"  [WARN] UniProt not found for {tid} ({gene}, tax={taxon})")
            continue

        stats["uniprot_resolved"] += 1
        uniprot_id = up["uniprot_id"]
        pdb_ids = up.get("pdb_ids") or client.search_pdb_by_uniprot(uniprot_id, limit=25)

        best_pdb_id = None
        best_chain = None
        best_lig_ccd = None
        structure_source = "AlphaFold" if up.get("alphafold_id") else "Pending"
        pocket_source = "Pending"
        pocket_center = [None, None, None]
        pocket_size = [None, None, None]
        pocket_residues = None

        if pdb_ids:
            entries = client.fetch_pdb_entries_graphql(pdb_ids[:25])
            picked = pick_best_holo_entry(entries)
            if picked:
                best_entry, best_lig = picked
                best_pdb_id = best_entry["rcsb_id"]
                best_lig_ccd = best_lig["ccd_id"]
                structure_source = "PDB_Holo"
                stats["pdb_holo_found"] += 1

                pdb_file = client.download_pdb_file(best_pdb_id, receptors_dir / f"{best_pdb_id}.pdb")
                if pdb_file:
                    pocket = extract_pdb_binding_pocket(pdb_file, best_lig_ccd)
                    if pocket:
                        pocket_source = "Cocrystal_5A"
                        pocket_center = pocket["pocket_center"]
                        pocket_size = pocket["pocket_size"]
                        pocket_residues = json.dumps(pocket["pocket_residues"], ensure_ascii=False)
                        best_chain = ",".join(pocket["contact_chains"]) if pocket["contact_chains"] else None
                        stats["pockets_extracted"] += 1
                        pocket_out = pockets_dir / f"{tid}_{best_pdb_id}_{best_lig_ccd}.json"
                        pocket_out.write_text(
                            json.dumps(
                                {
                                    "target_id": tid,
                                    "gene_symbol": gene,
                                    "uniprot_id": uniprot_id,
                                    "pdb_id": best_pdb_id,
                                    **pocket,
                                },
                                indent=2,
                            )
                            + "\n",
                            encoding="utf-8",
                        )
            else:
                # Apo PDB structure exists
                best_pdb_id = pdb_ids[0]
                structure_source = "PDB_Apo"

        conn.execute(
            """
            UPDATE targets
            SET uniprot_id = ?,
                sequence = ?,
                alphafold_id = ?,
                pdb_id = ?,
                pdb_chain = ?,
                pdb_ligand_id = ?,
                structure_source = ?,
                pocket_source = ?,
                pocket_center_x = ?,
                pocket_center_y = ?,
                pocket_center_z = ?,
                pocket_size_x = ?,
                pocket_size_y = ?,
                pocket_size_z = ?,
                pocket_residues = ?,
                enrichment_status = 'api_verified'
            WHERE target_id = ?
            """,
            (
                uniprot_id,
                up.get("sequence"),
                up.get("alphafold_id"),
                best_pdb_id,
                best_chain,
                best_lig_ccd,
                structure_source,
                pocket_source,
                pocket_center[0],
                pocket_center[1],
                pocket_center[2],
                pocket_size[0],
                pocket_size[1],
                pocket_size[2],
                pocket_residues,
                tid,
            ),
        )
        print(
            f"  [OK] {tid} {gene:<10s} -> UniProt={uniprot_id} | Struct={structure_source} "
            f"(PDB={best_pdb_id or '-'}, Lig={best_lig_ccd or '-'}, Pocket={pocket_source})"
        )

    conn.commit()
    return stats


def enrich_elicitors(conn: sqlite3.Connection, client: APIClient) -> dict[str, int]:
    rows = conn.execute(
        "SELECT elicitor_id, name, is_prodrug, parent_smiles, active_smiles FROM elicitors ORDER BY elicitor_id"
    ).fetchall()
    stats = {"pubchem_resolved": 0, "failed": 0}

    for row in rows:
        eid = row["elicitor_id"]
        name = row["name"]
        is_prodrug = bool(row["is_prodrug"])
        # For prodrugs, resolve PubChem CID/MW for the administered parent compound,
        # while keeping canonical_smiles/inchikey aligned to active_smiles for docking.
        query_smiles = row["parent_smiles"] if (is_prodrug and row["parent_smiles"]) else row["active_smiles"]
        pc = client.lookup_pubchem_compound(name, smiles=query_smiles)
        if not pc:
            print(f"  [WARN] PubChem not found for {eid} ({name})")
            stats["failed"] += 1
            continue

        active_pc = pc
        if is_prodrug and row["active_smiles"] and row["active_smiles"] != query_smiles:
            active_pc = client.lookup_pubchem_compound(name, smiles=row["active_smiles"]) or pc

        stats["pubchem_resolved"] += 1
        conn.execute(
            """
            UPDATE elicitors
            SET pubchem_cid = ?,
                canonical_smiles = ?,
                inchikey = ?,
                molecular_weight = ?,
                enrichment_status = 'api_verified'
            WHERE elicitor_id = ?
            """,
            (
                pc["pubchem_cid"],
                active_pc["canonical_smiles"],
                active_pc["inchikey"],
                pc["molecular_weight"],
                eid,
            ),
        )
        print(
            f"  [OK] {eid} {name:<32s} -> CID={pc['pubchem_cid']} | MW={pc['molecular_weight']} | by={pc['matched_by']}"
        )

    conn.commit()
    return stats


def harvest_pdb_plant_immune_complexes(client: APIClient, max_rows: int = 400) -> list[dict[str, Any]]:
    """Harvest Viridiplantae small-molecule Holo complexes related to immunity/defense/hormones."""
    print(f"\n[3/4] Harvesting Viridiplantae immune/defense Holo PDB complexes (max_rows={max_rows})...")
    pdb_ids = client.search_pdb_plant_immune_complexes(max_rows=max_rows)
    print(f"  RCSB search returned {len(pdb_ids)} candidate PDB entries.")
    entries = client.fetch_pdb_entries_graphql(pdb_ids, batch_size=50)

    harvested: list[dict[str, Any]] = []
    for entry in entries:
        ligs = filter_biological_ligands(entry.get("nonpolymer_entities"))
        if not ligs:
            continue
        res_list = (entry.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        resolution = round(float(res_list[0]), 2) if res_list and res_list[0] is not None else None
        citation = entry.get("rcsb_primary_citation") or {}
        method = ((entry.get("exptl") or [{}])[0]).get("method")

        plant_polymers: list[dict[str, Any]] = []
        for poly in entry.get("polymer_entities") or []:
            orgs = poly.get("rcsb_entity_source_organism") or []
            ids = poly.get("rcsb_polymer_entity_container_identifiers") or {}
            uniprot_ids = ids.get("uniprot_ids") or []
            desc = (poly.get("rcsb_polymer_entity") or {}).get("pdbx_description")
            for org in orgs:
                sci = org.get("ncbi_scientific_name")
                tax = org.get("ncbi_taxonomy_id")
                if tax is not None:
                    plant_polymers.append(
                        {
                            "description": desc,
                            "species_name": sci,
                            "taxon_id": tax,
                            "uniprot_ids": uniprot_ids,
                            "chains": ids.get("auth_asym_ids") or [],
                        }
                    )
                    break

        if not plant_polymers:
            continue

        primary_poly = plant_polymers[0]
        for lig in ligs:
            harvested.append(
                {
                    "pdb_id": entry["rcsb_id"],
                    "title": (entry.get("struct") or {}).get("title"),
                    "method": method,
                    "resolution": resolution,
                    "species_name": primary_poly["species_name"],
                    "taxon_id": primary_poly["taxon_id"],
                    "uniprot_id": (primary_poly["uniprot_ids"] or [None])[0],
                    "protein_description": primary_poly["description"],
                    "ligand_ccd": lig["ccd_id"],
                    "ligand_name": lig["name"],
                    "ligand_mw": lig["mw"],
                    "ligand_smiles": lig["smiles"],
                    "ligand_inchikey": lig["inchikey"],
                    "pmid": citation.get("pdbx_database_id_PubMed"),
                    "doi": citation.get("pdbx_database_id_DOI"),
                    "year": citation.get("year"),
                }
            )

    out_json = ROOT / "data" / "raw" / "pdb_plant_immune_complexes.json"
    out_tsv = ROOT / "data" / "raw" / "pdb_plant_immune_complexes.tsv"
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(harvested, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    if harvested:
        headers = list(harvested[0].keys())
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=headers, delimiter="\t")
            writer.writeheader()
            writer.writerows(harvested)

    print(
        f"  Retained {len(harvested)} biologically relevant plant protein–ligand pairs "
        f"across {len({h['pdb_id'] for h in harvested})} PDB structures."
    )
    return harvested


def main() -> int:
    parser = argparse.ArgumentParser(description="Enrich seed DB & harvest plant immune PDB complexes.")
    parser.add_argument("--max-pdb-harvest", type=int, default=300, help="Max PDB entries to harvest.")
    parser.add_argument("--skip-harvest", action="store_true", help="Only enrich seed targets/elicitors.")
    parser.add_argument("--harvest-only", action="store_true", help="Skip seed enrichment and only harvest PDB.")
    args = parser.parse_args()

    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    if not db_path.exists():
        print("Database missing; run pipelines/00_build_seed_db.py first.", file=sys.stderr)
        return 1

    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    client = APIClient(cache_dir=ROOT / "data" / "raw" / "api_cache", delay_sec=0.15)

    t_stats = {}
    e_stats = {}
    if not args.harvest_only:
        print("[1/4] Enriching seed targets via UniProt + RCSB PDB + 3D pocket extraction...")
        t_stats = enrich_targets(conn, client)

        print("\n[2/4] Enriching seed elicitors via PubChem PUG-REST...")
        e_stats = enrich_elicitors(conn, client)

    harvested = []
    if not args.skip_harvest:
        harvested = harvest_pdb_plant_immune_complexes(client, max_rows=args.max_pdb_harvest)

    print("\n[4/4] Re-exporting enriched TSV views...")
    processed_dir = ROOT / "data" / "processed"
    for view_name, fname in [
        ("targets", "targets.tsv"),
        ("elicitors", "elicitors.tsv"),
        ("v_ai_core_dataset", "ai_core_dataset.tsv"),
        ("v_docking_gold_candidates", "docking_gold_candidates.tsv"),
    ]:
        n_rows = export_view_to_tsv(conn, view_name, processed_dir / fname)
        print(f"  Exported {n_rows:3d} rows -> data/processed/{fname}")

    report = {
        "target_enrichment": t_stats,
        "elicitor_enrichment": e_stats,
        "pdb_harvest_pairs": len(harvested),
        "pdb_harvest_unique_structures": len({h["pdb_id"] for h in harvested}),
        "db_summary": summarize_db(conn),
    }
    report_path = processed_dir / "pipeline01_report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n=== Pipeline 01 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
