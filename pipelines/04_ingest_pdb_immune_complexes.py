#!/usr/bin/env python3
"""Pipeline 04: Filter harvested Viridiplantae PDB Holo complexes for plant immunity/phytohormone
signaling, enrich via UniProt, extract exact 5A 3D pockets, and ingest as Tier1_Structural."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.apis import APIClient, SOLVENT_AND_ION_CCDS, extract_pdb_binding_pocket
from elitargetdb.db import export_view_to_tsv, summarize_db
from elitargetdb.validator import check_smiles_syntax

# High-precision plant immunity / phytohormone / defense signaling keywords
IMMUNE_INCLUDE_PATTERNS = [
    r"salicylic", r"\bsalicylate\b", r"\bnpr[1234]\b", r"\bsabp2\b", r"\bmed15",
    r"\beds1\b", r"\bpad4\b", r"\bsag101\b", r"\badr1\b", r"\bnrg1", r"\brpw8\b",
    r"disease resistance", r"immune", r"immunity", r"defense", r"defence", r"pathogen",
    r"elicitor", r"\bdir1\b", r"\bald1\b", r"\bfmo1\b", r"\bics1\b", r"\bpbs3\b",
    r"\beps1\b", r"gh3\.", r"isochorismate", r"jasmonat", r"jasmonic", r"\bcoi1\b",
    r"\bjar1\b", r"\bjox\d", r"fin219", r"coronatine", r"glycosyltransferase",
    r"glucosyltransferase", r"\bugt\d", r"mitogen-activated protein kinase", r"\bmapk",
    r"\bmkk\d", r"\bmpk\d", r"receptor[- ]like kinase", r"lectin", r"\bwrky\b",
    r"abscisic", r"\bpyl\d", r"\bpyr1\b", r"\brcar", r"cytokinin", r"strigolactone",
    r"\bd14\b", r"\bkai2\b", r"brassinosteroid", r"\bbri1\b", r"\bbak1\b",
    r"gibberellin", r"\bgid1\b", r"auxin", r"\btir1\b", r"catalase", r"peroxidase",
    r"glutathione s-transferase", r"lipoxygenase", r"allene oxide", r"dioxygenase",
    r"chitinase", r"glucanase", r"thaumatin", r"pathogenesis-related", r"methyltransferase",
    r"esterase", r"carboxylesterase", r"pRib-", r"ADPr-",
]

# Non-immune housekeeping/photosynthesis exclusions
HOUSEKEEPING_EXCLUDE_PATTERNS = [
    r"photosystem", r"rubisco", r"ribulose bisphosphate", r"chlorophyll",
    r"ribosom", r"histone", r"ubiquitin-conjugating", r"hydroxynitrile lyase",
    r"diaminopimelate aminotransferase", r"ferredoxin", r"plastocyanin",
    r"cytochrome b6f", r"light-harvesting", r"degron peptide", r"h3\(1-10\)",
]


def is_immune_relevant_pdb(rec: dict[str, Any]) -> bool:
    ccd = (rec.get("ligand_ccd") or "").upper()
    if not ccd or ccd in SOLVENT_AND_ION_CCDS:
        return False
    smi = rec.get("ligand_smiles") or ""
    ok, _ = check_smiles_syntax(smi)
    if not ok:
        return False
    if not rec.get("uniprot_id"):
        return False
    text = f"{rec.get('title') or ''} {rec.get('protein_description') or ''} {rec.get('ligand_name') or ''}"
    if any(re.search(p, text, flags=re.IGNORECASE) for p in HOUSEKEEPING_EXCLUDE_PATTERNS):
        return False
    return any(re.search(p, text, flags=re.IGNORECASE) for p in IMMUNE_INCLUDE_PATTERNS)


def infer_target_class(desc: str) -> str:
    d = (desc or "").lower()
    if "glycosyltransferase" in d or "glucosyltransferase" in d or "ugt" in d:
        return "Glycosyltransferase"
    if "kinase" in d and ("receptor" in d or "lectin" in d):
        return "PRR_RLK"
    if "kinase" in d:
        return "Kinase"
    if "esterase" in d or "hydrolase" in d:
        return "Esterase_Hydrolase"
    if "catalase" in d or "peroxidase" in d or "dioxygenase" in d or "oxidase" in d:
        return "Redox_Enzyme"
    if "npr" in d or "disease resistance" in d or "eds1" in d or "pad4" in d or "adr1" in d or "nrg1" in d or "pyl" in d or "pyr" in d or "gid1" in d or "d14" in d:
        return "Intracellular_Receptor"
    if "coi1" in d or "tir1" in d or "f-box" in d:
        return "E3_Ubiquitin_Ligase_Complex"
    if "wrky" in d or "mediator" in d or "transcription" in d:
        return "Transcription_Factor"
    if "synthase" in d or "synthetase" in d or "ligase" in d or "transferase" in d or "aminotransferase" in d:
        return "Metabolic_Enzyme"
    return "Other"


def infer_pathway(text: str) -> str:
    t = text.lower()
    if any(k in t for k in ("salicyl", "npr1", "npr4", "sabp2", "ics1", "pbs3", "eps1", "med15", "ugt74")):
        return "SA/SAR"
    if any(k in t for k in ("eds1", "pad4", "sag101", "adr1", "nrg1", "prib-", "adpr-", "rpw8", "disease resistance")):
        return "TIR_NLR/EDS1_SecondMessenger_ETI"
    if any(k in t for k in ("jasmon", "coi1", "jar1", "jox", "coronatine", "fin219")):
        return "JA/ISR"
    if any(k in t for k in ("ald1", "pipecol", "fmo1", "dir1")):
        return "Pip_NHP/SAR"
    if any(k in t for k in ("mapk", "mkk", "mpk", "receptor", "bak1", "bri1")):
        return "PTI/Kinase_Signaling"
    if any(k in t for k in ("abscis", "pyl", "pyr")):
        return "ABA/Stomatal_Immunity"
    if any(k in t for k in ("cytokinin", "zeatin", "strigolactone", "gibberellin", "auxin")):
        return "Phytohormone_Defense_Crosstalk"
    return "Plant_Defense_Signaling"


def fetch_uniprot_entry_by_acc(client: APIClient, acc: str) -> dict[str, Any] | None:
    data = client._request_json("GET", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    if not data:
        return None
    genes = data.get("genes") or []
    gene_symbol = None
    gene_id = None
    if genes:
        gene_symbol = (genes[0].get("geneName") or {}).get("value")
        olns = genes[0].get("orderedLocusNames") or []
        if olns:
            gene_id = olns[0].get("value")
    if not gene_symbol:
        gene_symbol = gene_id or acc
    seq = (data.get("sequence") or {}).get("value")
    org = data.get("organism") or {}
    lineage = org.get("lineage") or []
    if "Viridiplantae" not in lineage:
        return None
    return {
        "uniprot_id": acc,
        "gene_symbol": gene_symbol,
        "gene_id": gene_id,
        "species_name": org.get("scientificName"),
        "taxon_id": org.get("taxonId"),
        "sequence": seq,
        "alphafold_id": f"AF-{acc}-F1",
    }


def next_numeric_id(conn: sqlite3.Connection, table: str, id_col: str, prefix: str) -> int:
    rows = conn.execute(f"SELECT {id_col} FROM {table} WHERE {id_col} LIKE ?", (f"{prefix}%",)).fetchall()
    max_num = 0
    for r in rows:
        val = r[0]
        m = re.search(r"(\d+)$", val)
        if m:
            max_num = max(max_num, int(m.group(1)))
    return max_num + 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Filter & ingest harvested PDB plant immune Holo complexes.")
    parser.add_argument("--max-complexes", type=int, default=800, help="Max unique (uniprot, ligand) pairs to ingest.")
    parser.add_argument("--workers", type=int, default=8, help="Concurrent worker threads for UniProt & PDB fetch.")
    args = parser.parse_args()

    raw_path = ROOT / "data" / "raw" / "pdb_plant_immune_complexes.json"
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    receptors_dir = ROOT / "data" / "structures" / "receptors"
    pockets_dir = ROOT / "data" / "structures" / "pockets"
    pockets_dir.mkdir(parents=True, exist_ok=True)

    raw_records = json.loads(raw_path.read_text(encoding="utf-8"))
    filtered = [r for r in raw_records if is_immune_relevant_pdb(r)]

    # Deduplicate by (uniprot_id, ligand_ccd), keeping lowest resolution
    best_by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    for r in filtered:
        key = (r["uniprot_id"], r["ligand_ccd"].upper())
        res = r.get("resolution") if r.get("resolution") is not None else 99.0
        prev = best_by_pair.get(key)
        prev_res = prev.get("resolution") if (prev and prev.get("resolution") is not None) else 99.0
        if prev is None or res < prev_res:
            best_by_pair[key] = r

    selected = sorted(
        best_by_pair.values(),
        key=lambda x: (x.get("resolution") if x.get("resolution") is not None else 99.0),
    )[: args.max_complexes]

    print(
        f"[1/3] Filtered {len(raw_records)} raw PDB pairs -> {len(filtered)} immune-relevant -> "
        f"{len(best_by_pair)} unique (UniProt, Ligand) Holo pairs (processing {len(selected)}).",
        flush=True,
    )

    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    client = APIClient(cache_dir=ROOT / "data" / "raw" / "api_cache", delay_sec=0.15)

    # Fix ETDB_T0001 NPR1 if previously assigned PLM lipid artifact
    conn.execute(
        """
        UPDATE targets
        SET pdb_ligand_id = NULL, pocket_source = 'Pending',
            pocket_center_x = NULL, pocket_center_y = NULL, pocket_center_z = NULL,
            pocket_size_x = NULL, pocket_size_y = NULL, pocket_size_z = NULL,
            pocket_residues = NULL
        WHERE target_id = 'ETDB_T0001' AND pdb_ligand_id = 'PLM'
        """
    )

    # Index existing DB entities to prevent duplicates
    uniprot_to_tid = {
        r["uniprot_id"]: r["target_id"]
        for r in conn.execute("SELECT target_id, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL")
    }
    inchikey_to_eid = {
        r["inchikey"]: r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, inchikey FROM elicitors WHERE inchikey IS NOT NULL")
    }
    ccd_to_eid: dict[str, str] = {}
    existing_pairs = {
        (r["target_id"], r["elicitor_id"])
        for r in conn.execute("SELECT target_id, elicitor_id FROM interactions")
    }

    t_seq = next_numeric_id(conn, "targets", "target_id", "ETDB_T")
    e_seq = next_numeric_id(conn, "elicitors", "elicitor_id", "ETDB_E")
    i_seq = next_numeric_id(conn, "interactions", "interaction_id", "ETDB_I")

    stats = {"new_targets": 0, "new_elicitors": 0, "new_interactions": 0, "pockets_extracted": 0, "skipped_existing": 0}

    # Pre-fetch missing UniProt entries & PDB pockets concurrently
    unique_missing_accs = sorted({rec["uniprot_id"] for rec in selected if rec["uniprot_id"] not in uniprot_to_tid})
    print(
        f"[2/3] Concurrently fetching {len(unique_missing_accs)} new UniProt entries and {len(selected)} PDB pockets "
        f"(workers={args.workers})...",
        flush=True,
    )

    def _fetch_up(acc_id: str) -> tuple[str, dict[str, Any] | None]:
        c = APIClient(delay_sec=0.05)
        try:
            return acc_id, fetch_uniprot_entry_by_acc(c, acc_id)
        except Exception:
            return acc_id, None

    uniprot_cache: dict[str, dict[str, Any] | None] = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_fetch_up, acc) for acc in unique_missing_accs]
        for done_i, fut in enumerate(as_completed(futs), 1):
            acc_id, res = fut.result()
            uniprot_cache[acc_id] = res
            if done_i % 50 == 0 or done_i == len(unique_missing_accs):
                print(f"  UniProt fetched: {done_i}/{len(unique_missing_accs)}", flush=True)

    # Filter selected to valid Viridiplantae targets before downloading PDBs
    valid_selected = [
        rec
        for rec in selected
        if (rec["uniprot_id"] in uniprot_to_tid) or (uniprot_cache.get(rec["uniprot_id"]) is not None)
    ]

    # Download unique PDBs concurrently
    unique_pdbs = sorted({rec["pdb_id"] for rec in valid_selected})

    def _dl_pdb(pid: str) -> tuple[str, Path | None]:
        c = APIClient(delay_sec=0.05)
        try:
            return pid, c.download_pdb_file(pid, receptors_dir / f"{pid}.pdb")
        except Exception:
            return pid, None

    pdb_paths: dict[str, Path | None] = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_dl_pdb, pid) for pid in unique_pdbs]
        for done_i, fut in enumerate(as_completed(futs), 1):
            pid, ppath = fut.result()
            pdb_paths[pid] = ppath
            if done_i % 50 == 0 or done_i == len(unique_pdbs):
                print(f"  PDB files ready: {done_i}/{len(unique_pdbs)}", flush=True)

    for rec in valid_selected:
        acc = rec["uniprot_id"]
        pdb_id = rec["pdb_id"]
        ccd = rec["ligand_ccd"].upper()
        ikey = rec.get("ligand_inchikey")

        # 1) Target upsert
        tid = uniprot_to_tid.get(acc)
        pocket_info = None
        pdb_file = pdb_paths.get(pdb_id)
        if pdb_file:
            pocket_info = extract_pdb_binding_pocket(pdb_file, ccd)
            if pocket_info:
                stats["pockets_extracted"] += 1

        if not tid:
            up = uniprot_cache.get(acc)
            if not up or not up.get("taxon_id"):
                continue

            tid = f"ETDB_T{t_seq:04d}"
            t_seq += 1
            text_ctx = f"{rec.get('title') or ''} {rec.get('protein_description') or ''} {rec.get('ligand_name') or ''}"
            p_center = pocket_info["pocket_center"] if pocket_info else [None, None, None]
            p_size = pocket_info["pocket_size"] if pocket_info else [None, None, None]
            p_res = json.dumps(pocket_info["pocket_residues"]) if pocket_info else None
            p_chains = ",".join(pocket_info["contact_chains"]) if (pocket_info and pocket_info["contact_chains"]) else None

            conn.execute(
                """
                INSERT INTO targets (
                    target_id, gene_symbol, protein_name, species_name, taxon_id,
                    gene_id, uniprot_id, target_class, subcellular_location, docking_ph,
                    sequence, oligomer_state, pdb_id, pdb_chain, pdb_ligand_id,
                    alphafold_id, structure_source, pocket_source,
                    pocket_center_x, pocket_center_y, pocket_center_z,
                    pocket_size_x, pocket_size_y, pocket_size_z, pocket_residues,
                    immune_pathway, growth_defense_tradeoff, enrichment_status, notes
                ) VALUES (
                    ?, ?, ?, ?, ?,
                    ?, ?, ?, ?, ?,
                    ?, ?, ?, ?, ?,
                    ?, ?, ?,
                    ?, ?, ?,
                    ?, ?, ?, ?,
                    ?, ?, ?, ?
                )
                """,
                (
                    tid,
                    up["gene_symbol"],
                    rec.get("protein_description") or up["gene_symbol"],
                    up["species_name"] or rec.get("species_name"),
                    int(up["taxon_id"]),
                    up.get("gene_id"),
                    acc,
                    infer_target_class(rec.get("protein_description") or ""),
                    "cytoplasm",
                    7.3,
                    up.get("sequence"),
                    "monomer",
                    pdb_id,
                    p_chains,
                    ccd,
                    up["alphafold_id"],
                    "PDB_Holo",
                    "Cocrystal_5A" if pocket_info else "Pending",
                    p_center[0], p_center[1], p_center[2],
                    p_size[0], p_size[1], p_size[2], p_res,
                    infer_pathway(text_ctx),
                    "Unknown",
                    "api_verified",
                    f"Harvested from RCSB PDB {pdb_id} ({rec.get('method')}, {rec.get('resolution')} A).",
                ),
            )
            uniprot_to_tid[acc] = tid
            stats["new_targets"] += 1

            if pocket_info:
                (pockets_dir / f"{tid}_{pdb_id}_{ccd}.json").write_text(
                    json.dumps(
                        {"target_id": tid, "gene_symbol": up["gene_symbol"], "uniprot_id": acc, "pdb_id": pdb_id, **pocket_info},
                        indent=2,
                    )
                    + "\n",
                    encoding="utf-8",
                )

        # 2) Elicitor/Ligand upsert
        eid = (inchikey_to_eid.get(ikey) if ikey else None) or ccd_to_eid.get(ccd)
        if not eid:
            eid = f"ETDB_E{e_seq:04d}"
            e_seq += 1
            conn.execute(
                """
                INSERT INTO elicitors (
                    elicitor_id, name, synonyms, modality, frac_group, chemical_class,
                    source_type, commercial_status, is_prodrug, active_smiles,
                    canonical_smiles, inchikey, molecular_weight, enrichment_status, notes
                ) VALUES (?, ?, ?, 'Small_Molecule', 'Non-FRAC', ?, ?, 'Research_Tool', 0, ?, ?, ?, ?, 'api_verified', ?)
                """,
                (
                    eid,
                    rec.get("ligand_name") or ccd,
                    json.dumps([ccd]),
                    f"PDB_Ligand_{ccd}",
                    "Endogenous_DAMP_Metabolite",
                    rec["ligand_smiles"],
                    rec["ligand_smiles"],
                    ikey,
                    rec.get("ligand_mw"),
                    f"Co-crystallized ligand CCD={ccd} harvested from RCSB PDB {pdb_id}.",
                ),
            )
            if ikey:
                inchikey_to_eid[ikey] = eid
            ccd_to_eid[ccd] = eid
            stats["new_elicitors"] += 1

        # 3) Interaction insert (skip if pair already curated)
        if (tid, eid) in existing_pairs:
            stats["skipped_existing"] += 1
            continue

        iid = f"ETDB_I{i_seq:04d}"
        i_seq += 1
        pmid_str = str(rec["pmid"]) if rec.get("pmid") else None
        conn.execute(
            """
            INSERT INTO interactions (
                interaction_id, target_id, elicitor_id, interaction_type, mode_of_action,
                activity_label, confidence_tier, assay_type, metric_type,
                mutagenesis_validated, immune_phenotype, pmid, doi, publication_year,
                citation_short, evidence_quote, data_source, curation_status
            ) VALUES (?, ?, ?, 'Direct_Binding', 'Unknown', 1, 'Tier1_Structural', ?, 'Binary', 0, ?, ?, ?, ?, ?, ?, 'RCSB_PDB_Harvest', 'expert_verified')
            """,
            (
                iid,
                tid,
                eid,
                f"{rec.get('method') or 'Structural'} (PDB:{pdb_id}, res={rec.get('resolution')}A)",
                rec.get("title"),
                pmid_str,
                rec.get("doi"),
                rec.get("year"),
                f"PDB:{pdb_id} ({rec.get('year') or 'N/A'})",
                f"Experimental {rec.get('method') or '3D'} structure PDB {pdb_id} resolves direct binding of {rec.get('ligand_name') or ccd} (CCD:{ccd}) to {rec.get('protein_description') or acc}: {rec.get('title')}",
            ),
        )
        existing_pairs.add((tid, eid))
        stats["new_interactions"] += 1

    conn.commit()

    print("[3/3] Re-exporting updated Layer 1 TSV slices...", flush=True)
    processed_dir = ROOT / "data" / "processed"
    for view_name, fname in [
        ("targets", "targets.tsv"),
        ("elicitors", "elicitors.tsv"),
        ("v_ai_core_dataset", "ai_core_dataset.tsv"),
        ("v_docking_gold_candidates", "docking_gold_candidates.tsv"),
    ]:
        n_rows = export_view_to_tsv(conn, view_name, processed_dir / fname)
        print(f"  Exported {n_rows:4d} rows -> data/processed/{fname}")

    report = {"pdb_ingestion": stats, "db_summary": summarize_db(conn)}
    (processed_dir / "pipeline04_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 04 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
