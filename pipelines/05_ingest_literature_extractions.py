#!/usr/bin/env python3
"""Pipeline 05: Anti-hallucination quote verification, PubChem/UniProt resolution,
and SQLite ingestion for LLM-mined plant immune target–elicitor records."""

from __future__ import annotations

import argparse
import json
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.apis import APIClient
from elitargetdb.db import export_view_to_tsv, summarize_db
from elitargetdb.validator import CONFIDENCE_TIERS, compute_p_activity

SPECIES_TAXON_MAP: dict[str, int] = {
    "arabidopsis thaliana": 3702,
    "arabidopsis": 3702,
    "oryza sativa": 4530,
    "rice": 4530,
    "nicotiana tabacum": 4097,
    "tobacco": 4097,
    "nicotiana benthamiana": 4100,
    "solanum lycopersicum": 4081,
    "tomato": 4081,
    "triticum aestivum": 4565,
    "wheat": 4565,
    "zea mays": 4577,
    "maize": 4577,
    "glycine max": 3847,
    "soybean": 3847,
    "solanum tuberosum": 4113,
    "potato": 4113,
    "brassica napus": 3708,
    "cucumis sativus": 3659,
    "citrus sinensis": 2711,
    "vitis vinifera": 29760,
    "capsicum annuum": 4072,
    "gossypium hirsutum": 3635,
    "hordeum vulgare": 4513,
    "medicago truncatula": 3880,
    "populus trichocarpa": 3694,
}

VALID_INTERACTION_TYPES = {
    "Direct_Binding",
    "Enzymatic_Inhibition",
    "Enzymatic_Substrate_Activation",
    "Molecular_Glue_Complex",
    "Allosteric_Modulation",
    "Genetic_Epistasis_Dependent",
    "Pathway_Association",
}

VALID_MODES = {
    "Agonist",
    "Antagonist_Inhibitor",
    "Molecular_Glue",
    "Prodrug_Hydrolysis",
    "Priming_Modulator",
    "Inactive_Negative_Control",
    "Unknown",
}


def verify_quote_grounding(quote: str, abstract: str, min_overlap: float = 0.65) -> bool:
    """Programmatic anti-hallucination gate: ensure quote matches the paper's actual abstract."""
    if not quote or not abstract:
        return False
    norm_q = re.sub(r"\s+", " ", quote.strip().lower())
    norm_a = re.sub(r"\s+", " ", abstract.strip().lower())
    if norm_q in norm_a:
        return True
    q_tokens = set(re.findall(r"[a-z0-9]{3,}", norm_q))
    a_tokens = set(re.findall(r"[a-z0-9]{3,}", norm_a))
    if not q_tokens:
        return False
    return (len(q_tokens & a_tokens) / len(q_tokens)) >= min_overlap


def resolve_species_taxon(species_raw: str | None) -> tuple[str, int] | None:
    if not species_raw:
        return None
    s = species_raw.strip().lower()
    for key, tid in SPECIES_TAXON_MAP.items():
        if key in s:
            canonical = {
                3702: "Arabidopsis thaliana",
                4530: "Oryza sativa",
                4097: "Nicotiana tabacum",
                4100: "Nicotiana benthamiana",
                4081: "Solanum lycopersicum",
                4565: "Triticum aestivum",
                4577: "Zea mays",
                3847: "Glycine max",
                4113: "Solanum tuberosum",
                3708: "Brassica napus",
                3659: "Cucumis sativus",
                2711: "Citrus sinensis",
                29760: "Vitis vinifera",
                4072: "Capsicum annuum",
                3635: "Gossypium hirsutum",
                4513: "Hordeum vulgare",
                3880: "Medicago truncatula",
                3694: "Populus trichocarpa",
            }[tid]
            return canonical, tid
    return None


def next_numeric_id(conn: sqlite3.Connection, table: str, id_col: str, prefix: str) -> int:
    rows = conn.execute(f"SELECT {id_col} FROM {table} WHERE {id_col} LIKE ?", (f"{prefix}%",)).fetchall()
    max_num = 0
    for r in rows:
        m = re.search(r"(\d+)$", r[0])
        if m:
            max_num = max(max_num, int(m.group(1)))
    return max_num + 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify & ingest LLM-mined plant immune records.")
    parser.add_argument(
        "--input",
        type=Path,
        default=ROOT / "data" / "curated" / "mined_literature_records.json",
        help="JSON array of extracted literature records.",
    )
    args = parser.parse_args()

    if not args.input.exists():
        print(f"Input file not found: {args.input}", file=sys.stderr)
        return 1

    # Load ground-truth abstracts for programmatic quote verification
    corpus_by_pmid: dict[str, dict[str, Any]] = {}
    for corpus_path in [
        ROOT / "data" / "raw" / "shards" / "clean_plant_papers.json",
        ROOT / "data" / "raw" / "quant_shards" / "quant_plant_papers.json",
        ROOT / "data" / "raw" / "epmc_literature_corpus.json",
    ]:
        if corpus_path.exists():
            for p in json.loads(corpus_path.read_text(encoding="utf-8")):
                if p.get("pmid"):
                    corpus_by_pmid[str(p["pmid"])] = p

    raw_records = json.loads(args.input.read_text(encoding="utf-8"))
    print(f"[1/3] Loaded {len(raw_records)} extracted candidate records from {args.input.name}", flush=True)

    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    client = APIClient(cache_dir=ROOT / "data" / "raw" / "api_cache", delay_sec=0.2)

    uniprot_to_tid = {
        r["uniprot_id"]: r["target_id"]
        for r in conn.execute("SELECT target_id, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL")
    }
    gene_tax_to_tid = {
        (r["gene_symbol"].upper(), r["taxon_id"]): r["target_id"]
        for r in conn.execute("SELECT target_id, gene_symbol, taxon_id FROM targets")
    }
    inchikey_to_eid = {
        r["inchikey"]: r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, inchikey FROM elicitors WHERE inchikey IS NOT NULL")
    }
    name_to_eid = {
        r["name"].lower(): r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, name FROM elicitors")
    }
    existing_pairs = {
        (r["target_id"], r["elicitor_id"], r["pmid"])
        for r in conn.execute("SELECT target_id, elicitor_id, pmid FROM interactions")
    }

    t_seq = next_numeric_id(conn, "targets", "target_id", "ETDB_T")
    e_seq = next_numeric_id(conn, "elicitors", "elicitor_id", "ETDB_E")
    i_seq = next_numeric_id(conn, "interactions", "interaction_id", "ETDB_I")

    stats = {
        "accepted": 0,
        "new_targets": 0,
        "new_elicitors": 0,
        "rejected_quote": 0,
        "rejected_species": 0,
        "rejected_uniprot": 0,
        "rejected_pubchem": 0,
        "skipped_duplicate": 0,
    }
    rejected_log: list[dict[str, Any]] = []

    print("[2/3] Running anti-hallucination quote check + UniProt/PubChem verification...", flush=True)
    for rec in raw_records:
        pmid = str(rec.get("pmid") or "").strip()
        quote = (rec.get("evidence_quote") or "").strip()
        paper = corpus_by_pmid.get(pmid)
        if not paper or not verify_quote_grounding(quote, paper.get("abstract", "")):
            stats["rejected_quote"] += 1
            rejected_log.append({"reason": "quote_not_grounded", "record": rec})
            continue

        sp_res = resolve_species_taxon(rec.get("species_name"))
        if not sp_res:
            stats["rejected_species"] += 1
            rejected_log.append({"reason": "non_plant_or_unknown_species", "record": rec})
            continue
        species_name, taxon_id = sp_res

        gene = (rec.get("target_gene_symbol") or "").strip()
        pname = (rec.get("target_protein_name") or gene).strip()
        elicitor_name = (rec.get("elicitor_name") or "").strip()
        if not gene or not elicitor_name:
            stats["rejected_uniprot"] += 1
            continue

        # Resolve Target -> existing or UniProt verified
        tid = gene_tax_to_tid.get((gene.upper(), taxon_id))
        if not tid:
            up = client.lookup_uniprot_target(gene, taxon_id, protein_name=pname)
            if not up or not up.get("uniprot_id"):
                stats["rejected_uniprot"] += 1
                rejected_log.append({"reason": "uniprot_unresolved", "record": rec})
                continue
            acc = up["uniprot_id"]
            if acc in uniprot_to_tid:
                tid = uniprot_to_tid[acc]
            else:
                tid = f"ETDB_T{t_seq:04d}"
                t_seq += 1
                # Fetch TAIR/ordered locus gene_id if available from UniProt entry
                gene_id = None
                if taxon_id == 3702:
                    u_full = client._request_json("GET", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
                    for g in (u_full or {}).get("genes") or []:
                        olns = g.get("orderedLocusNames") or []
                        if olns:
                            gene_id = olns[0].get("value")
                            break
                conn.execute(
                    """
                    INSERT INTO targets (
                        target_id, gene_symbol, protein_name, species_name, taxon_id,
                        gene_id, uniprot_id, target_class, subcellular_location, docking_ph,
                        sequence, alphafold_id, structure_source, pocket_source,
                        immune_pathway, growth_defense_tradeoff, enrichment_status, notes
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, 'Other', 'cytoplasm', 7.3, ?, ?, 'AlphaFold', 'Pending', 'Literature_Mined_Immunity', 'Unknown', 'api_verified', ?)
                    """,
                    (
                        tid,
                        gene,
                        pname,
                        species_name,
                        taxon_id,
                        gene_id,
                        acc,
                        up.get("sequence"),
                        up.get("alphafold_id"),
                        f"Mined from PMID:{pmid} and verified via UniProt {acc}.",
                    ),
                )
                uniprot_to_tid[acc] = tid
                gene_tax_to_tid[(gene.upper(), taxon_id)] = tid
                stats["new_targets"] += 1

        # Resolve Elicitor -> existing or PubChem verified
        eid = name_to_eid.get(elicitor_name.lower())
        if not eid:
            pc = client.lookup_pubchem_compound(elicitor_name)
            if not pc or not pc.get("canonical_smiles"):
                stats["rejected_pubchem"] += 1
                rejected_log.append({"reason": "pubchem_unresolved", "record": rec})
                continue
            ikey = pc.get("inchikey")
            if ikey and ikey in inchikey_to_eid:
                eid = inchikey_to_eid[ikey]
            else:
                eid = f"ETDB_E{e_seq:04d}"
                e_seq += 1
                conn.execute(
                    """
                    INSERT INTO elicitors (
                        elicitor_id, name, modality, frac_group, chemical_class,
                        source_type, commercial_status, is_prodrug, active_smiles,
                        canonical_smiles, inchikey, pubchem_cid, molecular_weight,
                        enrichment_status, notes
                    ) VALUES (?, ?, 'Small_Molecule', 'Non-FRAC', 'Literature_Mined_SmallMolecule',
                              'Synthetic_Research_Probe', 'Research_Tool', 0, ?, ?, ?, ?, ?, 'api_verified', ?)
                    """,
                    (
                        eid,
                        elicitor_name,
                        pc["canonical_smiles"],
                        pc["canonical_smiles"],
                        ikey,
                        pc["pubchem_cid"],
                        pc["molecular_weight"],
                        f"Mined from PMID:{pmid} and verified via PubChem CID:{pc['pubchem_cid']}.",
                    ),
                )
                if ikey:
                    inchikey_to_eid[ikey] = eid
                name_to_eid[elicitor_name.lower()] = eid
                stats["new_elicitors"] += 1

        if (tid, eid, pmid) in existing_pairs:
            stats["skipped_duplicate"] += 1
            continue

        itype = rec.get("interaction_type")
        if itype not in VALID_INTERACTION_TYPES:
            itype = "Direct_Binding"
        moa = rec.get("mode_of_action")
        if moa not in VALID_MODES:
            moa = "Unknown"
        tier = rec.get("confidence_tier")
        if tier not in CONFIDENCE_TIERS:
            tier = "Tier2_GeneticBiochemical"
        label = 0 if int(rec.get("activity_label", 1)) == 0 else 1

        m_type = rec.get("metric_type") if rec.get("metric_type") in {"Kd", "Ki", "IC50", "EC50", "DeltaTm", "Binary"} else "Binary"
        m_rel = rec.get("metric_relation") if rec.get("metric_relation") in {"=", "<", "<=", ">", ">=", "~"} else None
        m_val = rec.get("metric_value")
        try:
            m_val = float(m_val) if m_val is not None else None
        except (TypeError, ValueError):
            m_val = None
        m_unit = rec.get("metric_unit") if rec.get("metric_unit") in {"pM", "nM", "uM", "mM", "C", "None"} else None
        p_act = compute_p_activity(m_type, m_val, m_unit)

        year_val = rec.get("year") or paper.get("year")
        year_int = int(year_val) if str(year_val).isdigit() else None

        iid = f"ETDB_I{i_seq:04d}"
        i_seq += 1
        conn.execute(
            """
            INSERT INTO interactions (
                interaction_id, target_id, elicitor_id, interaction_type, mode_of_action,
                activity_label, confidence_tier, assay_type, metric_type, metric_relation,
                metric_value, metric_unit, p_activity, mutagenesis_validated, mutagenesis_notes,
                host_pathogen_system, pmid, doi, publication_year, citation_short,
                evidence_quote, data_source, curation_status
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'PubMed_LLM_Mined', 'auto_mined_unverified')
            """,
            (
                iid,
                tid,
                eid,
                itype,
                moa,
                label,
                tier,
                rec.get("assay_type") or "Literature reported",
                m_type,
                m_rel,
                m_val,
                m_unit,
                p_act,
                1 if rec.get("mutagenesis_notes") else 0,
                rec.get("mutagenesis_notes"),
                rec.get("host_pathogen_system"),
                pmid,
                rec.get("doi") or paper.get("doi"),
                year_int,
                f"PMID:{pmid} ({year_int or 'N/A'})",
                quote,
            ),
        )
        existing_pairs.add((tid, eid, pmid))
        stats["accepted"] += 1
        print(f"  [INGESTED] {iid} | {gene} ({species_name}) <-> {elicitor_name} [{tier}, {m_type}={m_val}{m_unit or ''}] PMID:{pmid}", flush=True)

    conn.commit()

    print("\n[3/3] Re-exporting updated Layer 1 TSV slices...", flush=True)
    processed_dir = ROOT / "data" / "processed"
    for view_name, fname in [
        ("targets", "targets.tsv"),
        ("elicitors", "elicitors.tsv"),
        ("v_ai_core_dataset", "ai_core_dataset.tsv"),
        ("v_docking_gold_candidates", "docking_gold_candidates.tsv"),
    ]:
        export_view_to_tsv(conn, view_name, processed_dir / fname)

    report = {
        "literature_ingestion": stats,
        "db_summary": summarize_db(conn),
    }
    (processed_dir / "pipeline05_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (ROOT / "data" / "raw" / "literature_rejected_audit.json").write_text(
        json.dumps(rejected_log, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 05 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
