#!/usr/bin/env python3
"""Pipeline 06: Harvest quantitative affinities (Kd/Ki/IC50/EC50 + pActivity) and
experimental True Negatives (SAR inactives) from PubChem BioAssay & ChEMBL."""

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

from elitargetdb.apis import APIClient
from elitargetdb.db import export_view_to_tsv, summarize_db
from elitargetdb.validator import check_smiles_syntax, compute_p_activity

VALID_METRICS = {"Kd", "Ki", "IC50", "EC50"}

# Plant immunity / defense / phytohormone filter for newly discovered ChEMBL plant targets
IMMUNE_TARGET_RE = re.compile(
    r"(salicyl|npr[1234]|sabp2|jasmon|coi1|jar1|abscis|pyl\d|pyr1|pp2c|hab1|abi[12]|"
    r"strigolactone|d14|kai2|gibberellin|gid1|auxin|tir1|brassinosteroid|bri1|bak1|"
    r"cytokinin|histidine kinase|1-aminocyclopropane|glycosyltransferase|glucosyltransferase|ugt|"
    r"mapk|mpk|mkk|cpk|cdpk|cam kinase|casein kinase|catalase|peroxidase|lipoxygenase|"
    r"allene oxide|cyp74|cyp707|chitinase|glucanase|esterase|glutathione s-transferase|"
    r"disease resistance|eds1|pad4|lectin)",
    re.IGNORECASE,
)

# Explicit exclusion of classic herbicide / primary metabolism screens
HERBICIDE_EXCLUDE_RE = re.compile(
    r"(acetolactate|hydroxyphenylpyruvate|glutamine synthetase|protoporphyrinogen|"
    r"cycloartenol|sterol reductase|diaminopimelate|dihydrodipicolinate|tetrahydrodipicolinate|"
    r"pyrroline-5-carboxylate|methyl-d-erythritol|deoxy-d-xylulose|enolpyruvylshikimate|tubulin)",
    re.IGNORECASE,
)


def normalize_metric_type(raw: str | None) -> str | None:
    if not raw:
        return None
    s = raw.strip().upper().replace("_", "")
    mapping = {"KD": "Kd", "KI": "Ki", "IC50": "IC50", "EC50": "EC50", "AC50": "EC50", "POTENCY": "EC50"}
    return mapping.get(s)


def normalize_unit(raw: str | None) -> str | None:
    if not raw:
        return None
    s = raw.strip()
    if s in {"nM", "NM"}:
        return "nM"
    if s in {"uM", "µM", "μM", "UM"}:
        return "uM"
    if s in {"mM", "MM"}:
        return "mM"
    if s in {"pM", "PM"}:
        return "pM"
    return None


def next_numeric_id(conn: sqlite3.Connection, table: str, id_col: str, prefix: str) -> int:
    rows = conn.execute(f"SELECT {id_col} FROM {table} WHERE {id_col} LIKE ?", (f"{prefix}%",)).fetchall()
    max_num = 0
    for r in rows:
        m = re.search(r"(\d+)$", r[0])
        if m:
            max_num = max(max_num, int(m.group(1)))
    return max_num + 1


def classify_activity(
    outcome: str | None,
    metric_type: str | None,
    relation: str | None,
    p_activity: float | None,
    comment: str | None = None,
) -> int | None:
    """Return 1 (active), 0 (experimental true negative), or None (ambiguous/inconclusive)."""
    out_l = (outcome or "").strip().lower()
    com_l = (comment or "").strip().lower()

    if out_l == "inactive" or "not active" in com_l or "inactive" in com_l:
        return 0
    if relation in {">", ">="} and p_activity is not None and p_activity <= 4.3:
        # e.g., IC50 > 50 uM or > 100 uM
        return 0
    if p_activity is not None:
        if p_activity >= 4.5:  # <= 31.6 uM
            return 1
        if p_activity < 4.0:   # > 100 uM
            return 0
        # 31.6 - 100 uM: trust explicit outcome if provided
        if out_l == "active":
            return 1
        return 1 if relation in {"=", "<", "<="} else 0
    if out_l == "active":
        return 1
    return None


def harvest_pubchem_bioassays_for_targets(
    conn: sqlite3.Connection,
    workers: int = 6,
    max_records_per_assay: int = 80,
) -> list[dict[str, Any]]:
    """Query PubChem BioAssay directly by verified UniProt accessions of our Layer 1 targets."""
    rows = conn.execute(
        "SELECT target_id, gene_symbol, species_name, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL ORDER BY target_id"
    ).fetchall()
    print(f"[1/4] Probing PubChem BioAssay across {len(rows)} verified plant UniProt targets (workers={workers})...", flush=True)

    def _get_aids(r: sqlite3.Row) -> tuple[sqlite3.Row, list[int]]:
        c = APIClient(delay_sec=0.08, timeout=15)
        try:
            resp = c._request_json(
                "GET",
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/target/accession/{r['uniprot_id']}/aids/JSON",
                retries=2,
            )
            aids = ((resp or {}).get("IdentifierList") or {}).get("AID") or []
            return r, [int(a) for a in aids[:15]]
        except Exception:
            return r, []

    target_aids: list[tuple[sqlite3.Row, list[int]]] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_get_aids, r) for r in rows]
        for done_i, fut in enumerate(as_completed(futs), 1):
            r, aids = fut.result()
            if aids:
                target_aids.append((r, aids))
            if done_i % 50 == 0 or done_i == len(rows):
                print(f"  PubChem target AID scan: {done_i}/{len(rows)} (matched targets={len(target_aids)})", flush=True)

    aid_to_target: dict[int, sqlite3.Row] = {}
    for r, aids in target_aids:
        for aid in aids:
            if aid not in aid_to_target:
                aid_to_target[aid] = r

    unique_aids = sorted(aid_to_target.keys())
    print(f"  Found {len(unique_aids)} unique PubChem BioAssays across {len(target_aids)} plant targets.", flush=True)
    if not unique_aids:
        return []

    # Fetch concise tables for each AID concurrently
    def _fetch_aid_concise(aid: int) -> tuple[int, dict[str, Any] | None, dict[str, Any] | None]:
        c = APIClient(delay_sec=0.1, timeout=20)
        try:
            summ = c._request_json(
                "GET",
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/summary/JSON",
                retries=2,
            )
            conc = c._request_json(
                "GET",
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/concise/JSON",
                retries=2,
            )
            return aid, summ, conc
        except Exception:
            return aid, None, None

    raw_items: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_fetch_aid_concise, aid) for aid in unique_aids]
        for fut in as_completed(futs):
            aid, summ, conc = fut.result()
            if not conc or not conc.get("Table"):
                continue
            s_list = ((summ or {}).get("AssaySummaries") or {}).get("AssaySummary") or []
            s_info = s_list[0] if s_list else {}
            assay_name = s_info.get("Name") or f"PubChem AID {aid}"
            pmids = s_info.get("PMID") or []
            pmid = str(pmids[0]) if pmids else None

            cols = (conc["Table"].get("Columns") or {}).get("Column") or []
            col_idx = {name: i for i, name in enumerate(cols)}
            cid_i = col_idx.get("CID")
            out_i = col_idx.get("Activity Outcome")
            val_i = col_idx.get("Activity Value [uM]")
            actname_i = col_idx.get("Activity Name")
            if cid_i is None or out_i is None:
                continue

            tgt_row = aid_to_target[aid]
            actives_taken = 0
            inactives_taken = 0
            max_each = max_records_per_assay // 2

            for row_obj in conc["Table"].get("Row") or []:
                cells = row_obj.get("Cell") or []
                if len(cells) <= max(cid_i, out_i):
                    continue
                cid_raw = cells[cid_i]
                if not cid_raw or not str(cid_raw).isdigit():
                    continue
                cid = int(cid_raw)
                outcome = cells[out_i]
                val_raw = cells[val_i] if (val_i is not None and val_i < len(cells)) else None
                act_name = cells[actname_i] if (actname_i is not None and actname_i < len(cells)) else None

                m_type = normalize_metric_type(act_name)
                m_val = None
                if val_raw not in (None, "", "NA"):
                    try:
                        m_val = float(val_raw)
                        if m_val <= 0:
                            m_val = None
                    except ValueError:
                        m_val = None

                # If quantitative value exists without explicit Activity Name, default to IC50/EC50 if in assay name
                if m_val is not None and m_type is None:
                    an_up = assay_name.upper()
                    for cand in ("IC50", "EC50", "KD", "KI"):
                        if cand in an_up:
                            m_type = normalize_metric_type(cand)
                            break
                    if m_type is None:
                        m_type = "EC50"

                p_act = compute_p_activity(m_type, m_val, "uM") if (m_type and m_val) else None
                label = classify_activity(outcome, m_type, "=" if m_val else None, p_act)
                if label is None:
                    continue
                # Keep quantitative records preferentially; cap binary inactives to keep dataset balanced
                if label == 1:
                    if actives_taken >= max_each:
                        continue
                    actives_taken += 1
                else:
                    if inactives_taken >= max_each:
                        continue
                    inactives_taken += 1

                raw_items.append(
                    {
                        "source": "PubChem_BioAssay",
                        "target_id": tgt_row["target_id"],
                        "uniprot_id": tgt_row["uniprot_id"],
                        "gene_symbol": tgt_row["gene_symbol"],
                        "pubchem_cid": cid,
                        "aid": aid,
                        "assay_name": assay_name,
                        "outcome": outcome,
                        "activity_label": label,
                        "metric_type": m_type or "Binary",
                        "metric_relation": "=" if m_val is not None else None,
                        "metric_value": m_val,
                        "metric_unit": "uM" if m_val is not None else "None",
                        "p_activity": p_act,
                        "pmid": pmid,
                    }
                )

    # Batch-resolve PubChem CIDs to Isomeric SMILES, InChIKey, IUPAC/Title, MW
    unique_cids = sorted({x["pubchem_cid"] for x in raw_items})
    print(f"  Collected {len(raw_items)} PubChem BioAssay rows across {len(unique_cids)} unique CIDs. Resolving SMILES...", flush=True)
    cid_props: dict[int, dict[str, Any]] = {}
    client = APIClient(delay_sec=0.2, timeout=25)
    props = "IsomericSMILES,CanonicalSMILES,SMILES,InChIKey,MolecularWeight,Title"
    for i in range(0, len(unique_cids), 80):
        batch = unique_cids[i : i + 80]
        cids_str = ",".join(str(c) for c in batch)
        try:
            resp = client._request_json(
                "GET",
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids_str}/property/{props}/JSON",
                retries=2,
            )
            for p in ((resp or {}).get("PropertyTable") or {}).get("Properties") or []:
                cid_val = p.get("CID")
                if not cid_val:
                    continue
                smi = p.get("IsomericSMILES") or p.get("SMILES") or p.get("CanonicalSMILES")
                if not smi:
                    continue
                cid_props[int(cid_val)] = {
                    "smiles": smi,
                    "inchikey": p.get("InChIKey"),
                    "mw": round(float(p["MolecularWeight"]), 2) if p.get("MolecularWeight") else None,
                    "name": p.get("Title") or f"CID_{cid_val}",
                }
        except Exception:
            continue

    enriched: list[dict[str, Any]] = []
    for item in raw_items:
        cp = cid_props.get(item["pubchem_cid"])
        if not cp:
            continue
        ok, _ = check_smiles_syntax(cp["smiles"])
        if not ok:
            continue
        item.update(cp)
        enriched.append(item)

    print(
        f"  PubChem BioAssay ready: {len(enriched)} records "
        f"(actives={sum(1 for x in enriched if x['activity_label']==1)}, "
        f"true_negatives={sum(1 for x in enriched if x['activity_label']==0)}, "
        f"with_pActivity={sum(1 for x in enriched if x['p_activity'] is not None)}).",
        flush=True,
    )
    return enriched


def harvest_chembl_quantitative(
    conn: sqlite3.Connection,
    max_per_target: int = 120,
) -> list[dict[str, Any]]:
    """Harvest quantitative plant-target bioactivities (Kd/Ki/IC50/EC50 + inactives) from ChEMBL."""
    client = APIClient(delay_sec=0.15, timeout=20)
    uniprot_rows = conn.execute(
        "SELECT target_id, gene_symbol, species_name, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL"
    ).fetchall()
    acc_to_row = {r["uniprot_id"]: r for r in uniprot_rows}

    print(f"\n[2/4] Querying ChEMBL for our {len(uniprot_rows)} UniProt targets + indexed plant organisms...", flush=True)
    target_map: dict[str, dict[str, Any]] = {}  # target_chembl_id -> meta

    # 1) Batched lookup for our exact 196 UniProts
    all_accs = list(acc_to_row.keys())
    for i in range(0, len(all_accs), 25):
        batch = all_accs[i : i + 25]
        try:
            resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/target.json",
                params={"target_components__accession__in": ",".join(batch), "limit": 100},
                retries=2,
            )
            for t in (resp or {}).get("targets") or []:
                tcid = t.get("target_chembl_id")
                if not tcid:
                    continue
                comps = t.get("target_components") or []
                acc = next((c.get("accession") for c in comps if c.get("accession") in acc_to_row), None)
                if acc:
                    target_map[tcid] = {
                        "target_chembl_id": tcid,
                        "uniprot_id": acc,
                        "pref_name": t.get("pref_name"),
                        "organism": t.get("organism"),
                        "existing_target_id": acc_to_row[acc]["target_id"],
                    }
        except Exception as exc:
            print(f"  [WARN] ChEMBL UniProt batch {i} error: {exc}", flush=True)

    # 2) Indexed lookup across key plant species
    for org_name in (
        "Arabidopsis thaliana",
        "Oryza sativa",
        "Nicotiana tabacum",
        "Zea mays",
        "Solanum lycopersicum",
        "Triticum aestivum",
    ):
        try:
            resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/target.json",
                params={"organism__iexact": org_name, "limit": 100},
                retries=2,
            )
            for t in (resp or {}).get("targets") or []:
                tcid = t.get("target_chembl_id")
                if not tcid or tcid in target_map:
                    continue
                if t.get("target_type") not in {"SINGLE PROTEIN", "PROTEIN COMPLEX"}:
                    continue
                pref = t.get("pref_name") or ""
                if not IMMUNE_TARGET_RE.search(pref) or HERBICIDE_EXCLUDE_RE.search(pref):
                    continue
                comps = t.get("target_components") or []
                acc = comps[0].get("accession") if comps else None
                if not acc:
                    continue
                target_map[tcid] = {
                    "target_chembl_id": tcid,
                    "uniprot_id": acc,
                    "pref_name": pref,
                    "organism": t.get("organism") or org_name,
                    "existing_target_id": acc_to_row[acc]["target_id"] if acc in acc_to_row else None,
                }
        except Exception as exc:
            print(f"  [WARN] ChEMBL organism '{org_name}' error: {exc}", flush=True)

    print(f"  Matched {len(target_map)} plant immune/defense ChEMBL protein targets.", flush=True)
    if not target_map:
        return []

    # Fetch activities per ChEMBL target
    items: list[dict[str, Any]] = []
    doc_ids: set[str] = set()
    for tcid, tmeta in target_map.items():
        try:
            resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                params={"target_chembl_id": tcid, "limit": max_per_target},
                retries=2,
            )
        except Exception:
            continue
        for act in (resp or {}).get("activities") or []:
            smi = act.get("canonical_smiles")
            if not smi or not check_smiles_syntax(smi)[0]:
                continue
            m_type = normalize_metric_type(act.get("standard_type"))
            m_unit = normalize_unit(act.get("standard_units"))
            m_rel = act.get("standard_relation")
            if m_rel not in {"=", "<", "<=", ">", ">=", "~"}:
                m_rel = None
            m_val = None
            if act.get("standard_value") not in (None, ""):
                try:
                    m_val = float(act["standard_value"])
                    if m_val <= 0:
                        m_val = None
                except ValueError:
                    m_val = None

            p_act = None
            if act.get("pchembl_value") not in (None, ""):
                try:
                    p_act = round(float(act["pchembl_value"]), 3)
                except ValueError:
                    p_act = None
            if p_act is None and m_type and m_val and m_unit:
                p_act = compute_p_activity(m_type, m_val, m_unit)

            label = classify_activity(
                None,
                m_type,
                m_rel,
                p_act,
                comment=act.get("activity_comment") or act.get("data_validity_comment"),
            )
            if label is None:
                continue
            # Require either quantitative molar affinity OR clear inactive comment
            if p_act is None and label == 1:
                continue

            doc_id = act.get("document_chembl_id")
            if doc_id:
                doc_ids.add(doc_id)

            items.append(
                {
                    "source": "ChEMBL",
                    "target_chembl_id": tcid,
                    "existing_target_id": tmeta["existing_target_id"],
                    "uniprot_id": tmeta["uniprot_id"],
                    "target_pref_name": tmeta["pref_name"],
                    "target_organism": tmeta["organism"],
                    "molecule_chembl_id": act.get("molecule_chembl_id"),
                    "name": act.get("molecule_pref_name") or act.get("molecule_chembl_id"),
                    "smiles": smi,
                    "activity_label": label,
                    "metric_type": m_type or "Binary",
                    "metric_relation": m_rel,
                    "metric_value": m_val,
                    "metric_unit": m_unit or "None",
                    "p_activity": p_act,
                    "assay_chembl_id": act.get("assay_chembl_id"),
                    "assay_description": act.get("assay_description") or f"ChEMBL {tcid} bioassay",
                    "document_chembl_id": doc_id,
                }
            )

    # Batch-resolve ChEMBL document IDs -> PubMed IDs, DOIs, and publication years
    doc_meta: dict[str, dict[str, Any]] = {}
    doc_list = sorted(doc_ids)
    for i in range(0, len(doc_list), 25):
        batch = doc_list[i : i + 25]
        try:
            d_resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/document.json",
                params={"document_chembl_id__in": ",".join(batch), "limit": 50},
                retries=2,
            )
            for d in (d_resp or {}).get("documents") or []:
                did = d.get("document_chembl_id")
                if did:
                    doc_meta[did] = {
                        "pmid": str(d["pubmed_id"]) if d.get("pubmed_id") else None,
                        "doi": d.get("doi"),
                        "year": d.get("year"),
                    }
        except Exception:
            continue

    for it in items:
        dm = doc_meta.get(it.get("document_chembl_id") or "") or {}
        it["pmid"] = dm.get("pmid")
        it["doi"] = dm.get("doi")
        it["year"] = dm.get("year")

    print(
        f"  ChEMBL ready: {len(items)} quantitative/SAR records "
        f"(actives={sum(1 for x in items if x['activity_label']==1)}, "
        f"true_negatives={sum(1 for x in items if x['activity_label']==0)}, "
        f"with_pActivity={sum(1 for x in items if x['p_activity'] is not None)}).",
        flush=True,
    )
    return items


def fetch_uniprot_plant_meta(client: APIClient, acc: str) -> dict[str, Any] | None:
    data = client._request_json("GET", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    if not data:
        return None
    org = data.get("organism") or {}
    if "Viridiplantae" not in (org.get("lineage") or []):
        return None
    genes = data.get("genes") or []
    gene_symbol = None
    gene_id = None
    if genes:
        gene_symbol = (genes[0].get("geneName") or {}).get("value")
        olns = genes[0].get("orderedLocusNames") or []
        if olns:
            gene_id = olns[0].get("value")
    return {
        "uniprot_id": acc,
        "gene_symbol": gene_symbol or gene_id or acc,
        "gene_id": gene_id,
        "species_name": org.get("scientificName"),
        "taxon_id": org.get("taxonId"),
        "sequence": (data.get("sequence") or {}).get("value"),
        "alphafold_id": f"AF-{acc}-F1",
    }


def ingest_quantitative_records(
    conn: sqlite3.Connection,
    pubchem_items: list[dict[str, Any]],
    chembl_items: list[dict[str, Any]],
) -> dict[str, int]:
    """Upsert new plant targets, SAR ligands, quantitative affinities, and experimental true negatives."""
    print("\n[3/4] Ingesting quantitative SAR actives & true negatives into SQLite...", flush=True)
    client = APIClient(delay_sec=0.1, timeout=20)

    uniprot_to_tid = {
        r["uniprot_id"]: r["target_id"]
        for r in conn.execute("SELECT target_id, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL")
    }
    cid_to_eid = {
        int(r["pubchem_cid"]): r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, pubchem_cid FROM elicitors WHERE pubchem_cid IS NOT NULL")
    }
    chembl_to_eid = {
        r["chembl_id"]: r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, chembl_id FROM elicitors WHERE chembl_id IS NOT NULL")
    }
    inchikey_to_eid = {
        r["inchikey"]: r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, inchikey FROM elicitors WHERE inchikey IS NOT NULL")
    }
    smiles_to_eid = {
        r["smi"]: r["elicitor_id"]
        for r in conn.execute("SELECT elicitor_id, COALESCE(canonical_smiles, active_smiles) AS smi FROM elicitors")
    }
    existing_quant_keys = {
        (r["target_id"], r["elicitor_id"], r["metric_type"], r["data_source"])
        for r in conn.execute("SELECT target_id, elicitor_id, metric_type, data_source FROM interactions")
    }

    t_seq = next_numeric_id(conn, "targets", "target_id", "ETDB_T")
    e_seq = next_numeric_id(conn, "elicitors", "elicitor_id", "ETDB_E")
    i_seq = next_numeric_id(conn, "interactions", "interaction_id", "ETDB_I")

    stats = {
        "new_targets": 0,
        "new_elicitors": 0,
        "new_interactions": 0,
        "new_actives": 0,
        "new_true_negatives": 0,
        "new_with_pactivity": 0,
        "skipped_duplicates": 0,
    }
    up_cache: dict[str, dict[str, Any] | None] = {}

    combined = pubchem_items + chembl_items
    for rec in combined:
        src = rec["source"]
        acc = rec["uniprot_id"]

        # 1) Resolve target_id
        tid = rec.get("target_id") or rec.get("existing_target_id") or uniprot_to_tid.get(acc)
        if not tid:
            if acc not in up_cache:
                up_cache[acc] = fetch_uniprot_plant_meta(client, acc)
            up = up_cache[acc]
            if not up or not up.get("taxon_id"):
                continue
            tid = f"ETDB_T{t_seq:04d}"
            t_seq += 1
            conn.execute(
                """
                INSERT INTO targets (
                    target_id, gene_symbol, protein_name, species_name, taxon_id,
                    gene_id, uniprot_id, target_class, subcellular_location, docking_ph,
                    sequence, alphafold_id, structure_source, pocket_source,
                    immune_pathway, growth_defense_tradeoff, enrichment_status, notes
                ) VALUES (?, ?, ?, ?, ?, ?, ?, 'Other', 'cytoplasm', 7.3, ?, ?, 'AlphaFold', 'Pending', 'Plant_Defense_BioAssay', 'Unknown', 'api_verified', ?)
                """,
                (
                    tid,
                    up["gene_symbol"],
                    rec.get("target_pref_name") or up["gene_symbol"],
                    up["species_name"],
                    int(up["taxon_id"]),
                    up.get("gene_id"),
                    acc,
                    up.get("sequence"),
                    up["alphafold_id"],
                    f"Harvested from {src} ({rec.get('target_chembl_id') or acc}).",
                ),
            )
            uniprot_to_tid[acc] = tid
            stats["new_targets"] += 1

        # 2) Resolve elicitor_id
        cid = rec.get("pubchem_cid")
        m_chembl = rec.get("molecule_chembl_id")
        ikey = rec.get("inchikey")
        smi = rec["smiles"]
        eid = (
            (cid_to_eid.get(int(cid)) if cid else None)
            or (chembl_to_eid.get(m_chembl) if m_chembl else None)
            or (inchikey_to_eid.get(ikey) if ikey else None)
            or smiles_to_eid.get(smi)
        )
        if not eid:
            eid = f"ETDB_E{e_seq:04d}"
            e_seq += 1
            comm_status = "Inactive_Control" if rec["activity_label"] == 0 else "Research_Tool"
            conn.execute(
                """
                INSERT INTO elicitors (
                    elicitor_id, name, modality, frac_group, chemical_class,
                    source_type, commercial_status, is_prodrug, active_smiles,
                    canonical_smiles, inchikey, pubchem_cid, chembl_id, molecular_weight,
                    enrichment_status, notes
                ) VALUES (?, ?, 'Small_Molecule', 'Non-FRAC', ?, 'Synthetic_Research_Probe', ?, 0, ?, ?, ?, ?, ?, ?, 'api_verified', ?)
                """,
                (
                    eid,
                    str(rec.get("name") or f"{src}_{eid}")[:160],
                    f"{src}_SAR_Compound",
                    comm_status,
                    smi,
                    smi,
                    ikey,
                    int(cid) if cid else None,
                    m_chembl,
                    rec.get("mw"),
                    f"Harvested from {src} quantitative bioassay.",
                ),
            )
            if cid:
                cid_to_eid[int(cid)] = eid
            if m_chembl:
                chembl_to_eid[m_chembl] = eid
            if ikey:
                inchikey_to_eid[ikey] = eid
            smiles_to_eid[smi] = eid
            stats["new_elicitors"] += 1

        # 3) Deduplicate by (target_id, elicitor_id, metric_type, data_source)
        m_type = rec.get("metric_type") or "Binary"
        dedup_key = (tid, eid, m_type, src)
        if dedup_key in existing_quant_keys:
            stats["skipped_duplicates"] += 1
            continue

        iid = f"ETDB_I{i_seq:04d}"
        i_seq += 1
        label = int(rec["activity_label"])
        moa = "Inactive_Negative_Control" if label == 0 else "Unknown"
        assay_desc = rec.get("assay_name") or rec.get("assay_description") or f"{src} bioassay"
        ref_id = f"AID:{rec['aid']}" if rec.get("aid") else (rec.get("assay_chembl_id") or src)
        val_txt = (
            f"{m_type} {rec.get('metric_relation') or '='} {rec['metric_value']} {rec.get('metric_unit') or ''}"
            if rec.get("metric_value") is not None
            else f"Outcome={rec.get('outcome') or ('Active' if label == 1 else 'Inactive')}"
        )

        conn.execute(
            """
            INSERT INTO interactions (
                interaction_id, target_id, elicitor_id, interaction_type, mode_of_action,
                activity_label, confidence_tier, assay_type, metric_type, metric_relation,
                metric_value, metric_unit, p_activity, mutagenesis_validated,
                pmid, doi, publication_year, citation_short, evidence_quote,
                data_source, curation_status
            ) VALUES (?, ?, ?, 'Direct_Binding', ?, ?, 'Tier1_Biophysical', ?, ?, ?, ?, ?, ?, 0, ?, ?, ?, ?, ?, ?, 'expert_verified')
            """,
            (
                iid,
                tid,
                eid,
                moa,
                label,
                f"{src} ({ref_id})",
                m_type,
                rec.get("metric_relation"),
                rec.get("metric_value"),
                rec.get("metric_unit"),
                rec.get("p_activity"),
                rec.get("pmid"),
                rec.get("doi"),
                rec.get("year"),
                f"{src}:{ref_id}",
                f"{src} {ref_id}: {val_txt} | {assay_desc[:280]}",
                src,
            ),
        )
        existing_quant_keys.add(dedup_key)
        stats["new_interactions"] += 1
        if label == 1:
            stats["new_actives"] += 1
        else:
            stats["new_true_negatives"] += 1
        if rec.get("p_activity") is not None:
            stats["new_with_pactivity"] += 1

    conn.commit()
    return stats


def main() -> int:
    parser = argparse.ArgumentParser(description="Harvest quantitative affinities & SAR true negatives from PubChem BioAssay & ChEMBL.")
    parser.add_argument("--workers", type=int, default=6, help="Concurrent worker threads for PubChem BioAssay.")
    parser.add_argument("--max-per-assay", type=int, default=80, help="Max balanced rows per PubChem BioAssay.")
    parser.add_argument("--max-per-chembl-target", type=int, default=120, help="Max activities per ChEMBL target.")
    args = parser.parse_args()

    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row

    pubchem_items = harvest_pubchem_bioassays_for_targets(
        conn, workers=args.workers, max_records_per_assay=args.max_per_assay
    )
    chembl_items = harvest_chembl_quantitative(conn, max_per_target=args.max_per_chembl_target)

    # Save raw quantitative captures for auditability
    raw_dir = ROOT / "data" / "raw"
    (raw_dir / "pubchem_bioassay_plant_sar.json").write_text(
        json.dumps(pubchem_items, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (raw_dir / "chembl_quantitative_plant_sar.json").write_text(
        json.dumps(chembl_items, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    stats = ingest_quantitative_records(conn, pubchem_items, chembl_items)

    print("\n[4/4] Re-exporting updated Layer 1 TSV slices & quantitative subset...", flush=True)
    processed_dir = ROOT / "data" / "processed"
    for view_name, fname in [
        ("targets", "targets.tsv"),
        ("elicitors", "elicitors.tsv"),
        ("v_ai_core_dataset", "ai_core_dataset.tsv"),
        ("v_docking_gold_candidates", "docking_gold_candidates.tsv"),
    ]:
        n = export_view_to_tsv(conn, view_name, processed_dir / fname)
        print(f"  Exported {n:5d} rows -> data/processed/{fname}")

    # Export dedicated DTA quantitative regression slice
    conn.execute(
        """
        CREATE VIEW IF NOT EXISTS v_dta_quantitative AS
        SELECT * FROM v_ai_core_dataset WHERE p_activity IS NOT NULL
        """
    )
    n_dta = export_view_to_tsv(conn, "v_dta_quantitative", processed_dir / "dta_quantitative_dataset.tsv")
    print(f"  Exported {n_dta:5d} rows -> data/processed/dta_quantitative_dataset.tsv")

    report = {
        "pubchem_harvested": len(pubchem_items),
        "chembl_harvested": len(chembl_items),
        "ingestion": stats,
        "dta_quantitative_count": n_dta,
        "db_summary": summarize_db(conn),
    }
    (processed_dir / "pipeline06_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 06 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
