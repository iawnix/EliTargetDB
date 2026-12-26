#!/usr/bin/env python3
"""Helper 11a: Fetch and cache live API metadata for EliTargetDB v1.2 curation.

Caches all remote lookups into `data/raw/api_cache/v1_2_enrichment_cache.json` so
`pipelines/11_curate_v1_2.py` can execute 100% offline and deterministically.

Fetches:
  1. PubMed verification of all 34 PubMed_LLM_Mined PMIDs.
  2. PubMed PMID/DOI/year resolution for missing Curated_Seed & new v1.2 landmark papers.
  3. RCSB PDB primary citation (PMID/DOI/year) for PDB interactions lacking citations.
  4. PubChem CAS numbers for all existing Layer 1 elicitors (concurrent, polite throttling).
  5. PubChem properties + CAS for new v1.2 curated landmark elicitors.
  6. UniProtKB full annotations + sequences for new v1.2 curated landmark targets.
"""

from __future__ import annotations

import json
import re
import sqlite3
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "processed" / "elitargetdb.sqlite"
CACHE_PATH = ROOT / "data" / "raw" / "api_cache" / "v1_2_enrichment_cache.json"

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "EliTargetDB/1.2 (academic plant immunity database)"})


def get_json(url: str, params: dict[str, Any] | None = None, timeout: int = 20, retries: int = 2) -> Any:
    for attempt in range(retries + 1):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.0 * (attempt + 1))
                continue
            return None
        except Exception:
            time.sleep(0.8 * (attempt + 1))
    return None


def fetch_pubmed_summary_batch(pmids: list[str]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    unique = sorted({str(p).strip() for p in pmids if p})
    for i in range(0, len(unique), 40):
        chunk = unique[i : i + 40]
        data = get_json(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={"db": "pubmed", "id": ",".join(chunk), "retmode": "json"},
        )
        res = (data or {}).get("result") or {}
        for pmid in chunk:
            doc = res.get(pmid)
            if not isinstance(doc, dict) or doc.get("error"):
                out[pmid] = {"valid": False}
                continue
            doi = None
            for aid in doc.get("articleids") or []:
                if aid.get("idtype") == "doi":
                    doi = aid.get("value")
                    break
            pubdate = str(doc.get("pubdate") or "")
            m_yr = re.search(r"(19|20)\d{2}", pubdate)
            out[pmid] = {
                "valid": True,
                "title": doc.get("title"),
                "journal": doc.get("source"),
                "year": int(m_yr.group(0)) if m_yr else None,
                "doi": doi,
                "first_author": (doc.get("authors") or [{}])[0].get("name"),
            }
        time.sleep(0.35)
    return out


def search_pubmed_single(query: str) -> dict[str, Any] | None:
    es = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": query, "retmax": 3, "retmode": "json"},
    )
    ids = ((es or {}).get("esearchresult") or {}).get("idlist") or []
    time.sleep(0.35)
    if not ids:
        return None
    pmid = str(ids[0])
    summ = fetch_pubmed_summary_batch([pmid]).get(pmid)
    if summ and summ.get("valid"):
        summ["pmid"] = pmid
        return summ
    return None


def fetch_rcsb_citation(pdb_id: str) -> dict[str, Any]:
    data = get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id.upper()}")
    if not data:
        return {}
    cit = data.get("rcsb_primary_citation") or {}
    acc = data.get("rcsb_accession_info") or {}
    dep_date = str(acc.get("initial_release_date") or acc.get("deposit_date") or "")
    m_yr = re.search(r"(19|20)\d{2}", dep_date)
    return {
        "pmid": str(cit["pdbx_database_id_pub_med"]) if cit.get("pdbx_database_id_pub_med") else None,
        "doi": cit.get("pdbx_database_id_doi"),
        "year": cit.get("year") or (int(m_yr.group(0)) if m_yr else None),
        "title": cit.get("title"),
        "journal": cit.get("journal_abbrev"),
    }


def fetch_pubchem_cas_for_cid(cid: int) -> tuple[int, str | None, list[str]]:
    data = get_json(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON", timeout=15)
    info = ((data or {}).get("InformationList") or {}).get("Information") or []
    syns = (info[0].get("Synonym") or []) if info else []
    cas = None
    for s in syns:
        s_str = str(s).strip()
        if CAS_RE.match(s_str):
            cas = s_str
            break
    # Keep top 8 clean short synonyms
    clean_syns = [s for s in syns[:30] if len(s) <= 60 and not s.startswith(("SCHEMBL", "DTXSID", "AKOS", "ZINC", "MFCD"))][:8]
    return cid, cas, clean_syns


def fetch_pubchem_by_name(name: str) -> dict[str, Any] | None:
    props_list = "CanonicalSMILES,IsomericSMILES,ConnectivitySMILES,SMILES,InChIKey,MolecularFormula,MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,TPSA,RotatableBondCount,IUPACName"
    data = get_json(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{requests.utils.quote(name)}/property/{props_list}/JSON",
        timeout=20,
    )
    rows = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
    if not rows:
        return None
    p = rows[0]
    cid = int(p["CID"])
    _, cas, syns = fetch_pubchem_cas_for_cid(cid)
    return {
        "cid": cid,
        "smiles": p.get("IsomericSMILES") or p.get("SMILES") or p.get("CanonicalSMILES") or p.get("ConnectivitySMILES"),
        "inchikey": p.get("InChIKey"),
        "molecular_formula": p.get("MolecularFormula"),
        "molecular_weight": float(p["MolecularWeight"]) if p.get("MolecularWeight") is not None else None,
        "xlogp": float(p["XLogP"]) if p.get("XLogP") is not None else None,
        "hbd": int(p["HBondDonorCount"]) if p.get("HBondDonorCount") is not None else None,
        "hba": int(p["HBondAcceptorCount"]) if p.get("HBondAcceptorCount") is not None else None,
        "tpsa": float(p["TPSA"]) if p.get("TPSA") is not None else None,
        "rotatable_bonds": int(p["RotatableBondCount"]) if p.get("RotatableBondCount") is not None else None,
        "iupac_name": (p.get("IUPACName") or "")[:280] or None,
        "cas_number": cas,
        "synonyms": syns,
    }


def fetch_uniprot_entry(acc: str) -> dict[str, Any] | None:
    data = get_json(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20)
    if not data or not data.get("sequence"):
        return None
    genes = data.get("genes") or []
    gene_symbol = (genes[0].get("geneName") or {}).get("value") if genes else acc
    gene_id = None
    pfams, iprs, go_bp, go_mf, pdbs = [], [], [], [], []
    af_id = None
    for xref in data.get("uniProtKBCrossReferences") or []:
        db = xref.get("database")
        xid = xref.get("id")
        if db == "Pfam" and xid:
            pfams.append(xid)
        elif db == "InterPro" and xid:
            iprs.append(xid)
        elif db == "PDB" and xid:
            pdbs.append(xid)
        elif db == "AlphaFoldDB" and xid:
            af_id = f"AF-{xid}-F1"
        elif db in ("TAIR", "EnsemblPlants") and xid and not gene_id:
            gene_id = xid
        elif db == "GO" and xid:
            term = ""
            for pr in xref.get("properties") or []:
                if pr.get("key") == "GoTerm":
                    term = pr.get("value") or ""
            if term.startswith("P:"):
                go_bp.append(f"{xid}:{term[2:]}")
            elif term.startswith("F:"):
                go_mf.append(f"{xid}:{term[2:]}")
    rec_name = ((data.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName", {}).get("value")
    if not rec_name:
        subs = (data.get("proteinDescription") or {}).get("submissionNames") or []
        rec_name = (subs[0].get("fullName") or {}).get("value") if subs else acc
    org = data.get("organism") or {}
    kws = [k.get("name") for k in (data.get("keywords") or []) if k.get("name")]
    return {
        "uniprot_id": data.get("primaryAccession") or acc,
        "gene_symbol": gene_symbol,
        "gene_id": gene_id,
        "protein_name": rec_name,
        "species_name": org.get("scientificName"),
        "taxon_id": org.get("taxonId"),
        "sequence": data["sequence"].get("value"),
        "pfam_domains": ";".join(sorted(set(pfams))) or None,
        "interpro_domains": ";".join(sorted(set(iprs))) or None,
        "go_biological_process": ";".join(go_bp[:12]) or None,
        "go_molecular_function": ";".join(go_mf[:12]) or None,
        "keywords": ";".join(kws[:15]) or None,
        "pdb_ids": pdbs[:5],
        "alphafold_id": af_id or f"AF-{acc}-F1",
    }


def main() -> int:
    conn = sqlite3.connect(str(DB_PATH))
    conn.row_factory = sqlite3.Row

    cache: dict[str, Any] = {}
    if CACHE_PATH.exists():
        cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))

    # 1. Verify all 34 PubMed_LLM_Mined PMIDs
    print("[1/6] Verifying all PubMed_LLM_Mined PMIDs...", flush=True)
    llm_pmids = [
        r[0]
        for r in conn.execute("SELECT DISTINCT pmid FROM interactions WHERE data_source='PubMed_LLM_Mined' AND pmid IS NOT NULL")
    ]
    cache["llm_pmid_verification"] = fetch_pubmed_summary_batch(llm_pmids)
    invalid_llm = [p for p, v in cache["llm_pmid_verification"].items() if not v.get("valid")]
    print(f"  Verified {len(llm_pmids)} LLM PMIDs; invalid={invalid_llm}", flush=True)

    # 2. Resolve missing Curated_Seed & new v1.2 landmark paper PMIDs
    print("[2/6] Resolving missing Curated_Seed & new landmark paper PMIDs...", flush=True)
    paper_queries = {
        # Missing Curated_Seed papers
        "seed_lecrk_i8": "LecRK-I.8[Title/Abstract] AND NAD[Title/Abstract] AND Wang[Author] AND 2017[dp]",
        "seed_fmo1": "Flavin-Dependent Monooxygenase 1[Title/Abstract] AND N-hydroxypipecolic[Title/Abstract] AND Hartmann[Author] AND 2018[dp]",
        "seed_cat2": "CAT2[Title/Abstract] AND salicylic acid[Title/Abstract] AND Yuan[Author] AND 2017[dp]",
        "seed_osnpr1_tiadinil": "tiadinil[Title/Abstract] AND Yasuda[Author] AND 2006[dp]",
        # New landmark plant immune elicitor–target papers
        "imprimatin_a_b": "Imprimatins[Title/Abstract] AND UGT74F1[Title/Abstract] AND Noutoshi[Author]",
        "imprimatin_c": "Imprimatin C[Title/Abstract] AND Noutoshi[Author]",
        "lore_3oh_c10": "3-hydroxydecanoic acid[Title/Abstract] AND LORE[Title/Abstract] AND 2019[dp]",
        "cerk1_chitin_crystal": "CERK1[Title/Abstract] AND chitin[Title/Abstract] AND Liu[Author] AND 2012[dp] AND Science[Journal]",
        "cebip_chitin_crystal": "CEBiP[Title/Abstract] AND chitin[Title/Abstract] AND Liu[Author] AND 2016[dp]",
        "glr33_glutamate_crystal": "GLR3.3[Title/Abstract] AND glutamate[Title/Abstract] AND Alfieri[Author] AND 2020[dp]",
        "dca_npr1": "3,5-dichloroanthranilic acid[Title/Abstract] AND NPR1[Title/Abstract] AND Knoth[Author]",
        "aza_azi1": "Azelaic acid[Title/Abstract] AND AZI1[Title/Abstract] AND Jung[Author] AND 2009[dp]",
        "g3p_dir1": "Glycerol-3-phosphate[Title/Abstract] AND DIR1[Title/Abstract] AND Chanda[Author] AND 2011[dp]",
        "rbh_ibi1": "beta-homoserine[Title/Abstract] AND priming[Title/Abstract] AND Buswell[Author] AND 2018[dp]",
        "sabp3_sa": "SABP3[Title/Abstract] AND carbonic anhydrase[Title/Abstract] AND Slaymaker[Author] AND 2002[dp]",
        "pmtr1_melatonin": "PMTR1[Title/Abstract] AND melatonin[Title/Abstract] AND Wei[Author] AND 2018[dp]",
        "dichlobentiazox_rice": "dichlobentiazox[Title/Abstract] AND rice[Title/Abstract]",
        "sulfamethoxazole_folb": "sulfamethoxazole[Title/Abstract] AND plant immunity[Title/Abstract] AND Schreiber[Author]",
        "validamycin_trehalase": "validamycin[Title/Abstract] AND trehalase[Title/Abstract] AND Arabidopsis[Title/Abstract]",
        "cerk1_oscerk1_lps_chitin": "OsCERK1[Title/Abstract] AND chitin[Title/Abstract] AND Shimizu[Author] AND 2010[dp]",
    }
    paper_res: dict[str, Any] = cache.get("landmark_papers", {})
    for key, q in paper_queries.items():
        if key in paper_res and paper_res[key]:
            continue
        paper_res[key] = search_pubmed_single(q)
        print(f"  {key}: {(paper_res[key] or {}).get('pmid')} | {(paper_res[key] or {}).get('journal')} {(paper_res[key] or {}).get('year')}", flush=True)
    cache["landmark_papers"] = paper_res

    # 3. Resolve RCSB PDB primary citations for PDB entries missing PMID/DOI
    print("[3/6] Fetching RCSB PDB primary citations for 9 PDB entries...", flush=True)
    pdb_ids = ["3KB0", "3KB3", "9JBN", "9ZJN", "4M7E", "5UR4", "6NWB", "3R6P", "4EBZ", "5JCE", "6R85"]
    pdb_cits: dict[str, Any] = cache.get("pdb_citations", {})
    for pid in pdb_ids:
        if pid not in pdb_cits or not pdb_cits[pid]:
            pdb_cits[pid] = fetch_rcsb_citation(pid)
            time.sleep(0.15)
        print(f"  PDB {pid}: pmid={pdb_cits[pid].get('pmid')}, doi={pdb_cits[pid].get('doi')}, year={pdb_cits[pid].get('year')}", flush=True)
    cache["pdb_citations"] = pdb_cits

    # 4. Fetch CAS numbers for all existing elicitors with pubchem_cid
    print("[4/6] Fetching PubChem CAS numbers for all Layer 1 elicitors...", flush=True)
    cids = [
        int(r[0])
        for r in conn.execute("SELECT DISTINCT pubchem_cid FROM elicitors WHERE pubchem_cid IS NOT NULL ORDER BY pubchem_cid")
    ]
    cas_map: dict[str, Any] = cache.get("existing_cas_by_cid", {})
    todo_cids = [c for c in cids if str(c) not in cas_map]
    print(f"  Total CIDs={len(cids)}, fetching {len(todo_cids)}...", flush=True)
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(fetch_pubchem_cas_for_cid, c): c for c in todo_cids}
        done = 0
        for fut in as_completed(futs):
            cid, cas, syns = fut.result()
            cas_map[str(cid)] = {"cas": cas, "synonyms": syns}
            done += 1
            if done % 50 == 0 or done == len(todo_cids):
                print(f"    CAS progress: {done}/{len(todo_cids)}", flush=True)
    cache["existing_cas_by_cid"] = cas_map
    n_cas = sum(1 for v in cas_map.values() if v.get("cas"))
    print(f"  Resolved CAS numbers for {n_cas}/{len(cas_map)} existing elicitors.", flush=True)

    # 5. Fetch PubChem properties + CAS for new v1.2 landmark elicitors
    print("[5/6] Fetching PubChem data for new v1.2 landmark elicitors...", flush=True)
    new_elicitors = {
        "Imprimatin A1": "Imprimatin A1",
        "Imprimatin A2": "Imprimatin A2",
        "Imprimatin B1": "Imprimatin B1",
        "Imprimatin B2": "Imprimatin B2",
        "Imprimatin C1": "Imprimatin C1",
        "3-Hydroxydecanoic acid": "3-Hydroxydecanoic acid",
        "Decanoic acid": "Decanoic acid",
        "3-Hydroxydodecanoic acid": "3-Hydroxydodecanoic acid",
        "Chitooctaose": "Chitooctaose",
        "Chitohexaose": "Chitohexaose",
        "Chitopentaose": "Chitopentaose",
        "L-Glutamic acid": "L-Glutamic acid",
        "3,5-Dichloroanthranilic acid": "3,5-Dichloroanthranilic acid",
        "Azelaic acid": "Azelaic acid",
        "sn-Glycerol 3-phosphate": "sn-Glycerol 3-phosphate",
        "(R)-beta-Homoserine": "(3R)-3-amino-4-hydroxybutanoic acid",
        "Melatonin": "Melatonin",
        "Dichlobentiazox": "Dichlobentiazox",
        "Validamycin A": "Validamycin A",
        "Validoxylamine A": "Validoxylamine A",
        "Sulfamethoxazole": "Sulfamethoxazole",
    }
    elic_res: dict[str, Any] = cache.get("new_elicitors", {})
    for label, qname in new_elicitors.items():
        if label in elic_res and elic_res[label]:
            continue
        elic_res[label] = fetch_pubchem_by_name(qname)
        print(f"  {label}: CID={(elic_res[label] or {}).get('cid')}, CAS={(elic_res[label] or {}).get('cas_number')}", flush=True)
        time.sleep(0.2)
    cache["new_elicitors"] = elic_res

    # 6. Fetch UniProt entries for new v1.2 landmark targets
    print("[6/6] Fetching UniProtKB data for new v1.2 landmark targets...", flush=True)
    new_targets = {
        "UGT74F1": "Q9SGA8",       # Arabidopsis SA glucosyltransferase UGT74F1 (Imprimatin target)
        "LORE": "O64782",          # Arabidopsis SD1-29 / LORE (3-OH-C10:0 receptor)
        "CERK1": "A8R7E6",         # Arabidopsis CERK1 (chitin receptor, PDB 4EBZ)
        "OsCEBiP": "Q8H8C7",       # Oryza sativa CEBiP (chitin binding protein, PDB 5JCE)
        "OsCERK1": "Q0DJN0",       # Oryza sativa OsCERK1
        "GLR3.3": "Q9C8E7",        # Arabidopsis GLR3.3 (L-glutamate DAMP receptor, PDB 6R85)
        "AZI1": "Q9LVS0",          # Arabidopsis AZI1 (AzA/G3P SAR priming LTP)
        "BCA1_SABP3": "P27140",    # Arabidopsis chloroplastic beta-carbonic anhydrase 1 / SABP3
        "PMTR1_CAND2": "Q9LXK6",   # Arabidopsis phytomelatonin receptor 1 (CAND2/PMTR1)
        "TRE1": "Q8GW72",          # Arabidopsis trehalase TRE1 (Validamycin A target)
    }
    targ_res: dict[str, Any] = cache.get("new_targets", {})
    for key, acc in new_targets.items():
        if key in targ_res and targ_res[key]:
            continue
        targ_res[key] = fetch_uniprot_entry(acc)
        print(f"  {key} ({acc}): {(targ_res[key] or {}).get('gene_symbol')} | {(targ_res[key] or {}).get('species_name')}", flush=True)
        time.sleep(0.2)
    cache["new_targets"] = targ_res

    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    CACHE_PATH.write_text(json.dumps(cache, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nSaved complete v1.2 API enrichment cache -> {CACHE_PATH}", flush=True)
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
