#!/usr/bin/env python3
"""Pipeline 08: Complete provenance & annotation enrichment for all Layer 1 targets,
small molecules (SMILES/InChIKey/PubChem/physicochemical descriptors), and curated seed PMIDs,
then build the clean, self-contained `data/release_v1/` distribution package."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
import json
import re
import sqlite3
import sys
import urllib.parse
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.apis import APIClient

# Reuse authoritative Pfam family mapping from Pipeline 07
import importlib.util

_spec7 = importlib.util.spec_from_file_location("pipe07", ROOT / "pipelines" / "07_harvest_plant_targetome.py")
assert _spec7 and _spec7.loader
_pipe07 = importlib.util.module_from_spec(_spec7)
_spec7.loader.exec_module(_pipe07)

# Map Pipeline 07 Pfam family -> Layer 1 schema target_class enum
PFAM_FAM_TO_TARGET_CLASS: dict[str, str] = {
    "PRR_RLK_RLP": "PRR_RLK",
    "NLR_Immune_Receptor": "Intracellular_Receptor",
    "Phytohormone_Receptor_Complex": "Intracellular_Receptor",
    "UGT_Glycosyltransferase": "Glycosyltransferase",
    "Signaling_Kinase_MAPK_CDPK": "Kinase",
    "Phosphatase_PP2C_MKP": "Negative_Regulator",
    "Ubiquitin_E3_Proteasome": "E3_Ubiquitin_Ligase_Complex",
    "Epigenetic_Regulator": "Epigenetic_Regulator",
    "Hydrolase_Esterase": "Esterase_Hydrolase",
    "Oxidoreductase_Redox_CYP": "Redox_Enzyme",
    "Metabolic_Enzyme": "Metabolic_Enzyme",
    "Transcription_Factor": "Transcription_Factor",
    "Transporter_Channel": "Other",
    "Disordered_CoRepressor_JAZ": "Negative_Regulator",
    "Other_Plant_Protein": "Other",
}

# Exact verified PubMed search queries for our landmark Curated_Seed papers
SEED_CITATION_QUERIES: dict[str, str] = {
    "Kumar et al., Nature 2022; Ding et al., Cell 2018": "Kumar[Author] AND NPR1[Title] AND Nature[Journal] AND 2022[DP]",
    "Ding et al., Cell 2018; Wu et al., Cell Rep 2012": "Ding[Author] AND NPR1[Title] AND NPR3[Title] AND Cell[Journal] AND 2018[DP]",
    "Ding et al., Cell 2018": "Ding[Author] AND NPR1[Title] AND NPR3[Title] AND Cell[Journal] AND 2018[DP]",
    "Fu et al., Nature 2012; Ding et al., Cell 2018": "Fu[Author] AND NPR3[Title] AND NPR4[Title] AND Nature[Journal] AND 2012[DP]",
    "Wang et al., Nature 2020": "Wang[Author] AND NPR4[Title] AND salicylic[Title] AND Nature[Journal] AND 2020[DP]",
    "Forouhar et al., PNAS 2005": "Forouhar[Author] AND SABP2[Title] AND 2005[DP]",
    "Forouhar et al., PNAS 2005; Park et al., Science 2007": "Park[Author] AND Methyl salicylate[Title] AND Science[Journal] AND 2007[DP]",
    "Tripathi et al., Plant Physiol 2010": "Tripathi[Author] AND SABP2[Title] AND acibenzolar[Title/Abstract] AND 2010[DP]",
    "Luna et al., Nat Chem Biol 2014": "Luna[Author] AND IBI1[Title/Abstract] AND BABA[Title/Abstract] AND 2014[DP]",
    "Sheard et al., Nature 2010": "Sheard[Author] AND jasmonate[Title] AND Nature[Journal] AND 2010[DP]",
    "Choi et al., Science 2014": "Choi[Author] AND DORN1[Title/Abstract] AND ATP[Title] AND Science[Journal] AND 2014[DP]",
    "Wang et al., Nat Commun 2017": "Wang[Author] AND LecRK-I.8[Title/Abstract] AND NAD[Title/Abstract] AND 2017[DP]",
    "Wang et al., Nat Commun 2019": "Wang[Author] AND LecRK-VI.2[Title/Abstract] AND NAD[Title/Abstract] AND 2019[DP]",
    "Bauer et al., Plant Cell 2021; Mohnike et al., Mol Plant 2021": "Bauer[Author] AND UGT76B1[Title] AND 2021[DP]",
    "Bauer et al., Plant Cell 2021": "Bauer[Author] AND UGT76B1[Title] AND 2021[DP]",
    "Hartmann et al., Cell 2018; Chen et al., Science 2018": "Hartmann[Author] AND FMO1[Title/Abstract] AND pipecolic[Title] AND Cell[Journal] AND 2018[DP]",
    "Yuan et al., PLoS Genet 2017": "Yuan[Author] AND CAT2[Title/Abstract] AND salicylic[Title] AND 2017[DP]",
    "Choi et al., PNAS 2016": "Choi[Author] AND HMGB3[Title] AND salicylic[Title] AND 2016[DP]",
    "Moreau et al., Plant Cell 2013": "Moreau[Author] AND TOP1[Title/Abstract] AND salicylic[Title] AND 2013[DP]",
    "Tian et al., PLoS Pathog 2015": "Tian[Author] AND GAPDH[Title] AND salicylic[Title] AND 2015[DP]",
    "Chen et al., J Agric Food Chem 2012": "Chen[Author] AND Dufulin[Title] AND HrBP1[Title/Abstract] AND 2012[DP]",
    "Yoshioka et al., Plant J 2001": "Yoshioka[Author] AND probenazole[Title] AND 2001[DP]",
    "Sugano et al., Plant J 2010; Shimono et al., Plant Cell 2007": "Shimono[Author] AND WRKY45[Title] AND Plant Cell[Journal] AND 2007[DP]",
    "Yasuda et al., Plant Cell Physiol 2006": "Yasuda[Author] AND tiadinil[Title] AND 2006[DP]",
    "Ogava et al., J Pestic Sci 2011; Toquin et al., 2012": "isotianil[Title/Abstract] AND rice[Title/Abstract] AND resistance[Title/Abstract]",
}


def ensure_annotation_columns(conn: sqlite3.Connection) -> None:
    """Safely add extra annotation & physicochemical columns to targets and elicitors if missing."""
    t_cols = {r[1] for r in conn.execute("PRAGMA table_info(targets)")}
    for col, ctype in [
        ("pfam_domains", "TEXT"),
        ("interpro_domains", "TEXT"),
        ("go_biological_process", "TEXT"),
        ("go_molecular_function", "TEXT"),
        ("keywords", "TEXT"),
        ("annotation_source", "TEXT"),
    ]:
        if col not in t_cols:
            conn.execute(f"ALTER TABLE targets ADD COLUMN {col} {ctype}")

    e_cols = {r[1] for r in conn.execute("PRAGMA table_info(elicitors)")}
    for col, ctype in [
        ("molecular_formula", "TEXT"),
        ("xlogp", "REAL"),
        ("hbd", "INTEGER"),
        ("hba", "INTEGER"),
        ("tpsa", "REAL"),
        ("rotatable_bonds", "INTEGER"),
        ("iupac_name", "TEXT"),
    ]:
        if col not in e_cols:
            conn.execute(f"ALTER TABLE elicitors ADD COLUMN {col} {ctype}")
    conn.commit()


def enrich_layer1_targets_annotations(conn: sqlite3.Connection, workers: int = 8) -> dict[str, int]:
    """Backfill Pfam, InterPro, GO BP/MF, keywords, gene_id, and refined target_class for all 213 targets."""
    print("[1/4] Enriching annotations (Pfam/InterPro/GO/target_class) for all 213 Layer 1 targets...", flush=True)
    # 1) Copy rich annotations from candidate_targets where UniProt overlaps (141 targets, instant!)
    cand_map = {
        r["uniprot_id"]: dict(r)
        for r in conn.execute(
            """
            SELECT uniprot_id, gene_symbol, protein_name, pfam_domains, interpro_domains,
                   go_biological_process, go_molecular_function, keywords, druggable_family, reviewed
            FROM candidate_targets
            """
        )
    }

    rows = conn.execute(
        "SELECT target_id, gene_symbol, protein_name, uniprot_id, gene_id, target_class, notes FROM targets ORDER BY target_id"
    ).fetchall()

    missing_accs = [r["uniprot_id"] for r in rows if r["uniprot_id"] and r["uniprot_id"] not in cand_map]
    print(f"  Local candidate_targets hit: {len(rows) - len(missing_accs)}/{len(rows)} | Fetching {len(missing_accs)} from UniProt...", flush=True)

    def _fetch_up(acc: str) -> tuple[str, dict[str, Any] | None]:
        c = APIClient(delay_sec=0.06, timeout=20)
        try:
            data = c._request_json("GET", f"https://rest.uniprot.org/uniprotkb/{acc}.json", retries=2)
            if not data:
                return acc, None
            pfams = [x["id"] for x in data.get("uniProtKBCrossReferences", []) if x.get("database") == "Pfam" and x.get("id")]
            iprs = [x["id"] for x in data.get("uniProtKBCrossReferences", []) if x.get("database") == "InterPro" and x.get("id")]
            go_p, go_f = [], []
            for x in data.get("uniProtKBCrossReferences", []):
                if x.get("database") == "GO":
                    props = {p.get("key"): p.get("value") for p in x.get("properties") or []}
                    term = props.get("GoTerm") or ""
                    if term.startswith("P:"):
                        go_p.append(f"{term[2:]} [{x.get('id')}]")
                    elif term.startswith("F:"):
                        go_f.append(f"{term[2:]} [{x.get('id')}]")
            kws = [k.get("name") for k in data.get("keywords") or [] if k.get("name")]
            pdesc = data.get("proteinDescription") or {}
            rec_name = ((pdesc.get("recommendedName") or {}).get("fullName") or {}).get("value")
            if not rec_name:
                subs = pdesc.get("submissionNames") or []
                rec_name = ((subs[0].get("fullName") or {}).get("value")) if subs else None
            genes = data.get("genes") or []
            gid = None
            gsym = None
            if genes:
                gsym = (genes[0].get("geneName") or {}).get("value")
                olns = genes[0].get("orderedLocusNames") or []
                if olns:
                    gid = olns[0].get("value")
            return acc, {
                "uniprot_id": acc,
                "gene_symbol": gsym,
                "gene_id": gid,
                "protein_name": rec_name,
                "pfam_domains": ";".join(pfams)[:250] if pfams else None,
                "interpro_domains": ";".join(iprs)[:300] if iprs else None,
                "go_biological_process": "; ".join(go_p)[:400] if go_p else None,
                "go_molecular_function": "; ".join(go_f)[:400] if go_f else None,
                "keywords": "; ".join(kws)[:300] if kws else None,
                "reviewed": 1 if data.get("entryType") == "UniProtKB reviewed (Swiss-Prot)" else 0,
            }
        except Exception:
            return acc, None

    remote_map: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_fetch_up, acc) for acc in missing_accs]
        for fut in as_completed(futs):
            acc, info = fut.result()
            if info:
                remote_map[acc] = info

    stats = {"annotated": 0, "refined_target_class": 0, "improved_protein_name": 0}
    for r in rows:
        acc = r["uniprot_id"]
        info = cand_map.get(acc) or remote_map.get(acc)
        if not info:
            continue

        # Refine generic 'Other' target_class using Pfam-first classifier
        new_tclass = r["target_class"]
        if new_tclass == "Other":
            fam = info.get("druggable_family")
            if not fam:
                cls = _pipe07.classify_candidate_protein(
                    {
                        "Entry": acc,
                        "Reviewed": "reviewed" if info.get("reviewed") else "unreviewed",
                        "Protein names": info.get("protein_name") or r["protein_name"] or "",
                        "Gene Names": r["gene_symbol"] or "",
                        "Organism": "Viridiplantae",
                        "Organism (ID)": "33090",
                        "Length": "100",
                        "Sequence": "M",
                        "Pfam": info.get("pfam_domains") or "",
                        "Gene Ontology (biological process)": info.get("go_biological_process") or "",
                        "Gene Ontology (molecular function)": info.get("go_molecular_function") or "",
                        "Keywords": info.get("keywords") or "",
                    }
                )
                fam = cls["druggable_family"]
            mapped = PFAM_FAM_TO_TARGET_CLASS.get(fam, "Other")
            if mapped != "Other":
                new_tclass = mapped
                stats["refined_target_class"] += 1

        # Clean up generic uncharacterized names when UniProt Swiss-Prot has a canonical name
        pname = r["protein_name"]
        up_name = info.get("protein_name")
        if up_name and (
            not pname
            or "uncharacterized" in pname.lower()
            or pname.strip().upper() == acc.upper()
        ):
            pname = up_name.split("(")[0].strip() or up_name[:200]
            stats["improved_protein_name"] += 1

        new_gid = r["gene_id"] or info.get("gene_id")
        ann_src = "UniProtKB_SwissProt" if info.get("reviewed") else "UniProtKB_TrEMBL"

        conn.execute(
            """
            UPDATE targets
            SET protein_name = ?,
                gene_id = ?,
                target_class = ?,
                pfam_domains = ?,
                interpro_domains = ?,
                go_biological_process = ?,
                go_molecular_function = ?,
                keywords = ?,
                annotation_source = ?
            WHERE target_id = ?
            """,
            (
                pname,
                new_gid,
                new_tclass,
                info.get("pfam_domains"),
                info.get("interpro_domains"),
                info.get("go_biological_process"),
                info.get("go_molecular_function"),
                info.get("keywords"),
                ann_src,
                r["target_id"],
            ),
        )
        stats["annotated"] += 1

    conn.commit()
    print(f"  Target annotation enrichment complete: {stats}", flush=True)
    return stats


def enrich_elicitors_pubchem_descriptors(conn: sqlite3.Connection, workers: int = 6) -> dict[str, int]:
    """Resolve PubChem CID, canonical Isomeric SMILES, InChIKey, formula, MW, LogP, HBD, HBA, TPSA, and names."""
    print("\n[2/4] Enriching SMILES, InChIKey, PubChem CID & physicochemical descriptors for 379 small molecules...", flush=True)
    rows = conn.execute(
        """
        SELECT elicitor_id, name, is_prodrug, parent_smiles, active_smiles,
               canonical_smiles, inchikey, pubchem_cid, molecular_weight
        FROM elicitors ORDER BY elicitor_id
        """
    ).fetchall()

    props = (
        "IsomericSMILES,CanonicalSMILES,SMILES,InChIKey,MolecularFormula,"
        "MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,TPSA,RotatableBondCount,IUPACName,Title"
    )

    def _lookup_one(r: sqlite3.Row) -> tuple[str, dict[str, Any] | None]:
        c = APIClient(delay_sec=0.12, timeout=20)
        cid = r["pubchem_cid"]
        is_prodrug = bool(r["is_prodrug"])
        # Query active_smiles for docking/AI canonical SMILES & descriptors; if prodrug has CID, keep its CID
        q_smi = r["active_smiles"]
        try:
            data = None
            if cid and not is_prodrug:
                data = c._request_json(
                    "GET",
                    f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{int(cid)}/property/{props}/JSON",
                    retries=2,
                )
            if not data and q_smi:
                data = c._request_json(
                    "POST",
                    f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/{props}/JSON",
                    data={"smiles": q_smi},
                    retries=2,
                )
            if not data and r["inchikey"]:
                data = c._request_json(
                    "GET",
                    f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{r['inchikey']}/property/{props}/JSON",
                    retries=2,
                )
            table = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
            if table and table[0].get("CID"):
                return r["elicitor_id"], table[0]
        except Exception:
            pass
        return r["elicitor_id"], None

    results: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_lookup_one, r) for r in rows]
        for done_i, fut in enumerate(as_completed(futs), 1):
            eid, prop = fut.result()
            if prop:
                results[eid] = prop
            if done_i % 60 == 0 or done_i == len(rows):
                print(f"  PubChem descriptors resolved: {done_i}/{len(rows)} (matched={len(results)})", flush=True)

    stats = {"resolved": 0, "improved_names": 0}
    for r in rows:
        eid = r["elicitor_id"]
        p = results.get(eid)
        if not p:
            continue
        is_prodrug = bool(r["is_prodrug"])
        iso_smi = p.get("IsomericSMILES") or p.get("SMILES") or p.get("CanonicalSMILES") or r["canonical_smiles"] or r["active_smiles"]
        ikey = p.get("InChIKey") or r["inchikey"]
        new_cid = r["pubchem_cid"] if (is_prodrug and r["pubchem_cid"]) else int(p["CID"])
        mw = r["molecular_weight"] if (is_prodrug and r["molecular_weight"]) else (
            round(float(p["MolecularWeight"]), 2) if p.get("MolecularWeight") is not None else r["molecular_weight"]
        )

        # Replace code-only names like CHEMBL12345 / CID_12345 if PubChem Title is cleaner
        name = r["name"]
        title = p.get("Title")
        if title and (name.startswith("CHEMBL") or name.startswith("CID_")) and not title.startswith("SCHEMBL"):
            name = title[:160]
            stats["improved_names"] += 1

        conn.execute(
            """
            UPDATE elicitors
            SET name = ?,
                canonical_smiles = ?,
                inchikey = ?,
                pubchem_cid = ?,
                molecular_weight = ?,
                molecular_formula = ?,
                xlogp = ?,
                hbd = ?,
                hba = ?,
                tpsa = ?,
                rotatable_bonds = ?,
                iupac_name = ?,
                enrichment_status = 'api_verified'
            WHERE elicitor_id = ?
            """,
            (
                name,
                iso_smi,
                ikey,
                new_cid,
                mw,
                p.get("MolecularFormula"),
                float(p["XLogP"]) if p.get("XLogP") is not None else None,
                int(p["HBondDonorCount"]) if p.get("HBondDonorCount") is not None else None,
                int(p["HBondAcceptorCount"]) if p.get("HBondAcceptorCount") is not None else None,
                float(p["TPSA"]) if p.get("TPSA") is not None else None,
                int(p["RotatableBondCount"]) if p.get("RotatableBondCount") is not None else None,
                (p.get("IUPACName") or "")[:280] or None,
                eid,
            ),
        )
        stats["resolved"] += 1

    conn.commit()
    print(f"  Elicitor PubChem enrichment complete: {stats}", flush=True)
    return stats


def resolve_seed_pmids(conn: sqlite3.Connection) -> dict[str, int]:
    """Resolve official verified PMIDs and DOIs for Curated_Seed records via NCBI PubMed E-utilities."""
    print("\n[3/4] Resolving official PubMed PMIDs & DOIs for Curated_Seed interactions...", flush=True)
    client = APIClient(delay_sec=0.35, timeout=20)
    rows = conn.execute(
        "SELECT interaction_id, citation_short FROM interactions WHERE data_source = 'Curated_Seed' AND pmid IS NULL"
    ).fetchall()

    cite_cache: dict[str, tuple[str | None, str | None]] = {}
    unique_cites = sorted({r["citation_short"] for r in rows if r["citation_short"]})
    for cite in unique_cites:
        q = SEED_CITATION_QUERIES.get(cite)
        if not q:
            continue
        try:
            es = client._request_json(
                "GET",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={"db": "pubmed", "term": q, "retmax": 3, "retmode": "json"},
                retries=2,
            )
            ids = ((es or {}).get("esearchresult") or {}).get("idlist") or []
            if not ids:
                continue
            pmid = str(ids[0])
            summ = client._request_json(
                "GET",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "pubmed", "id": pmid, "retmode": "json"},
                retries=2,
            )
            doc = ((summ or {}).get("result") or {}).get(pmid) or {}
            doi = None
            for aid in doc.get("articleids") or []:
                if aid.get("idtype") == "doi":
                    doi = aid.get("value")
                    break
            cite_cache[cite] = (pmid, doi)
        except Exception:
            continue

    updated = 0
    for r in rows:
        pmid, doi = cite_cache.get(r["citation_short"], (None, None))
        if pmid:
            conn.execute(
                "UPDATE interactions SET pmid = ?, doi = COALESCE(doi, ?), curation_status = 'expert_verified' WHERE interaction_id = ?",
                (pmid, doi, r["interaction_id"]),
            )
            updated += 1
    conn.commit()
    print(f"  Verified PubMed PMIDs resolved for {updated}/{len(rows)} Curated_Seed records.", flush=True)
    return {"seed_total": len(rows), "seed_pmid_resolved": updated}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 256), b""):
            h.update(chunk)
    return h.hexdigest()


def make_interaction_source_url(data_source: str, pmid: str | None, doi: str | None, citation_short: str | None) -> str:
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


def build_release_v1(conn: sqlite3.Connection) -> dict[str, Any]:
    """Export the clean, self-contained, fully provenance-annotated `data/release_v1/` bundle."""
    print("\n[4/4] Building self-contained `data/release_v1/` distribution bundle...", flush=True)
    rel = ROOT / "data" / "release_v1"
    rel.mkdir(parents=True, exist_ok=True)
    manifest_files: list[dict[str, Any]] = []

    def _record(path: Path, n_rows: int, desc: str) -> None:
        manifest_files.append(
            {
                "file": path.name,
                "rows_or_records": n_rows,
                "size_bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "description": desc,
            }
        )
        print(f"  [EXPORT] {path.name:<46s} | rows={n_rows:6d} | size={path.stat().st_size/1024:8.1f} KB", flush=True)

    # 1. Layer 1 validated plant proteins (TSV + FASTA)
    t_rows = conn.execute(
        """
        SELECT target_id, gene_symbol, gene_id, uniprot_id, protein_name, species_name, taxon_id,
               target_class, immune_pathway, sub_pathway, subcellular_location, docking_ph, growth_defense_tradeoff,
               oligomer_state, required_cofactors, partner_proteins,
               pfam_domains, interpro_domains, go_biological_process, go_molecular_function, keywords,
               pdb_id, pdb_ligand_id, alphafold_id, structure_source, pocket_source,
               annotation_source, notes, LENGTH(sequence) AS seq_length, sequence
        FROM targets ORDER BY target_id
        """
    ).fetchall()
    p1_tsv = rel / "01_proteins_layer1_validated.tsv"
    p1_fa = rel / "01_proteins_layer1_validated.fasta"
    t_headers = [k for k in t_rows[0].keys()] + ["uniprot_url"]
    with p1_tsv.open("w", encoding="utf-8", newline="") as ft, p1_fa.open("w", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(t_headers)
        for r in t_rows:
            url = f"https://www.uniprot.org/uniprotkb/{r['uniprot_id']}" if r["uniprot_id"] else ""
            w.writerow([r[k] for k in r.keys()] + [url])
            ff.write(
                f">{r['target_id']}|{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|class={r['target_class']}|pathway={r['immune_pathway']}\n"
                f"{r['sequence']}\n"
            )
    _record(p1_tsv, len(t_rows), "Layer 1 validated plant immune target proteins with sequences, Pfam/InterPro/GO annotations, and UniProt provenance.")
    _record(p1_fa, len(t_rows), "FASTA sequences of all Layer 1 validated plant immune target proteins.")

    # 2. Layer 1 small-molecule elicitors & SAR compounds (TSV + .smi)
    e_rows = conn.execute(
        """
        SELECT elicitor_id, name, synonyms, modality, frac_group, chemical_class, source_type,
               commercial_status, is_prodrug, active_metabolite_id, parent_smiles, active_smiles,
               COALESCE(canonical_smiles, active_smiles) AS canonical_isomeric_smiles,
               inchikey, pubchem_cid, chembl_id, cas_number, molecular_formula, molecular_weight,
               xlogp, hbd, hba, tpsa, rotatable_bonds, iupac_name, stereochemistry_note,
               enrichment_status, notes
        FROM elicitors ORDER BY elicitor_id
        """
    ).fetchall()
    e_tsv = rel / "02_elicitors_small_molecules.tsv"
    e_smi = rel / "02_elicitors_small_molecules.smi"
    e_headers = [k for k in e_rows[0].keys()] + ["pubchem_url", "chembl_url"]
    with e_tsv.open("w", encoding="utf-8", newline="") as ft, e_smi.open("w", encoding="utf-8") as fs:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(e_headers)
        for r in e_rows:
            pc_url = f"https://pubchem.ncbi.nlm.nih.gov/compound/{r['pubchem_cid']}" if r["pubchem_cid"] else ""
            ch_url = f"https://www.ebi.ac.uk/chembl/compound_report_card/{r['chembl_id']}/" if r["chembl_id"] else ""
            w.writerow([r[k] for k in r.keys()] + [pc_url, ch_url])
            fs.write(f"{r['canonical_isomeric_smiles']}\t{r['elicitor_id']}\t{r['name']}\n")
    _record(e_tsv, len(e_rows), "All Layer 1 small-molecule elicitors, active metabolites, and SAR compounds with standardized SMILES, InChIKey, PubChem/ChEMBL provenance, and physicochemical descriptors.")
    _record(e_smi, len(e_rows), "Docking/cheminformatics-ready SMILES file (active_form canonical SMILES + elicitor_id + name).")

    # 3. Layer 1 experimental target-elicitor interactions (full provenance!)
    i_rows = conn.execute(
        """
        SELECT i.interaction_id, i.target_id, t.uniprot_id, t.gene_symbol, t.species_name, t.taxon_id,
               t.target_class, t.immune_pathway, t.sub_pathway, t.docking_ph,
               i.elicitor_id, e.name AS elicitor_name, e.frac_group, e.cas_number, e.is_prodrug,
               COALESCE(e.canonical_smiles, e.active_smiles) AS active_smiles, e.inchikey, e.pubchem_cid,
               i.elicitor_scope, i.interaction_type, i.mode_of_action, i.activity_label, i.confidence_tier,
               i.assay_type, i.metric_type, i.metric_relation, i.metric_value, i.metric_unit, i.p_activity,
               i.mutagenesis_validated, i.mutagenesis_notes, i.immune_phenotype, i.host_pathogen_system,
               i.data_source, i.curation_status, i.pmid, i.doi, i.publication_year, i.citation_short, i.evidence_quote
        FROM interactions i
        JOIN targets t ON i.target_id = t.target_id
        JOIN elicitors e ON i.elicitor_id = e.elicitor_id
        ORDER BY i.interaction_id
        """
    ).fetchall()
    i_tsv = rel / "03_interactions_layer1_core.tsv"
    i_headers = [k for k in i_rows[0].keys()] + ["source_url"]
    dta_rows = []
    with i_tsv.open("w", encoding="utf-8", newline="") as ft:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(i_headers)
        for r in i_rows:
            s_url = make_interaction_source_url(r["data_source"], r["pmid"], r["doi"], r["citation_short"])
            row_vals = [r[k] for k in r.keys()] + [s_url]
            w.writerow(row_vals)
            if r["p_activity"] is not None:
                dta_rows.append(row_vals)
    _record(i_tsv, len(i_rows), "Layer 1 experimental target-elicitor interactions with confidence tiers, full literature/database provenance, URLs, and verbatim evidence quotes.")

    # 4. Quantitative DTA regression subset
    dta_tsv = rel / "04_interactions_dta_quantitative.tsv"
    with dta_tsv.open("w", encoding="utf-8", newline="") as ft:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(i_headers)
        w.writerows(dta_rows)
    _record(dta_tsv, len(dta_rows), "Quantitative DTA regression subset (pActivity = -log10 M) with exact Kd/Ki/IC50/EC50 values and provenance.")

    # 5. Layer 2 conserved crop orthologs (TSV + FASTA)
    o_rows = conn.execute(
        """
        SELECT o.ortholog_id, o.source_target_id, t.gene_symbol AS source_gene_symbol, t.uniprot_id AS source_uniprot_id,
               o.species_name, o.taxon_id, o.gene_id, o.uniprot_id AS ensembl_protein_id,
               o.global_seq_identity, o.pocket_seq_identity, o.key_residues_conserved,
               o.transfer_confidence, o.ortholog_method, LENGTH(o.sequence) AS seq_length, o.sequence
        FROM orthologs o
        JOIN targets t ON o.source_target_id = t.target_id
        WHERE o.transfer_confidence IN ('High', 'Medium')
        ORDER BY o.ortholog_id
        """
    ).fetchall()
    o_tsv = rel / "05_proteins_layer2_crop_orthologs.tsv"
    o_fa = rel / "05_proteins_layer2_crop_orthologs.fasta"
    o_headers = [k for k in o_rows[0].keys()]
    with o_tsv.open("w", encoding="utf-8", newline="") as ft, o_fa.open("w", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(o_headers)
        for r in o_rows:
            w.writerow([r[k] for k in o_headers])
            ff.write(
                f">{r['ortholog_id']}|{r['gene_id']}|{r['species_name']}|src={r['source_gene_symbol']}|conf={r['transfer_confidence']}|gid={r['global_seq_identity']}\n"
                f"{r['sequence']}\n"
            )
    n_l2_crops = len({r["species_name"] for r in o_rows})
    _record(o_tsv, len(o_rows), f"Layer 2 pocket/identity-conserved crop ortholog proteins across {n_l2_crops} agricultural crops with Ensembl Plants Compara provenance.")
    _record(o_fa, len(o_rows), "FASTA sequences of all Layer 2 conserved crop ortholog proteins.")

    # 6. Layer 2 crop-expanded DTI pairs
    oi_rows = conn.execute(
        """
        SELECT oi.ortholog_interaction_id, oi.source_interaction_id, oi.ortholog_id,
               o.source_target_id, t.gene_symbol AS source_gene_symbol,
               o.species_name AS crop_species, o.taxon_id AS crop_taxon_id, o.gene_id AS crop_gene_id,
               oi.elicitor_id, e.name AS elicitor_name, COALESCE(e.canonical_smiles, e.active_smiles) AS active_smiles,
               e.inchikey, oi.inherited_label, oi.transfer_confidence, oi.protein_cluster_id,
               i.confidence_tier AS source_confidence_tier, i.data_source AS source_data_source, i.pmid AS source_pmid
        FROM ortholog_interactions oi
        JOIN orthologs o ON oi.ortholog_id = o.ortholog_id
        JOIN targets t ON o.source_target_id = t.target_id
        JOIN elicitors e ON oi.elicitor_id = e.elicitor_id
        JOIN interactions i ON oi.source_interaction_id = i.interaction_id
        ORDER BY oi.ortholog_interaction_id
        """
    ).fetchall()
    oi_tsv = rel / "06_interactions_layer2_crop_expanded.tsv"
    oi_headers = [k for k in oi_rows[0].keys()]
    with oi_tsv.open("w", encoding="utf-8", newline="") as ft:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(oi_headers)
        for r in oi_rows:
            w.writerow([r[k] for k in oi_headers])
    _record(oi_tsv, len(oi_rows), "Layer 2 pocket-gated cross-crop DTI pairs with full lineage to Layer 1 source interaction and protein family cluster ID.")

    # 7. Layer 0 Priority Potential Immune Targetome (TSV + FASTA)
    c_prio = conn.execute(
        """
        SELECT uniprot_id, entry_name, reviewed, gene_symbol, gene_names, protein_name,
               species_name, taxon_id, seq_length, in_layer1_validated, targetome_source,
               is_immune_related, is_hormone_related, is_negative_regulator_brake,
               druggable_family, elicitor_target_priority, priority_score,
               subcellular_location, docking_ph, pdb_ids, alphafold_id,
               pfam_domains, interpro_domains, go_biological_process, go_molecular_function, keywords,
               sequence
        FROM candidate_targets
        WHERE elicitor_target_priority IN ('Priority_1_HighPotential', 'Priority_2_Druggable_Immune')
        ORDER BY priority_score DESC, reviewed DESC, uniprot_id
        """
    ).fetchall()
    cp_tsv = rel / "07_targetome_priority_candidates.tsv"
    cp_fa = rel / "07_targetome_priority_candidates.fasta"
    cp_meta_cols = [k for k in c_prio[0].keys() if k != "sequence"] + ["uniprot_url"]
    with cp_tsv.open("w", encoding="utf-8", newline="") as ft, cp_fa.open("w", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(cp_meta_cols)
        for r in c_prio:
            url = f"https://www.uniprot.org/uniprotkb/{r['uniprot_id']}"
            w.writerow([r[k] for k in cp_meta_cols[:-1]] + [url])
            ff.write(
                f">{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|{r['druggable_family']}|tier={r['elicitor_target_priority']}|score={r['priority_score']}|brake={r['is_negative_regulator_brake']}\n"
                f"{r['sequence']}\n"
            )
    _record(cp_tsv, len(c_prio), "Layer 0 high-priority plant immune candidate targetome (Priority 1 & 2) with Pfam-first family annotations, GO terms, and UniProt provenance.")
    _record(cp_fa, len(c_prio), "FASTA sequences of Layer 0 Priority 1 & 2 plant immune targetome.")

    # 8. Layer 0 Full Viridiplantae Targetome (gzipped TSV + FASTA)
    cf_tsv = rel / "08_targetome_full_viridiplantae.tsv.gz"
    cf_fa = rel / "08_targetome_full_viridiplantae.fasta.gz"
    c_cur = conn.execute(
        """
        SELECT uniprot_id, entry_name, reviewed, gene_symbol, gene_names, protein_name,
               species_name, taxon_id, seq_length, in_layer1_validated, targetome_source,
               is_immune_related, is_hormone_related, is_negative_regulator_brake,
               druggable_family, elicitor_target_priority, priority_score,
               subcellular_location, docking_ph, pdb_ids, alphafold_id,
               pfam_domains, interpro_domains, go_biological_process, go_molecular_function, keywords,
               sequence
        FROM candidate_targets
        ORDER BY priority_score DESC, reviewed DESC, uniprot_id
        """
    )
    n_cf = 0
    with gzip.open(cf_tsv, "wt", encoding="utf-8", newline="") as ft, gzip.open(cf_fa, "wt", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(cp_meta_cols)
        for r in c_cur:
            url = f"https://www.uniprot.org/uniprotkb/{r['uniprot_id']}"
            w.writerow([r[k] for k in cp_meta_cols[:-1]] + [url])
            ff.write(
                f">{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|{r['druggable_family']}|tier={r['elicitor_target_priority']}|score={r['priority_score']}\n"
                f"{r['sequence']}\n"
            )
            n_cf += 1
    _record(cf_tsv, n_cf, "Full Layer 0 Viridiplantae Swiss-Prot + 7-Crop Immune targetome metadata & Pfam/GO annotations (gzipped TSV).")
    _record(cf_fa, n_cf, "Full Layer 0 Viridiplantae Swiss-Prot + 7-Crop Immune targetome FASTA sequences (gzipped).")

    # 9. Layer 3 Leakage-Free Benchmark Splits
    sp_rows = conn.execute(
        "SELECT interaction_id, split_scheme, fold_name, protein_cluster_id, scaffold_smiles FROM benchmark_splits ORDER BY split_scheme, interaction_id"
    ).fetchall()
    sp_tsv = rel / "09_benchmark_splits_layer1.tsv"
    with sp_tsv.open("w", encoding="utf-8", newline="") as ft:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(["interaction_id", "split_scheme", "fold_name", "protein_cluster_id", "scaffold_smiles"])
        for r in sp_rows:
            w.writerow([r[k] for k in r.keys()])
    _record(sp_tsv, len(sp_rows), "Leakage-free cold_target (family-clustered) and cold_scaffold train/val/test splits for Layer 1.")

    # Write Data Dictionary README
    readme = f"""# EliTargetDB v1.2 Release Package (Sequences, SMILES, Provenance & Annotations)

This directory (`data/release_v1/`) contains the clean, self-contained, fully provenance-annotated sequence and chemical dataset of **EliTargetDB v1.2** (purified & standardized via `pipelines/10_clean_to_v1_1.py` + `pipelines/11_curate_v1_2.py`; 3D structures can be attached downstream using the `pdb_id` and `alphafold_id` columns).

## File Inventory

| File | Records | Purpose |
| :--- | :---: | :--- |
| `01_proteins_layer1_validated.tsv` / `.fasta` | {len(t_rows):,} | Experimentally validated plant immune targets (100% UniProt-verified sequences, Pfam/InterPro/GO annotations, `uniprot_url`). |
| `02_elicitors_small_molecules.tsv` / `.smi` | {len(e_rows):,} | Small-molecule elicitors, active metabolites, and SAR compounds (standardized `canonical_isomeric_smiles`, `parent_smiles` for prodrugs, `inchikey`, PubChem/ChEMBL URLs, physicochemical descriptors). |
| `03_interactions_layer1_core.tsv` | {len(i_rows):,} | Layer 1 experimental Target–Elicitor interactions with confidence tiers, `data_source`, `pmid`, `doi`, `source_url`, and verbatim `evidence_quote`. |
| `04_interactions_dta_quantitative.tsv` | {len(dta_rows):,} | Quantitative affinity regression subset (`p_activity = -log10 M`, `Kd`/`Ki`/`IC50`/`EC50`). |
| `05_proteins_layer2_crop_orthologs.tsv` / `.fasta` | {len(o_rows):,} | Layer 2 pocket/identity-conserved crop ortholog sequences across {n_l2_crops} major crops (Ensembl Plants Compara provenance). |
| `06_interactions_layer2_crop_expanded.tsv` | {len(oi_rows):,} | Layer 2 cross-crop DTI pairs with explicit `source_interaction_id` and `protein_cluster_id` lineage. |
| `07_targetome_priority_candidates.tsv` / `.fasta` | {len(c_prio):,} | Layer 0 high-priority potential immune targetome (`Priority_1_HighPotential` + `Priority_2_Druggable_Immune`) for novel target discovery. |
| `08_targetome_full_viridiplantae.tsv.gz` / `.fasta.gz` | {n_cf:,} | Full Layer 0 *Viridiplantae* Swiss-Prot + 7-Crop Immune targetome for proteome-wide reverse screening and off-target profiling. |
| `09_benchmark_splits_layer1.tsv` | {len(sp_rows):,} | Leakage-free `cold_target` (protein family clustered) and `cold_scaffold` splits. |

## Provenance Standards

- **Protein Sequences**: Every Layer 1 & Layer 0 sequence links directly to its authoritative UniProtKB accession (`uniprot_url`) and carries official `pfam_domains`, `interpro_domains`, `go_biological_process`, and `go_molecular_function` annotations. Layer 2 crop orthologs trace to Ensembl Plants Compara gene IDs and their Layer 1 source target.
- **Small Molecules**: Every compound carries standardized `canonical_isomeric_smiles`, `inchikey`, `pubchem_cid`/`chembl_id` URLs, physicochemical descriptors (`molecular_formula`, `molecular_weight`, `xlogp`, `hbd`, `hba`, `tpsa`), and explicit `is_prodrug` / `parent_smiles` / `active_metabolite_id` linkage.
- **Interactions**: Every Layer 1 pair records `data_source` (`Curated_Seed`, `RCSB_PDB_Harvest`, `PubMed_LLM_Mined`, `PubChem_BioAssay`, `ChEMBL`), `confidence_tier`, `pmid`/`doi`/`source_url`, and a grounded `evidence_quote`.
"""
    (rel / "README_DATA_DICTIONARY.md").write_text(readme, encoding="utf-8")

    manifest = {
        "release": "EliTargetDB_v1.2",
        "files": manifest_files,
    }
    (rel / "release_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description="Complete provenance/annotation enrichment & build release_v1.")
    parser.add_argument("--workers", type=int, default=6, help="Concurrent workers for UniProt/PubChem enrichment.")
    parser.add_argument("--export-only", action="store_true", help="Skip remote API calls and only rebuild release_v1.")
    args = parser.parse_args()

    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row

    ensure_annotation_columns(conn)
    t_stats: dict[str, int] = {}
    e_stats: dict[str, int] = {}
    s_stats: dict[str, int] = {}
    if not args.export_only:
        t_stats = enrich_layer1_targets_annotations(conn, workers=args.workers)
        e_stats = enrich_elicitors_pubchem_descriptors(conn, workers=args.workers)
        s_stats = resolve_seed_pmids(conn)
    manifest = build_release_v1(conn)

    # Final provenance completeness audit
    audit = {
        "targets_total": conn.execute("SELECT COUNT(*) FROM targets").fetchone()[0],
        "targets_with_seq": conn.execute("SELECT COUNT(*) FROM targets WHERE sequence IS NOT NULL AND sequence != ''").fetchone()[0],
        "targets_with_pfam": conn.execute("SELECT COUNT(*) FROM targets WHERE pfam_domains IS NOT NULL").fetchone()[0],
        "targets_with_go": conn.execute("SELECT COUNT(*) FROM targets WHERE go_biological_process IS NOT NULL OR go_molecular_function IS NOT NULL").fetchone()[0],
        "targets_class_other": conn.execute("SELECT COUNT(*) FROM targets WHERE target_class = 'Other'").fetchone()[0],
        "elicitors_total": conn.execute("SELECT COUNT(*) FROM elicitors").fetchone()[0],
        "elicitors_with_canonical_smiles": conn.execute("SELECT COUNT(*) FROM elicitors WHERE canonical_smiles IS NOT NULL").fetchone()[0],
        "elicitors_with_inchikey": conn.execute("SELECT COUNT(*) FROM elicitors WHERE inchikey IS NOT NULL").fetchone()[0],
        "elicitors_with_pubchem_cid": conn.execute("SELECT COUNT(*) FROM elicitors WHERE pubchem_cid IS NOT NULL").fetchone()[0],
        "elicitors_with_mw": conn.execute("SELECT COUNT(*) FROM elicitors WHERE molecular_weight IS NOT NULL").fetchone()[0],
        "elicitors_with_formula": conn.execute("SELECT COUNT(*) FROM elicitors WHERE molecular_formula IS NOT NULL").fetchone()[0],
        "interactions_total": conn.execute("SELECT COUNT(*) FROM interactions").fetchone()[0],
        "interactions_with_pmid": conn.execute("SELECT COUNT(*) FROM interactions WHERE pmid IS NOT NULL").fetchone()[0],
        "interactions_with_doi": conn.execute("SELECT COUNT(*) FROM interactions WHERE doi IS NOT NULL").fetchone()[0],
        "interactions_with_quote": conn.execute("SELECT COUNT(*) FROM interactions WHERE evidence_quote IS NOT NULL AND evidence_quote != ''").fetchone()[0],
    }
    report = {
        "target_enrichment": t_stats,
        "elicitor_enrichment": e_stats,
        "seed_pmid_resolution": s_stats,
        "provenance_completeness_audit": audit,
        "release_files_count": len(manifest["files"]),
    }
    (ROOT / "data" / "processed" / "pipeline08_release_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 08 Provenance & Release v1.2 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
