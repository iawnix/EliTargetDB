#!/usr/bin/env python3
"""Pipeline 02: Harvest ChEMBL plant bioassays & Europe PMC literature corpus with automated triage."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sqlite3
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

DEFAULT_LITERATURE_QUERIES: dict[str, str] = {
    "direct_target_discovery": (
        '("plant immunity" OR "defense priming" OR "systemic acquired resistance"'
        ' OR "plant activator" OR "immune inducer" OR "resistance inducer" OR "elicitor")'
        ' AND ("target" OR "receptor" OR "binds" OR "binding" OR "inhibitor")'
        ' AND ("SPR" OR "ITC" OR "MST" OR "crystal structure" OR "cryo-EM"'
        ' OR "photoaffinity" OR "CETSA" OR "DARTS" OR "affinity" OR "Kd" OR "Ki")'
    ),
    "agrochem_sar_elicitors": (
        '("plant activator" OR "plant immune inducer" OR "systemic acquired resistance"'
        ' OR "defense priming" OR "benzothiadiazole" OR "thiadiazole" OR "isothiazole"'
        ' OR "BABA" OR "salicylic acid analog" OR "pipecolic acid")'
        ' AND ("synthesis" OR "structure-activity relationship" OR "SAR" OR "derivatives")'
        ' AND ("EC50" OR "IC50" OR "Kd" OR "antiviral" OR "disease control" OR "PR1")'
    ),
}

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.apis import APIClient

BIOPHYSICAL_PATTERNS = [
    r"\bSPR\b",
    r"surface plasmon resonance",
    r"\bITC\b",
    r"isothermal titration calorimetry",
    r"\bMST\b",
    r"microscale thermophoresis",
    r"\bBLI\b",
    r"bio-layer interferometry",
    r"crystal structure",
    r"cryo-?EM",
    r"photoaffinity",
    r"\bCETSA\b",
    r"\bDARTS\b",
    r"thermal proteome",
    r"\bK[_]?d\b",
    r"\bK[_]?i\b",
    r"direct(?:ly)?\s+bind",
    r"co-?crystal",
]

SAR_PATTERNS = [
    r"structure-?activity relationship",
    r"\bSAR\b",
    r"\bEC50\b",
    r"\bIC50\b",
    r"derivatives",
    r"synthesi[sz]ed",
    r"plant activator",
    r"immune inducer",
    r"resistance inducer",
    r"elicitor",
    r"benzothiadiazole",
    r"thiadiazole",
    r"isothiazole",
]

PLANT_IMMUNITY_PATTERNS = [
    r"plant immunity",
    r"systemic acquired resistance",
    r"\bSAR\b",
    r"defense priming",
    r"plant defense",
    r"\bPR1\b",
    r"\bNPR1\b",
    r"salicylic acid",
    r"jasmonat",
    r"pipecolic acid",
    r"arabidopsis",
    r"oryza sativa",
    r"rice blast",
    r"magnaporthe",
    r"tobacco mosaic",
    r"nicotiana",
]


def score_paper(title: str, abstract: str) -> dict[str, Any]:
    """Rule-based Stage-1 triage scorer separating direct target papers from SAR & pathway papers."""
    text = f"{title or ''} {abstract or ''}"
    bio_hits = [p for p in BIOPHYSICAL_PATTERNS if re.search(p, text, flags=re.IGNORECASE)]
    sar_hits = [p for p in SAR_PATTERNS if re.search(p, text, flags=re.IGNORECASE)]
    imm_hits = [p for p in PLANT_IMMUNITY_PATTERNS if re.search(p, text, flags=re.IGNORECASE)]

    score = len(bio_hits) * 3 + len(sar_hits) * 2 + len(imm_hits) * 2
    if len(bio_hits) >= 2 and len(imm_hits) >= 1:
        bucket = "Tier1_DirectBinding_Priority"
    elif len(sar_hits) >= 2 and len(imm_hits) >= 1:
        bucket = "Agrochem_SAR_Priority"
    elif len(bio_hits) >= 1 and len(imm_hits) >= 1:
        bucket = "DirectBinding_Candidate"
    else:
        bucket = "Pathway_Secondary"

    return {
        "triage_score": score,
        "triage_bucket": bucket,
        "biophysical_signals": len(bio_hits),
        "sar_signals": len(sar_hits),
        "immunity_signals": len(imm_hits),
    }


def harvest_chembl_by_targets_and_ligands(
    conn: sqlite3.Connection,
    client: APIClient,
    similarity_threshold: int = 75,
    max_per_query: int = 100,
) -> list[dict[str, Any]]:
    """Harvest quantitative small-molecule bioactivities from ChEMBL via UniProt targets & elicitor scaffolds."""
    records: list[dict[str, Any]] = []
    seen_act_ids: set[Any] = set()

    # 1) Target-centric ChEMBL lookup batched in one request via verified UniProt IDs
    uniprot_rows = conn.execute(
        "SELECT target_id, gene_symbol, species_name, uniprot_id FROM targets WHERE uniprot_id IS NOT NULL"
    ).fetchall()
    acc_to_seed = {r["uniprot_id"]: f"{r['target_id']}:{r['gene_symbol']}" for r in uniprot_rows}

    print(f"[1/3] Querying ChEMBL (batched) for {len(uniprot_rows)} verified seed UniProt targets...", flush=True)
    if acc_to_seed:
        try:
            t_resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/target.json",
                params={"target_components__accession__in": ",".join(acc_to_seed.keys()), "limit": 50},
                retries=2,
            )
            targets = (t_resp or {}).get("targets") or []
            t_ids = [t.get("target_chembl_id") for t in targets if t.get("target_chembl_id")]
            print(f"  Matched {len(t_ids)} seed ChEMBL targets.", flush=True)
            if t_ids:
                a_resp = client._request_json(
                    "GET",
                    "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                    params={"target_chembl_id__in": ",".join(t_ids[:25]), "limit": max_per_query},
                    retries=2,
                )
                for act in (a_resp or {}).get("activities") or []:
                    aid = act.get("activity_id")
                    if aid in seen_act_ids or not act.get("canonical_smiles"):
                        continue
                    seen_act_ids.add(aid)
                    records.append(
                        {
                            "source_mode": "target_uniprot",
                            "seed_ref": act.get("target_chembl_id"),
                            "activity_id": aid,
                            "target_chembl_id": act.get("target_chembl_id"),
                            "target_pref_name": act.get("target_pref_name"),
                            "target_organism": act.get("target_organism"),
                            "molecule_chembl_id": act.get("molecule_chembl_id"),
                            "canonical_smiles": act.get("canonical_smiles"),
                            "standard_type": act.get("standard_type"),
                            "standard_relation": act.get("standard_relation"),
                            "standard_value": act.get("standard_value"),
                            "standard_units": act.get("standard_units"),
                            "pchembl_value": act.get("pchembl_value"),
                            "assay_chembl_id": act.get("assay_chembl_id"),
                            "assay_description": act.get("assay_description"),
                            "document_chembl_id": act.get("document_chembl_id"),
                        }
                    )
        except Exception as exc:
            print(f"  [WARN] ChEMBL seed target batch timed out/failed: {exc}", flush=True)

    # 2) Indexed ChEMBL plant-organism target & bioactivity harvest (fast & reliable)
    print("[2/3] Querying ChEMBL indexed plant targets & quantitative bioassays...", flush=True)
    plant_organisms = [
        "Arabidopsis thaliana",
        "Oryza sativa",
        "Nicotiana tabacum",
        "Solanum lycopersicum",
        "Zea mays",
        "Triticum aestivum",
    ]
    seen_targets: set[str] = set()
    for org_name in plant_organisms:
        try:
            tgt_resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/target.json",
                params={"organism__iexact": org_name, "limit": 40},
                retries=2,
            )
        except Exception:
            continue
        targets_found = (tgt_resp or {}).get("targets") or []
        t_ids = [
            t["target_chembl_id"]
            for t in targets_found
            if t.get("target_chembl_id")
            and t.get("target_type") in {"SINGLE PROTEIN", "PROTEIN COMPLEX"}
            and t["target_chembl_id"] not in seen_targets
        ]
        if not t_ids:
            print(f"  Organism '{org_name}': 0 protein targets", flush=True)
            continue
        seen_targets.update(t_ids)
        try:
            act_resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                params={"target_chembl_id__in": ",".join(t_ids[:25]), "limit": max_per_query},
                retries=2,
            )
        except Exception:
            continue
        for act in (act_resp or {}).get("activities") or []:
            aid = act.get("activity_id")
            if aid in seen_act_ids or not act.get("canonical_smiles"):
                continue
            seen_act_ids.add(aid)
            records.append(
                {
                    "source_mode": f"plant_organism:{org_name}",
                    "seed_ref": org_name,
                    "activity_id": aid,
                    "target_chembl_id": act.get("target_chembl_id"),
                    "target_pref_name": act.get("target_pref_name"),
                    "target_organism": act.get("target_organism"),
                    "molecule_chembl_id": act.get("molecule_chembl_id"),
                    "canonical_smiles": act.get("canonical_smiles"),
                    "standard_type": act.get("standard_type"),
                    "standard_relation": act.get("standard_relation"),
                    "standard_value": act.get("standard_value"),
                    "standard_units": act.get("standard_units"),
                    "pchembl_value": act.get("pchembl_value"),
                    "assay_chembl_id": act.get("assay_chembl_id"),
                    "assay_description": act.get("assay_description"),
                    "document_chembl_id": act.get("document_chembl_id"),
                }
            )
        print(f"  Organism '{org_name}': {len(t_ids)} protein targets -> cumulative {len(records)} records", flush=True)

    out_json = ROOT / "data" / "raw" / "chembl_plant_bioassays.json"
    out_tsv = ROOT / "data" / "raw" / "chembl_plant_bioassays.tsv"
    out_json.write_text(json.dumps(records, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if records:
        headers = list(records[0].keys())
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=headers, delimiter="\t")
            w.writeheader()
            w.writerows(records)
    print(f"  Harvested {len(records)} ChEMBL plant bioassay records -> data/raw/chembl_plant_bioassays.tsv")
    return records


def harvest_europe_pmc(
    client: APIClient,
    queries: dict[str, str],
    max_per_query: int = 250,
) -> list[dict[str, Any]]:
    """Fetch abstracts from Europe PMC across configured queries, deduplicate, and triage for LLM extraction."""
    print(f"\n[3/3] Mining Europe PMC literature corpus (up to {max_per_query} papers/query)...")
    by_key: dict[str, dict[str, Any]] = {}

    for qname, qtext in queries.items():
        clean_q = " ".join(qtext.split())
        cursor = "*"
        fetched = 0
        while fetched < max_per_query:
            page_size = min(100, max_per_query - fetched)
            resp = client._request_json(
                "GET",
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                params={
                    "query": clean_q,
                    "format": "json",
                    "resultType": "core",
                    "pageSize": page_size,
                    "cursorMark": cursor,
                    "sort": "CITED desc",
                },
            )
            results = ((resp or {}).get("resultList") or {}).get("result") or []
            if not results:
                break

            for r in results:
                pmid = r.get("pmid")
                doi = r.get("doi")
                key = f"PMID:{pmid}" if pmid else (f"DOI:{doi}" if doi else f"ID:{r.get('id')}")
                title = r.get("title") or ""
                abstract = r.get("abstractText") or ""
                if not abstract:
                    continue
                if key in by_key:
                    if qname not in by_key[key]["matched_queries"]:
                        by_key[key]["matched_queries"].append(qname)
                    continue

                triage = score_paper(title, abstract)
                by_key[key] = {
                    "paper_key": key,
                    "pmid": pmid,
                    "pmcid": r.get("pmcid"),
                    "doi": doi,
                    "title": title,
                    "journal": ((r.get("journalInfo") or {}).get("journal") or {}).get("title"),
                    "year": r.get("pubYear"),
                    "cited_by_count": r.get("citedByCount", 0),
                    "is_open_access": r.get("isOpenAccess"),
                    "matched_queries": [qname],
                    **triage,
                    "abstract": abstract,
                }

            fetched += len(results)
            next_cursor = (resp or {}).get("nextCursorMark")
            if not next_cursor or next_cursor == cursor:
                break
            cursor = next_cursor
        print(f"  Query '{qname}': scanned {fetched} records.")

    papers = sorted(
        by_key.values(),
        key=lambda p: (p["triage_score"], int(p.get("cited_by_count") or 0)),
        reverse=True,
    )

    out_json = ROOT / "data" / "raw" / "epmc_literature_corpus.json"
    out_tsv = ROOT / "data" / "raw" / "epmc_prioritized_papers.tsv"
    out_queue = ROOT / "data" / "raw" / "llm_extraction_queue.jsonl"

    out_json.write_text(json.dumps(papers, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    tsv_fields = [
        "paper_key", "pmid", "pmcid", "doi", "year", "cited_by_count", "is_open_access",
        "triage_bucket", "triage_score", "biophysical_signals", "sar_signals", "immunity_signals",
        "journal", "title",
    ]
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(papers)

    priority_buckets = {"Tier1_DirectBinding_Priority", "Agrochem_SAR_Priority", "DirectBinding_Candidate"}
    priority_papers = [p for p in papers if p["triage_bucket"] in priority_buckets]
    with out_queue.open("w", encoding="utf-8") as fh:
        for p in priority_papers:
            fh.write(json.dumps(p, ensure_ascii=False) + "\n")

    bucket_counts: dict[str, int] = {}
    for p in papers:
        b = p["triage_bucket"]
        bucket_counts[b] = bucket_counts.get(b, 0) + 1
    print(f"  Total unique papers with abstracts: {len(papers)}")
    print(f"  Triage distribution: {bucket_counts}")
    print(f"  LLM extraction queue ({len(priority_papers)} priority papers) -> data/raw/llm_extraction_queue.jsonl")
    return papers


def harvest_pubmed_eutils(
    client: APIClient,
    queries: dict[str, str],
    max_per_query: int = 250,
) -> list[dict[str, Any]]:
    """Fetch abstracts from NCBI PubMed E-utilities (esearch + batched efetch XML) and triage."""
    print(f"\n[3/3] Mining NCBI PubMed literature corpus (up to {max_per_query} papers/query)...", flush=True)
    pmid_to_queries: dict[str, list[str]] = {}
    ordered_pmids: list[str] = []

    for qname, qtext in queries.items():
        clean_q = " ".join(qtext.split())
        resp = client._request_json(
            "GET",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={
                "db": "pubmed",
                "term": clean_q,
                "retmax": max_per_query,
                "sort": "relevance",
                "retmode": "json",
            },
        )
        esr = (resp or {}).get("esearchresult") or {}
        idlist = esr.get("idlist") or []
        total_hits = esr.get("count", "0")
        print(f"  Query '{qname}': total_hits={total_hits}, fetched_pmids={len(idlist)}", flush=True)
        for pmid in idlist:
            if pmid not in pmid_to_queries:
                pmid_to_queries[pmid] = [qname]
                ordered_pmids.append(pmid)
            elif qname not in pmid_to_queries[pmid]:
                pmid_to_queries[pmid].append(qname)

    papers: list[dict[str, Any]] = []
    batch_size = 100
    for idx in range(0, len(ordered_pmids), batch_size):
        batch = ordered_pmids[idx : idx + batch_size]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            + urllib.parse.urlencode({"db": "pubmed", "id": ",".join(batch), "retmode": "xml"})
        )
        xml_text = client.get_text(url)
        if not xml_text:
            continue
        root = ET.fromstring(xml_text)
        for art in root.findall(".//PubmedArticle"):
            pmid = (art.findtext(".//MedlineCitation/PMID") or "").strip()
            title = "".join(art.find(".//ArticleTitle").itertext()).strip() if art.find(".//ArticleTitle") is not None else ""
            abs_nodes = art.findall(".//Abstract/AbstractText")
            abstract = " ".join("".join(n.itertext()).strip() for n in abs_nodes if "".join(n.itertext()).strip())
            if not abstract:
                continue
            journal = (art.findtext(".//Journal/Title") or "").strip()
            year = (
                art.findtext(".//JournalIssue/PubDate/Year")
                or art.findtext(".//JournalIssue/PubDate/MedlineDate")
                or ""
            )[:4]
            doi = None
            pmcid = None
            for aid in art.findall(".//PubmedData/ArticleIdList/ArticleId"):
                id_type = aid.attrib.get("IdType")
                if id_type == "doi" and aid.text:
                    doi = aid.text.strip()
                elif id_type == "pmc" and aid.text:
                    pmcid = aid.text.strip()

            triage = score_paper(title, abstract)
            papers.append(
                {
                    "paper_key": f"PMID:{pmid}",
                    "pmid": pmid,
                    "pmcid": pmcid,
                    "doi": doi,
                    "title": title,
                    "journal": journal,
                    "year": year,
                    "cited_by_count": 0,
                    "is_open_access": "Y" if pmcid else "N",
                    "matched_queries": pmid_to_queries.get(pmid, []),
                    **triage,
                    "abstract": abstract,
                }
            )

    papers.sort(key=lambda p: (p["triage_score"], int(p["year"]) if str(p.get("year", "")).isdigit() else 0), reverse=True)
    return _write_literature_outputs(papers)


def _write_literature_outputs(papers: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out_json = ROOT / "data" / "raw" / "epmc_literature_corpus.json"
    out_tsv = ROOT / "data" / "raw" / "epmc_prioritized_papers.tsv"
    out_queue = ROOT / "data" / "raw" / "llm_extraction_queue.jsonl"

    out_json.write_text(json.dumps(papers, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    tsv_fields = [
        "paper_key", "pmid", "pmcid", "doi", "year", "cited_by_count", "is_open_access",
        "triage_bucket", "triage_score", "biophysical_signals", "sar_signals", "immunity_signals",
        "journal", "title",
    ]
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(papers)

    priority_buckets = {"Tier1_DirectBinding_Priority", "Agrochem_SAR_Priority", "DirectBinding_Candidate"}
    priority_papers = [p for p in papers if p["triage_bucket"] in priority_buckets]
    with out_queue.open("w", encoding="utf-8") as fh:
        for p in priority_papers:
            fh.write(json.dumps(p, ensure_ascii=False) + "\n")

    bucket_counts: dict[str, int] = {}
    for p in papers:
        b = p["triage_bucket"]
        bucket_counts[b] = bucket_counts.get(b, 0) + 1
    print(f"  Total unique papers with abstracts: {len(papers)}", flush=True)
    print(f"  Triage distribution: {bucket_counts}", flush=True)
    print(f"  LLM extraction queue ({len(priority_papers)} priority papers) -> data/raw/llm_extraction_queue.jsonl", flush=True)
    return papers


def main() -> int:
    parser = argparse.ArgumentParser(description="Harvest ChEMBL plant bioassays and PubMed/Europe PMC literature.")
    parser.add_argument("--max-epmc-per-query", type=int, default=200, help="Max papers per literature query.")
    parser.add_argument("--lit-source", choices=["pubmed", "europepmc"], default="pubmed", help="Literature API backend.")
    parser.add_argument("--skip-chembl", action="store_true", help="Skip ChEMBL harvesting.")
    args = parser.parse_args()

    queries = DEFAULT_LITERATURE_QUERIES
    try:
        import yaml  # type: ignore

        cfg = yaml.safe_load((ROOT / "configs" / "project_config.yaml").read_text(encoding="utf-8"))
        queries = cfg.get("literature_queries") or DEFAULT_LITERATURE_QUERIES
    except ImportError:
        pass
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    client = APIClient(cache_dir=ROOT / "data" / "raw" / "api_cache", delay_sec=0.35)

    chembl_records = []
    if not args.skip_chembl:
        chembl_records = harvest_chembl_by_targets_and_ligands(conn, client)

    if args.lit_source == "pubmed":
        papers = harvest_pubmed_eutils(client, queries, max_per_query=args.max_epmc_per_query)
    else:
        papers = harvest_europe_pmc(client, queries, max_per_query=args.max_epmc_per_query)

    report = {
        "literature_source": args.lit_source,
        "chembl_records_harvested": len(chembl_records),
        "literature_unique_papers": len(papers),
        "llm_priority_queue": sum(
            1
            for p in papers
            if p["triage_bucket"]
            in {"Tier1_DirectBinding_Priority", "Agrochem_SAR_Priority", "DirectBinding_Candidate"}
        ),
    }
    report_path = ROOT / "data" / "processed" / "pipeline02_report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n=== Pipeline 02 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
