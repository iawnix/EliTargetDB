"""Official API clients (UniProt, PubChem, RCSB PDB, Europe PMC, ChEMBL) with caching and retries."""

from __future__ import annotations

import json
import math
import time
import urllib.parse
from pathlib import Path
from typing import Any

import requests

# Common crystallographic buffers, ions, and solvents excluded when selecting biologically relevant ligands
SOLVENT_AND_ION_CCDS: set[str] = {
    "HOH", "WAT", "DOD", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN", "MN", "FE", "FE2",
    "CU", "NI", "CO", "BR", "IOD", "F", "GOL", "EDO", "PEG", "PGE", "1PE", "P6G", "PG4",
    "DMS", "DMSO", "ACT", "ACY", "FMT", "CIT", "TRS", "MES", "EPE", "HEP", "MPD", "BME",
    "DTT", "IMD", "NO3", "CO3", "SCN", "UNX", "UNL", "ACE", "NH2", "NAG", "MAN", "BMA",
    "FUC", "BGC", "GLC", "SUC", "TRE", "MLA", "TAR", "TLA", "IPA", "EOH", "MOH", "NHE",
    "CYS", "MSE", "SEP", "TPO", "PTR", "CSO", "KCX", "PCA", "M3L", "MLY",
    # Common lipid / detergent / buffer / free amino-acid crystallization artifacts
    "PLM", "MYR", "STE", "OLA", "DKA", "BNG", "BOG", "LMT", "DDM", "SIN", "MLT",
    "ALA", "GLY", "VAL", "LEU", "ILE", "PRO", "MET", "GLN", "ASN", "SER", "THR",
    "PHE", "TYR", "TRP", "HIS", "LYS", "ARG", "GLU", "ASP",
}

DEFAULT_HEADERS = {
    "User-Agent": "EliTargetDB/0.1 (Plant Immune Elicitor Target Dataset; contact: research)",
    "Accept": "application/json",
}


class APIClient:
    """Thin resilient HTTP client with polite rate limiting and disk JSON cache."""

    def __init__(self, cache_dir: Path | None = None, delay_sec: float = 0.25, timeout: int = 30):
        self.session = requests.Session()
        self.session.headers.update(DEFAULT_HEADERS)
        self.cache_dir = cache_dir
        self.delay_sec = delay_sec
        self.timeout = timeout
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)

    def _request_json(
        self,
        method: str,
        url: str,
        *,
        params: dict[str, Any] | None = None,
        json_body: dict[str, Any] | None = None,
        data: dict[str, Any] | None = None,
        retries: int = 3,
    ) -> Any:
        last_err: Exception | None = None
        for attempt in range(1, retries + 1):
            try:
                time.sleep(self.delay_sec)
                resp = self.session.request(
                    method,
                    url,
                    params=params,
                    json=json_body,
                    data=data,
                    timeout=self.timeout,
                )
                if resp.status_code in {204, 404}:
                    return None
                if resp.status_code in {429, 500, 502, 503, 504}:
                    time.sleep(1.5 * attempt)
                    continue
                resp.raise_for_status()
                if not resp.text.strip():
                    return None
                return resp.json()
            except Exception as exc:
                last_err = exc
                time.sleep(1.0 * attempt)
        raise RuntimeError(f"API request failed after {retries} attempts ({url}): {last_err}")

    def get_text(self, url: str, retries: int = 3) -> str | None:
        last_err: Exception | None = None
        for attempt in range(1, retries + 1):
            try:
                time.sleep(self.delay_sec)
                resp = self.session.get(url, timeout=self.timeout)
                if resp.status_code == 404:
                    return None
                if resp.status_code in {429, 500, 502, 503, 504}:
                    time.sleep(1.5 * attempt)
                    continue
                resp.raise_for_status()
                return resp.text
            except Exception as exc:
                last_err = exc
                time.sleep(1.0 * attempt)
        raise RuntimeError(f"GET text failed after {retries} attempts ({url}): {last_err}")

    # ------------------------------------------------------------------
    # UniProt REST API
    # ------------------------------------------------------------------
    def lookup_uniprot_target(
        self,
        gene_symbol: str,
        taxon_id: int,
        gene_id: str | None = None,
        protein_name: str | None = None,
    ) -> dict[str, Any] | None:
        """Resolve a plant target to its best UniProt accession, sequence, and PDB xrefs."""
        queries: list[str] = []
        if gene_id:
            queries.append(f'({gene_id}) AND taxonomy_id:{taxon_id} AND reviewed:true')
            queries.append(f'({gene_id}) AND taxonomy_id:{taxon_id}')
        queries.append(f'gene_exact:{gene_symbol} AND taxonomy_id:{taxon_id} AND reviewed:true')
        queries.append(f'gene:{gene_symbol} AND taxonomy_id:{taxon_id}')
        if protein_name:
            short_name = protein_name.split("(")[0].strip()
            queries.append(f'"{short_name}" AND taxonomy_id:{taxon_id}')

        url = "https://rest.uniprot.org/uniprotkb/search"
        for q in queries:
            data = self._request_json(
                "GET",
                url,
                params={
                    "query": q,
                    "format": "json",
                    "size": 5,
                    "fields": "accession,id,gene_names,protein_name,organism_id,reviewed,length,sequence,xref_pdb,xref_alphafolddb",
                },
            )
            results = (data or {}).get("results", [])
            if results:
                # Prefer reviewed entry, then highest length completeness
                results.sort(
                    key=lambda r: (
                        0 if r.get("entryType") == "UniProtKB reviewed (Swiss-Prot)" else 1,
                        -len(r.get("uniProtKBCrossReferences", [])),
                    )
                )
                hit = results[0]
                acc = hit.get("primaryAccession")
                seq = (hit.get("sequence") or {}).get("value")
                pdb_ids = [
                    x["id"]
                    for x in hit.get("uniProtKBCrossReferences", [])
                    if x.get("database") == "PDB" and x.get("id")
                ]
                af_ids = [
                    x["id"]
                    for x in hit.get("uniProtKBCrossReferences", [])
                    if x.get("database") == "AlphaFoldDB" and x.get("id")
                ]
                return {
                    "uniprot_id": acc,
                    "reviewed": hit.get("entryType") == "UniProtKB reviewed (Swiss-Prot)",
                    "sequence": seq,
                    "pdb_ids": pdb_ids,
                    "alphafold_id": f"AF-{af_ids[0]}-F1" if af_ids else (f"AF-{acc}-F1" if acc else None),
                    "matched_query": q,
                }
        return None

    # ------------------------------------------------------------------
    # PubChem PUG-REST API
    # ------------------------------------------------------------------
    def lookup_pubchem_compound(self, name: str, smiles: str | None = None) -> dict[str, Any] | None:
        """Resolve a small molecule to verified PubChem CID, Isomeric SMILES, InChIKey, and MW."""
        props = "CanonicalSMILES,IsomericSMILES,ConnectivitySMILES,SMILES,InChIKey,MolecularWeight"
        # Try SMILES POST first (exact structure match)
        if smiles:
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/{props}/JSON"
            try:
                data = self._request_json("POST", url, data={"smiles": smiles})
                table = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
                if table and table[0].get("CID"):
                    return self._format_pubchem_row(table[0], "smiles")
            except Exception:
                pass

        # Fallback to exact compound name
        encoded_name = urllib.parse.quote(name, safe="")
        url_name = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded_name}/property/{props}/JSON"
        try:
            data = self._request_json("GET", url_name)
            table = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
            if table and table[0].get("CID"):
                return self._format_pubchem_row(table[0], "name")
        except Exception:
            pass
        return None

    @staticmethod
    def _format_pubchem_row(row: dict[str, Any], matched_by: str) -> dict[str, Any]:
        iso_smiles = (
            row.get("IsomericSMILES")
            or row.get("SMILES")
            or row.get("CanonicalSMILES")
            or row.get("ConnectivitySMILES")
        )
        mw_raw = row.get("MolecularWeight")
        mw = round(float(mw_raw), 2) if mw_raw is not None else None
        return {
            "pubchem_cid": int(row["CID"]),
            "canonical_smiles": iso_smiles,
            "inchikey": row.get("InChIKey"),
            "molecular_weight": mw,
            "matched_by": matched_by,
        }

    # ------------------------------------------------------------------
    # RCSB PDB Search v2 & GraphQL API
    # ------------------------------------------------------------------
    def search_pdb_by_uniprot(self, uniprot_id: str, limit: int = 25) -> list[str]:
        """Find PDB IDs mapped to a given UniProt accession."""
        payload = {
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": uniprot_id,
                },
            },
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": limit}},
        }
        data = self._request_json("POST", "https://search.rcsb.org/rcsbsearch/v2/query", json_body=payload)
        return [r["identifier"] for r in (data or {}).get("result_set", [])]

    def search_pdb_plant_immune_complexes(self, max_rows: int = 1500) -> list[str]:
        """Query RCSB PDB for Viridiplantae (33090) protein–small-molecule immune/defense/hormone complexes."""
        immune_terms = [
            "salicylic",
            "jasmonate",
            "immunity",
            "defense",
            "pathogen",
            "elicitor",
            "systemic acquired resistance",
            "NPR1",
            "NPR4",
            "COI1",
            "SABP2",
            "glycosyltransferase",
            "lectin receptor",
            "pipecolic",
            "phytohormone",
            "abscisic",
            "strigolactone",
            "brassinosteroid",
            "gibberellin",
            "cytokinin",
            "auxin",
            "chitinase",
            "MAPK",
            "receptor kinase",
            "EDS1",
            "PAD4",
            "WRKY",
            "catalase",
            "peroxidase",
            "lipoxygenase",
            "glutathione transferase",
            "methyltransferase",
        ]
        payload = {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "rcsb_entity_source_organism.taxonomy_lineage.id",
                            "operator": "exact_match",
                            "value": "33090",
                        },
                    },
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                            "operator": "greater",
                            "value": 0,
                        },
                    },
                    {
                        "type": "group",
                        "logical_operator": "or",
                        "nodes": [
                            {
                                "type": "terminal",
                                "service": "full_text",
                                "parameters": {"value": term},
                            }
                            for term in immune_terms
                        ],
                    },
                ],
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": 0, "rows": max_rows},
                "sort": [{"sort_by": "score", "direction": "desc"}],
            },
        }
        data = self._request_json("POST", "https://search.rcsb.org/rcsbsearch/v2/query", json_body=payload)
        return [r["identifier"] for r in (data or {}).get("result_set", [])]

    def fetch_pdb_entries_graphql(self, pdb_ids: list[str], batch_size: int = 50) -> list[dict[str, Any]]:
        """Batch-fetch structural metadata, UniProt IDs, ligands (with SMILES), and PubMed IDs."""
        gql = """
        query ($ids: [String!]!) {
          entries(entry_ids: $ids) {
            rcsb_id
            struct { title }
            exptl { method }
            rcsb_entry_info {
              resolution_combined
              deposited_atom_count
              nonpolymer_entity_count
            }
            rcsb_primary_citation {
              pdbx_database_id_PubMed
              pdbx_database_id_DOI
              year
            }
            polymer_entities {
              rcsb_polymer_entity { pdbx_description }
              rcsb_polymer_entity_container_identifiers {
                auth_asym_ids
                uniprot_ids
              }
              rcsb_entity_source_organism {
                ncbi_scientific_name
                ncbi_taxonomy_id
              }
            }
            nonpolymer_entities {
              nonpolymer_comp {
                chem_comp {
                  id
                  name
                  formula_weight
                }
                rcsb_chem_comp_descriptor {
                  SMILES_stereo
                  InChIKey
                }
              }
            }
          }
        }
        """
        out: list[dict[str, Any]] = []
        for idx in range(0, len(pdb_ids), batch_size):
            batch = pdb_ids[idx : idx + batch_size]
            resp = self._request_json(
                "POST",
                "https://data.rcsb.org/graphql",
                json_body={"query": gql, "variables": {"ids": batch}},
            )
            entries = ((resp or {}).get("data") or {}).get("entries") or []
            out.extend([e for e in entries if e])
        return out

    def download_pdb_file(self, pdb_id: str, dest_path: Path) -> Path | None:
        """Download PDB coordinate file if not already cached locally."""
        if dest_path.exists() and dest_path.stat().st_size > 200:
            return dest_path
        text = self.get_text(f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb")
        if not text:
            return None
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        dest_path.write_text(text, encoding="utf-8")
        return dest_path


def extract_pdb_binding_pocket(
    pdb_path: Path,
    ligand_ccd: str,
    cutoff_angstrom: float = 5.0,
    padding_angstrom: float = 8.0,
) -> dict[str, Any] | None:
    """Compute exact 3D binding box center, size, and contacting residues around a co-crystallized ligand."""
    ligand_coords: list[tuple[float, float, float]] = []
    protein_atoms: list[tuple[str, str, str, float, float, float]] = []

    target_res = ligand_ccd.upper().strip()
    chosen_lig_instance: tuple[str, str] | None = None

    with pdb_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec == "HETATM":
                resname = line[17:20].strip().upper()
                if resname == target_res:
                    chain = line[21:22].strip()
                    resseq = line[22:26].strip()
                    if chosen_lig_instance is None:
                        chosen_lig_instance = (chain, resseq)
                    if (chain, resseq) == chosen_lig_instance:
                        try:
                            x = float(line[30:38])
                            y = float(line[38:46])
                            z = float(line[46:54])
                            ligand_coords.append((x, y, z))
                        except ValueError:
                            continue
            elif rec == "ATOM":
                resname = line[17:20].strip()
                chain = line[21:22].strip()
                resseq = line[22:26].strip()
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    protein_atoms.append((chain, resname, resseq, x, y, z))
                except ValueError:
                    continue

    if not ligand_coords:
        return None

    xs = [c[0] for c in ligand_coords]
    ys = [c[1] for c in ligand_coords]
    zs = [c[2] for c in ligand_coords]
    cx = round(sum(xs) / len(xs), 3)
    cy = round(sum(ys) / len(ys), 3)
    cz = round(sum(zs) / len(zs), 3)

    sx = round(max(16.0, (max(xs) - min(xs)) + padding_angstrom), 2)
    sy = round(max(16.0, (max(ys) - min(ys)) + padding_angstrom), 2)
    sz = round(max(16.0, (max(zs) - min(zs)) + padding_angstrom), 2)

    cutoff_sq = cutoff_angstrom * cutoff_angstrom
    contact_residues: set[str] = set()
    chains_hit: set[str] = set()
    for chain, resname, resseq, px, py, pz in protein_atoms:
        for lx, ly, lz in ligand_coords:
            dx = px - lx
            dy = py - ly
            dz = pz - lz
            if dx * dx + dy * dy + dz * dz <= cutoff_sq:
                contact_residues.add(f"{chain}:{resname}{resseq}")
                chains_hit.add(chain)
                break

    return {
        "ligand_ccd": target_res,
        "pocket_center": [cx, cy, cz],
        "pocket_size": [sx, sy, sz],
        "pocket_residues": sorted(contact_residues),
        "contact_chains": sorted(chains_hit),
        "n_ligand_atoms": len(ligand_coords),
    }


def filter_biological_ligands(nonpolymer_entities: list[dict[str, Any]] | None) -> list[dict[str, Any]]:
    """Filter out crystallographic solvents, ions, and buffer molecules from PDB nonpolymer entities."""
    kept: list[dict[str, Any]] = []
    seen: set[str] = set()
    for ent in nonpolymer_entities or []:
        comp = (ent.get("nonpolymer_comp") or {}).get("chem_comp") or {}
        desc = (ent.get("nonpolymer_comp") or {}).get("rcsb_chem_comp_descriptor") or {}
        ccd_id = (comp.get("id") or "").upper()
        fw = comp.get("formula_weight") or 0.0
        if not ccd_id or ccd_id in SOLVENT_AND_ION_CCDS or ccd_id in seen:
            continue
        # Small molecule drug-like / metabolite range (MW 70 - 1200 Da)
        if fw < 70.0 or fw > 1200.0:
            continue
        seen.add(ccd_id)
        kept.append(
            {
                "ccd_id": ccd_id,
                "name": comp.get("name"),
                "mw": round(float(fw), 2),
                "smiles": desc.get("SMILES_stereo") or desc.get("SMILES"),
                "inchikey": desc.get("InChIKey"),
            }
        )
    return kept
