#!/usr/bin/env python3
"""Pipeline 03: Multi-species concurrent pocket-aware cross-crop ortholog expansion
across 18 major crop genomes via Ensembl Plants Compara + leakage-free ML splits."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.alignment import compute_pocket_conservation_from_aligned_pair
from elitargetdb.apis import APIClient
from elitargetdb.db import export_view_to_tsv, summarize_db

# 18 major agricultural & horticultural crop genomes in Ensembl Plants Compara
ENSEMBL_SPECIES_TO_TAXON: dict[str, tuple[str, int]] = {
    "oryza_sativa": ("Oryza sativa", 4530),
    "triticum_aestivum": ("Triticum aestivum", 4565),
    "zea_mays": ("Zea mays", 4577),
    "hordeum_vulgare": ("Hordeum vulgare", 4513),
    "sorghum_bicolor": ("Sorghum bicolor", 4558),
    "solanum_lycopersicum": ("Solanum lycopersicum", 4081),
    "solanum_tuberosum": ("Solanum tuberosum", 4113),
    "capsicum_annuum": ("Capsicum annuum", 4072),
    "nicotiana_attenuata": ("Nicotiana attenuata", 49451),
    "glycine_max": ("Glycine max", 3847),
    "phaseolus_vulgaris": ("Phaseolus vulgaris", 3885),
    "medicago_truncatula": ("Medicago truncatula", 3880),
    "brassica_napus": ("Brassica napus", 3708),
    "cucumis_sativus": ("Cucumis sativus", 3659),
    "vitis_vinifera": ("Vitis vinifera", 29760),
    "gossypium_raimondii": ("Gossypium raimondii", 29730),
    "beta_vulgaris": ("Beta vulgaris", 161934),
    "prunus_persica": ("Prunus persica", 3760),
}

# Source Layer-1 species supported by Ensembl Plants Compara ID queries
SOURCE_TAXON_TO_ENSEMBL_SLUG: dict[int, str] = {
    3702: "arabidopsis_thaliana",
    4530: "oryza_sativa",
    39947: "oryza_sativa",
    4577: "zea_mays",
    4081: "solanum_lycopersicum",
    3880: "medicago_truncatula",
}


def normalize_ensembl_gene_id(taxon_id: int, gene_id: str) -> str:
    gid = gene_id.strip()
    if taxon_id == 3702:
        return gid.upper()
    return gid


def fetch_ensembl_crop_orthologs(
    client: APIClient,
    source_species_slug: str,
    gene_id: str,
    target_species_slugs: list[str],
) -> list[dict[str, Any]]:
    """Fetch protein-aligned crop orthologs from Ensembl Plants Compara REST API."""
    url = f"https://rest.ensembl.org/homology/id/{source_species_slug}/{gene_id}"
    params = {
        "type": "orthologues",
        "sequence": "protein",
        "compara": "plants",
        "content-type": "application/json",
    }
    resp = client._request_json("GET", url, params=params, retries=2)
    homologies = []
    for item in (resp or {}).get("data") or []:
        homologies.extend(item.get("homologies") or [])

    allowed = set(target_species_slugs) - {source_species_slug}
    kept: list[dict[str, Any]] = []
    for h in homologies:
        tgt = h.get("target") or {}
        src = h.get("source") or {}
        sp = (tgt.get("species") or "").lower()
        if sp not in allowed:
            continue
        if not src.get("align_seq") or not tgt.get("align_seq"):
            continue
        kept.append(
            {
                "species_slug": sp,
                "gene_id": tgt.get("id"),
                "protein_id": tgt.get("protein_id"),
                "ensembl_perc_id": tgt.get("perc_id"),
                "ref_align_seq": src.get("align_seq"),
                "ortho_align_seq": tgt.get("align_seq"),
                "ungapped_seq": (tgt.get("align_seq") or "").replace("-", ""),
                "homology_type": h.get("type"),
            }
        )
    return kept


def expand_layer2_orthologs(conn: sqlite3.Connection, workers: int = 6) -> dict[str, int]:
    """Expand Tier 1 Ensembl-mapped targets into pocket-filtered 18-crop orthologs and Layer 2 DTI pairs."""
    supported_taxa = tuple(SOURCE_TAXON_TO_ENSEMBL_SLUG.keys())
    placeholders = ",".join("?" for _ in supported_taxa)
    rows = conn.execute(
        f"""
        SELECT DISTINCT t.target_id, t.gene_symbol, t.taxon_id, t.gene_id, t.pocket_residues, t.species_name
        FROM targets t
        JOIN interactions i ON t.target_id = i.target_id
        WHERE t.taxon_id IN ({placeholders})
          AND t.gene_id IS NOT NULL
          AND i.confidence_tier IN ('Tier1_Structural', 'Tier1_Biophysical')
        ORDER BY t.target_id
        """,
        supported_taxa,
    ).fetchall()

    slugs = list(ENSEMBL_SPECIES_TO_TAXON.keys())
    print(f"  Querying Ensembl Plants Compara for {len(rows)} Tier-1 targets across {len(slugs)} crops (workers={workers})...", flush=True)

    def _query_one(r: sqlite3.Row) -> tuple[sqlite3.Row, list[dict[str, Any]], str | None]:
        src_slug = SOURCE_TAXON_TO_ENSEMBL_SLUG[r["taxon_id"]]
        gid = normalize_ensembl_gene_id(r["taxon_id"], r["gene_id"])
        c = APIClient(delay_sec=0.1)
        try:
            return r, fetch_ensembl_crop_orthologs(c, src_slug, gid, slugs), None
        except Exception as exc:
            return r, [], str(exc)

    fetched_results: list[tuple[sqlite3.Row, list[dict[str, Any]], str | None]] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_query_one, r) for r in rows]
        for done_i, fut in enumerate(as_completed(futs), 1):
            fetched_results.append(fut.result())
            if done_i % 20 == 0 or done_i == len(rows):
                print(f"  Ensembl Compara fetched: {done_i}/{len(rows)}", flush=True)

    fetched_results.sort(key=lambda x: x[0]["target_id"])

    stats = {"targets_queried": 0, "orthologs_high": 0, "orthologs_medium": 0, "orthologs_excluded": 0, "layer2_pairs": 0}
    ortho_counter = 0
    pair_counter = 0

    conn.execute("DELETE FROM ortholog_interactions")
    conn.execute("DELETE FROM orthologs")

    for row, orthos, err in fetched_results:
        tid = row["target_id"]
        gene = row["gene_symbol"]
        gid = row["gene_id"]
        pocket_tokens = json.loads(row["pocket_residues"]) if row["pocket_residues"] else []
        stats["targets_queried"] += 1
        if err:
            print(f"  [WARN] Ensembl lookup failed for {tid} ({gene}/{gid}): {err}", flush=True)
            continue

        tier1_ints = conn.execute(
            """
            SELECT interaction_id, elicitor_id, activity_label
            FROM interactions
            WHERE target_id = ?
              AND confidence_tier IN ('Tier1_Structural', 'Tier1_Biophysical')
            """,
            (tid,),
        ).fetchall()

        kept_for_target = 0
        for o in orthos:
            sp_name, tax_id = ENSEMBL_SPECIES_TO_TAXON[o["species_slug"]]
            metrics = compute_pocket_conservation_from_aligned_pair(
                o["ref_align_seq"],
                o["ortho_align_seq"],
                pocket_tokens,
            )
            conf = metrics["transfer_confidence"]
            if conf == "High":
                stats["orthologs_high"] += 1
            elif conf == "Medium":
                stats["orthologs_medium"] += 1
            else:
                stats["orthologs_excluded"] += 1

            ortho_counter += 1
            oid = f"ETDB_O{ortho_counter:05d}"
            conn.execute(
                """
                INSERT INTO orthologs (
                    ortholog_id, source_target_id, species_name, taxon_id, gene_id,
                    uniprot_id, sequence, global_seq_identity, pocket_seq_identity,
                    key_residues_conserved, pocket_rmsd_angstrom, alphafold_id,
                    transfer_confidence, ortholog_method
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    oid,
                    tid,
                    sp_name,
                    tax_id,
                    o["gene_id"],
                    o["protein_id"],
                    o["ungapped_seq"],
                    metrics["global_seq_identity"],
                    metrics["pocket_seq_identity"],
                    metrics["key_residues_conserved"],
                    None,
                    None,
                    conf,
                    f"EnsemblPlantsCompara_{o['homology_type']}+PocketMap",
                ),
            )

            if conf in {"High", "Medium"}:
                kept_for_target += 1
                cluster_id = f"CLUST_{tid}"
                for it in tier1_ints:
                    pair_counter += 1
                    oi_id = f"ETDB_OI{pair_counter:06d}"
                    conn.execute(
                        """
                        INSERT INTO ortholog_interactions (
                            ortholog_interaction_id, source_interaction_id, ortholog_id,
                            elicitor_id, inherited_label, transfer_confidence, protein_cluster_id
                        ) VALUES (?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            oi_id,
                            it["interaction_id"],
                            oid,
                            it["elicitor_id"],
                            it["activity_label"],
                            conf,
                            cluster_id,
                        ),
                    )
                    stats["layer2_pairs"] += 1

        if orthos:
            print(
                f"  [OK] {tid} {gene:<10s} ({gid}) -> {len(orthos):3d} raw | {kept_for_target:3d} passed (pocket={len(pocket_tokens)})",
                flush=True,
            )

    conn.commit()
    return stats


def build_leakage_free_splits(conn: sqlite3.Connection) -> dict[str, dict[str, int]]:
    """Create deterministic Cold-Target (by gene family) and Cold-Scaffold splits for Layer 1."""
    conn.execute("DELETE FROM benchmark_splits")
    rows = conn.execute(
        """
        SELECT i.interaction_id, t.target_id, t.gene_symbol, e.chemical_class,
               COALESCE(e.canonical_smiles, e.active_smiles) AS smi
        FROM interactions i
        JOIN targets t ON i.target_id = t.target_id
        JOIN elicitors e ON i.elicitor_id = e.elicitor_id
        ORDER BY i.interaction_id
        """
    ).fetchall()

    def family_cluster(gene: str) -> str:
        g = gene.upper()
        for prefix in ("NPR", "LECRK", "UGT", "GH3", "PYL", "PYR", "GST", "MAPK", "MPK", "MKK", "CPK", "WRKY", "JOX", "MES"):
            if prefix in g:
                return f"FAM_{prefix}"
        if g == "DORN1":
            return "FAM_LECRK"
        return f"FAM_{g}"

    clusters = sorted({family_cluster(r["gene_symbol"]) for r in rows})
    n_c = len(clusters)
    cluster_to_fold: dict[str, str] = {}
    for idx, cl in enumerate(clusters):
        frac = idx / max(1, n_c)
        cluster_to_fold[cl] = "train" if frac < 0.70 else ("val" if frac < 0.85 else "test")

    chem_classes = sorted({r["chemical_class"] for r in rows})
    n_s = len(chem_classes)
    chem_to_fold: dict[str, str] = {}
    for idx, cc in enumerate(chem_classes):
        frac = idx / max(1, n_s)
        chem_to_fold[cc] = "train" if frac < 0.70 else ("val" if frac < 0.85 else "test")

    split_counts: dict[str, dict[str, int]] = {"cold_target": {}, "cold_scaffold": {}}
    for r in rows:
        cl = family_cluster(r["gene_symbol"])
        ct_fold = cluster_to_fold[cl]
        cs_fold = chem_to_fold[r["chemical_class"]]
        conn.execute(
            """
            INSERT INTO benchmark_splits (interaction_id, split_scheme, fold_name, protein_cluster_id, scaffold_smiles)
            VALUES (?, 'cold_target', ?, ?, ?)
            """,
            (r["interaction_id"], ct_fold, cl, r["chemical_class"]),
        )
        conn.execute(
            """
            INSERT INTO benchmark_splits (interaction_id, split_scheme, fold_name, protein_cluster_id, scaffold_smiles)
            VALUES (?, 'cold_scaffold', ?, ?, ?)
            """,
            (r["interaction_id"], cs_fold, cl, r["chemical_class"]),
        )
        split_counts["cold_target"][ct_fold] = split_counts["cold_target"].get(ct_fold, 0) + 1
        split_counts["cold_scaffold"][cs_fold] = split_counts["cold_scaffold"].get(cs_fold, 0) + 1

    conn.commit()
    return split_counts


def main() -> int:
    parser = argparse.ArgumentParser(description="Expand Layer 2 pocket-aware 18-crop orthologs & ML splits.")
    parser.add_argument("--skip-orthologs", action="store_true", help="Only rebuild ML splits.")
    parser.add_argument("--workers", type=int, default=6, help="Concurrent Ensembl Plants workers.")
    args = parser.parse_args()

    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row

    ortho_stats = {}
    if not args.skip_orthologs:
        print("[1/3] Expanding Layer 1 Tier-1 targets across 18 crop genomes (Ensembl Plants Compara)...", flush=True)
        ortho_stats = expand_layer2_orthologs(conn, workers=args.workers)

    print("\n[2/3] Building leakage-free Cold-Target (family-clustered) & Cold-Scaffold splits...", flush=True)
    split_counts = build_leakage_free_splits(conn)

    print("\n[3/3] Exporting Layer 2 orthologs & benchmark splits...", flush=True)
    export_view_to_tsv(conn, "orthologs", ROOT / "data" / "processed" / "layer2_crop_orthologs.tsv")
    export_view_to_tsv(
        conn, "ortholog_interactions", ROOT / "data" / "processed" / "layer2_ortholog_interactions.tsv"
    )
    export_view_to_tsv(conn, "benchmark_splits", ROOT / "data" / "benchmarks" / "layer1_benchmark_splits.tsv")

    report = {
        "ortholog_expansion": ortho_stats,
        "ml_splits": split_counts,
        "db_summary": summarize_db(conn),
    }
    (ROOT / "data" / "processed" / "pipeline03_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 03 Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
