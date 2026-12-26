#!/usr/bin/env python3
"""Pipeline 10: Publication-grade v1.1 scientific purification of EliTargetDB.

Fixes all 5 categories uncovered by forensic audit:
  1. Corrects 3 mismatched Curated_Seed PMIDs + 3 journal typos (verified live via PubMed).
  2. Purges heavy metal ions, crystallization buffers, generic enzyme cofactors (UDP/HEM/SAH/FAD/etc.),
     and non-immune medicinal-plant / ConA seed-lectin PDB entries from Layer 1.
  3. Purges mammalian drug-discovery surrogate assays (HRP, soybean LOX, maize CK2a)
     and cross-database ChEMBL/PubChem duplicates.
  4. Assigns distinct verified parent InChIKeys to all 6 prodrugs and merges duplicate InChIKey elicitors.
  5. Purges tiny (<50 aa) and ambiguous-residue (X/B/Z/U/*) sequences from Layer 0 `candidate_targets`.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.db import export_view_to_tsv, summarize_db

# Verified PubMed corrections for Curated_Seed records
SEED_CITATION_FIXES: list[tuple[str, str | None, str | None, str]] = [
    # (interaction_id, verified_pmid, verified_doi, corrected_citation_short)
    ("ETDB_I0006", "32788727", "10.1038/s41586-020-2596-y", "Wang et al., Nature 2020"),
    ("ETDB_I0009", "20621100", "10.1016/j.febslet.2010.07.018", "Tripathi et al., FEBS Lett 2010"),
    ("ETDB_I0023", "27007252", "10.1371/journal.ppat.1005518", "Choi et al., PLoS Pathog 2016"),
    ("ETDB_I0024", "27007252", "10.1371/journal.ppat.1005518", "Choi et al., PLoS Pathog 2016"),
    ("ETDB_I0025", "27007252", "10.1371/journal.ppat.1005518", "Choi et al., PLoS Pathog 2016"),
    ("ETDB_I0026", "24004003", "10.1111/tpj.12257", "Moreau et al., Plant J 2013"),
    ("ETDB_I0027", "25584724", "10.1094/MPMI-09-14-0259-R", "Tian et al., Mol Plant Microbe Interact 2015"),
    ("ETDB_I0028", "22662252", "10.1371/journal.pone.0037937", "Chen et al., PLoS One 2012"),
    ("ETDB_I0029", "11169191", "10.1046/j.1365-313x.2001.00952.x", "Yoshioka et al., Plant J 2001"),
    # Isotianil J Pestic Sci 2011 is not PubMed-indexed; remove wrong 2023 Food Safety report PMID
    ("ETDB_I0032", None, None, "Ogava et al., J Pestic Sci 2011; Toquin et al., 2012"),
]

# Verified distinct PARENT InChIKeys for the 6 canonical prodrugs (from PubChem PUG-REST)
PRODRUG_PARENT_INCHIKEYS: dict[str, tuple[str, str]] = {
    "ETDB_E0002": ("OSWPMRLSEDHDFF-UHFFFAOYSA-N", "C8H8O3"),      # Methyl salicylate (CID 4133)
    "ETDB_E0004": ("UELITFHSCLAHKR-UHFFFAOYSA-N", "C8H6N2OS2"),   # Acibenzolar-S-methyl / BTH (CID 86412)
    "ETDB_E0012": ("GEWDNTWNSAZUDX-KWKBKKAHSA-N", "C13H20O3"),    # Methyl jasmonate (CID 6427970)
    "ETDB_E0017": ("WHHIPMZEDGBUCC-UHFFFAOYSA-N", "C10H9NO3S"),   # Probenazole (CID 91587)
    "ETDB_E0019": ("OGIFKZQWPXIOGI-UHFFFAOYSA-N", "C11H10ClN3OS"),# Tiadinil (CID 7293434)
    "ETDB_E0021": ("WLPCAERCXQSYLQ-UHFFFAOYSA-N", "C11H5Cl2N3OS"),# Isotianil (CID 9796266)
}

# Crystallographic metal ions, buffers, diols & generic enzyme cofactors to remove from RCSB_PDB_Harvest
NON_ELICITOR_PDB_LIGAND_RE = re.compile(
    r"(^PDB_Ligand_(CD|LU|CAC|2HP|PDO|PGO|PG0|MRD|UDP|UPG|U2F|HEM|HEC|SAH|SAM|FAD|FMN|"
    r"NAD|NAP|NAI|NDP|ADP|AMP|ANP|ACP|GSH|GSS|PLP|PMP|AKG|IHP|IP6|ASC|COA|ACO|TPP|BTN|"
    r"BA|SR|CS|HG|PT|AU|GD|SM|EU|TB|HO|ER|YB|LA|CE|PR|ND|WO4|MO4|VO4|ARS|SGM|BCT|EPE)$)",
    re.IGNORECASE,
)

NON_ELICITOR_NAME_RE = re.compile(
    r"(cadmium ion|lutetium|cacodylate|dihydrogenphosphate|propandiol|propanediol|"
    r"protoporphyrin ix|uridine-5'-diphosphate|s-adenosyl-l-homocysteine|flavin-adenine dinucleotide|"
    r"phosphoaminophosphonic acid-adenylate|glutathione|pyridoxal-5'-phosphate|2-oxoglutaric acid|"
    r"inositol hexakisphosphate|ascorbic acid|digitoxigenin|bufalin|rebaudioside|isoquercetin|guaijaverin|astragalin|"
    r"5-bromo-4-chloro-1h-indol-3-yl)",
    re.IGNORECASE,
)

# Targets allowed to keep nucleotide second-messenger/DAMP ligands (ATP/ADP/AMP/APR/NAD)
IMMUNE_NUCLEOTIDE_TARGETS = {
    "DORN1", "P2K2", "At3g45430", "LecRK-I.8", "LecRK-VI.2",
    "EDS1", "PAD4", "SAG101", "ADR1", "At5g04720", "At5g66890", "At5g66900", "LOC_Os12g39620",
}

# Core model plants, major crops, and key hormone-signaling species retained in PDB harvest
CORE_IMMUNE_SPECIES: set[str] = {
    "Arabidopsis thaliana",
    "Arabidopsis",
    "Oryza sativa",
    "Oryza sativa subsp. japonica",
    "Oryza sativa subsp. indica",
    "Triticum aestivum",
    "Zea mays",
    "Hordeum vulgare",
    "Sorghum bicolor",
    "Nicotiana tabacum",
    "Nicotiana benthamiana",
    "Solanum lycopersicum",
    "Solanum tuberosum",
    "Glycine max",
    "Medicago truncatula",
    "Vitis vinifera",
    "Brassica napus",
    "Capsicum annuum",
    "Cucumis sativus",
    "Citrus sinensis",
    "Clarkia breweri",       # Landmark SAMT (salicylic acid methyltransferase, PDB 1M6E)
    "Striga hermonthica",    # Landmark strigolactone receptor ShHTL structures
}

# Mammalian drug-discovery surrogate / industrial plant enzyme targets to exclude
SURROGATE_TARGET_UNIPROTS: set[str] = {
    "P00433",  # Armoracia rusticana PRXC1A (horseradish peroxidase diagnostic surrogate)
    "K7N5L9",  # Raphanus sativus anionic peroxidase
    "P28523",  # Zea mays ACK2 (maize CK2 alpha used as human cancer CK2 surrogate)
    "P09186",  # Glycine max LOX1.3 (soybean lipoxygenase-3 used as human 15-LOX surrogate)
}


def export_processed_layer0_and_summary(conn: sqlite3.Connection, pdir: Path) -> None:
    """Re-export Layer 0 candidate_targets snapshots and final_database_summary.json to stay in sync with SQLite."""
    prio_rows = conn.execute(
        """
        SELECT uniprot_id, entry_name, reviewed, gene_symbol, protein_name, species_name, taxon_id,
               seq_length, in_layer1_validated, targetome_source, is_immune_related, is_hormone_related,
               is_negative_regulator_brake, druggable_family, elicitor_target_priority, priority_score,
               docking_ph, pdb_ids, alphafold_id, pfam_domains, sequence
        FROM candidate_targets
        WHERE elicitor_target_priority IN ('Priority_1_HighPotential', 'Priority_2_Druggable_Immune')
        ORDER BY priority_score DESC, reviewed DESC, uniprot_id
        """
    ).fetchall()
    tsv_cols = [c for c in prio_rows[0].keys() if c != "sequence"] if prio_rows else []
    with (pdir / "candidate_targets_priority.tsv").open("w", encoding="utf-8", newline="") as ft, (
        pdir / "candidate_targets_priority.fasta"
    ).open("w", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(tsv_cols)
        for r in prio_rows:
            w.writerow([r[c] for c in tsv_cols])
            ff.write(
                f">{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|{r['druggable_family']}|score={r['priority_score']}\n"
                f"{r['sequence']}\n"
            )

    full_cur = conn.execute(
        """
        SELECT uniprot_id, entry_name, reviewed, gene_symbol, protein_name, species_name, taxon_id,
               seq_length, in_layer1_validated, targetome_source, is_immune_related, is_hormone_related,
               is_negative_regulator_brake, druggable_family, elicitor_target_priority, priority_score,
               docking_ph, pdb_ids, alphafold_id, pfam_domains, sequence
        FROM candidate_targets
        ORDER BY priority_score DESC, reviewed DESC, uniprot_id
        """
    )
    n_full = 0
    with gzip.open(pdir / "candidate_targets_full.tsv.gz", "wt", encoding="utf-8", newline="") as ft, gzip.open(
        pdir / "candidate_targets_full.fasta.gz", "wt", encoding="utf-8"
    ) as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(tsv_cols)
        for r in full_cur:
            w.writerow([r[c] for c in tsv_cols])
            ff.write(
                f">{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|{r['druggable_family']}|score={r['priority_score']}\n"
                f"{r['sequence']}\n"
            )
            n_full += 1

    final_summary = summarize_db(conn)
    final_summary["version"] = "EliTargetDB v1.1"
    final_summary["dta_quantitative_count"] = conn.execute(
        "SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL"
    ).fetchone()[0]
    final_summary["layer2_by_label"] = {
        ("active" if r[0] == 1 else "true_negative"): r[1]
        for r in conn.execute("SELECT inherited_label, COUNT(*) FROM ortholog_interactions GROUP BY inherited_label")
    }
    final_summary["candidate_targets_total"] = n_full
    final_summary["candidate_targets_priority1"] = conn.execute(
        "SELECT COUNT(*) FROM candidate_targets WHERE elicitor_target_priority = 'Priority_1_HighPotential'"
    ).fetchone()[0]
    final_summary["candidate_targets_priority12"] = len(prio_rows)
    (pdir / "final_database_summary.json").write_text(
        json.dumps(final_summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    p07_report = {
        "candidate_targets_total": n_full,
        "priority_1_and_2_count": len(prio_rows),
        "immune_related_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_immune_related=1").fetchone()[0],
        "hormone_related_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_hormone_related=1").fetchone()[0],
        "negative_regulator_brake_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_negative_regulator_brake=1").fetchone()[0],
        "with_alphafold_id": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE alphafold_id IS NOT NULL").fetchone()[0],
        "with_pdb_id": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE pdb_ids IS NOT NULL").fetchone()[0],
        "overlap_with_layer1": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE in_layer1_validated=1").fetchone()[0],
        "by_priority": {
            r[0]: r[1]
            for r in conn.execute(
                "SELECT elicitor_target_priority, COUNT(*) FROM candidate_targets GROUP BY elicitor_target_priority ORDER BY COUNT(*) DESC"
            )
        },
        "by_druggable_family": {
            r[0]: r[1]
            for r in conn.execute(
                "SELECT druggable_family, COUNT(*) FROM candidate_targets GROUP BY druggable_family ORDER BY COUNT(*) DESC"
            )
        },
        "by_source": {
            r[0]: r[1]
            for r in conn.execute(
                "SELECT targetome_source, COUNT(*) FROM candidate_targets GROUP BY targetome_source ORDER BY COUNT(*) DESC"
            )
        },
        "top_12_species": {
            r[0]: r[1]
            for r in conn.execute(
                "SELECT species_name, COUNT(*) FROM candidate_targets GROUP BY species_name ORDER BY COUNT(*) DESC LIMIT 12"
            )
        },
        "db_summary": summarize_db(conn),
    }
    (pdir / "pipeline07_targetome_report.json").write_text(
        json.dumps(p07_report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def main() -> int:
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON;")

    before = summarize_db(conn)
    before["dta_quantitative"] = conn.execute("SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL").fetchone()[0]
    before["candidate_targets"] = conn.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0]

    audit: dict[str, Any] = {"before": before, "actions": {}}

    # ------------------------------------------------------------------
    # 1. Fix Curated_Seed PMIDs, DOIs & journal citation strings
    # ------------------------------------------------------------------
    fixed_seed = 0
    for iid, pmid, doi, cite in SEED_CITATION_FIXES:
        cur = conn.execute(
            "UPDATE interactions SET pmid = ?, doi = ?, citation_short = ?, curation_status = 'expert_verified' WHERE interaction_id = ?",
            (pmid, doi, cite, iid),
        )
        fixed_seed += cur.rowcount
    audit["actions"]["seed_citations_corrected"] = fixed_seed
    print(f"[1/5] Corrected {fixed_seed} Curated_Seed PMID/DOI/citation entries.")

    # ------------------------------------------------------------------
    # 2. Purify RCSB_PDB_Harvest: remove metal ions, buffers, generic cofactors,
    #    and non-immune medicinal-plant / ConA seed-lectin PDB records
    # ------------------------------------------------------------------
    pdb_rows = conn.execute(
        """
        SELECT i.interaction_id, t.target_id, t.gene_symbol, t.species_name, t.protein_name,
               e.elicitor_id, e.name AS lig_name, e.chemical_class
        FROM interactions i
        JOIN targets t ON i.target_id = t.target_id
        JOIN elicitors e ON i.elicitor_id = e.elicitor_id
        WHERE i.data_source = 'RCSB_PDB_Harvest'
        """
    ).fetchall()

    pdb_remove_ids: list[str] = []
    pdb_reasons: dict[str, int] = {"non_core_species": 0, "ion_buffer_cofactor": 0, "generic_nucleotide_non_receptor": 0}
    for r in pdb_rows:
        iid = r["interaction_id"]
        sp = r["species_name"]
        gene = r["gene_symbol"]
        cclass = r["chemical_class"] or ""
        lname = r["lig_name"] or ""
        pname = (r["protein_name"] or "").lower()

        if sp not in CORE_IMMUNE_SPECIES:
            pdb_remove_ids.append(iid)
            pdb_reasons["non_core_species"] += 1
            continue

        # Remove seed lectins / ConA even if in soybean/etc.
        if "concanavalin" in pname or "seed lectin" in pname:
            pdb_remove_ids.append(iid)
            pdb_reasons["non_core_species"] += 1
            continue

        # Check generic nucleotide ligands (ATP/ADP/AMP/NAD) on non-nucleotide-receptor enzymes
        if (
            cclass in {"Purine nucleotide", "Dinucleotide", "PDB_Ligand_ADP", "PDB_Ligand_AMP", "PDB_Ligand_ANP", "PDB_Ligand_ACP"}
            and gene not in IMMUNE_NUCLEOTIDE_TARGETS
        ):
            pdb_remove_ids.append(iid)
            pdb_reasons["generic_nucleotide_non_receptor"] += 1
            continue

        if NON_ELICITOR_PDB_LIGAND_RE.search(cclass) or NON_ELICITOR_NAME_RE.search(lname):
            # Preserve EDS1/PAD4/SAG101/ADR1/NRG1 nucleotide second-messenger complexes
            if gene in IMMUNE_NUCLEOTIDE_TARGETS and cclass in {"PDB_Ligand_ADP", "PDB_Ligand_AMP", "PDB_Ligand_APR", "PDB_Ligand_A1D8A", "PDB_Ligand_RIA", "PDB_Ligand_A1L15"}:
                continue
            pdb_remove_ids.append(iid)
            pdb_reasons["ion_buffer_cofactor"] += 1

    for iid in pdb_remove_ids:
        conn.execute("DELETE FROM ortholog_interactions WHERE source_interaction_id = ?", (iid,))
        conn.execute("DELETE FROM benchmark_splits WHERE interaction_id = ?", (iid,))
        conn.execute("DELETE FROM interactions WHERE interaction_id = ?", (iid,))
    audit["actions"]["pdb_interactions_purged"] = len(pdb_remove_ids)
    audit["actions"]["pdb_purge_breakdown"] = pdb_reasons
    print(f"[2/5] Purged {len(pdb_remove_ids)} noisy RCSB_PDB_Harvest records: {pdb_reasons}")

    # ------------------------------------------------------------------
    # 3. Purify ChEMBL & PubChem_BioAssay: remove mammalian surrogate assays
    #    and cross-database duplicates (keeping ChEMBL when mirrored in PubChem BioAssay)
    # ------------------------------------------------------------------
    surrogate_tids = [
        r[0]
        for r in conn.execute(
            f"SELECT target_id FROM targets WHERE uniprot_id IN ({','.join('?' * len(SURROGATE_TARGET_UNIPROTS))})",
            tuple(SURROGATE_TARGET_UNIPROTS),
        )
    ]
    surrogate_ints = 0
    for tid in surrogate_tids:
        surrogate_ints += conn.execute("SELECT COUNT(*) FROM interactions WHERE target_id = ?", (tid,)).fetchone()[0]
        conn.execute("DELETE FROM ortholog_interactions WHERE ortholog_id IN (SELECT ortholog_id FROM orthologs WHERE source_target_id = ?)", (tid,))
        conn.execute("DELETE FROM orthologs WHERE source_target_id = ?", (tid,))
        conn.execute("DELETE FROM benchmark_splits WHERE interaction_id IN (SELECT interaction_id FROM interactions WHERE target_id = ?)", (tid,))
        conn.execute("DELETE FROM interactions WHERE target_id = ?", (tid,))
    audit["actions"]["surrogate_assay_interactions_purged"] = surrogate_ints

    # ------------------------------------------------------------------
    # 4. Fix 6 prodrug parent InChIKeys & merge duplicate InChIKey elicitors
    # ------------------------------------------------------------------
    for eid, (parent_ikey, parent_formula) in PRODRUG_PARENT_INCHIKEYS.items():
        conn.execute(
            "UPDATE elicitors SET inchikey = ?, molecular_formula = ? WHERE elicitor_id = ?",
            (parent_ikey, parent_formula, eid),
        )

    dup_groups = conn.execute(
        "SELECT inchikey, GROUP_CONCAT(elicitor_id) AS eids FROM elicitors WHERE inchikey IS NOT NULL GROUP BY inchikey HAVING COUNT(*) > 1"
    ).fetchall()
    merged_elicitors = 0
    dedup_interactions = 0
    for grp in dup_groups:
        eids = sorted(grp["eids"].split(","))
        keep_eid = eids[0]
        for drop_eid in eids[1:]:
            # Repoint interactions from drop_eid -> keep_eid (or delete if exact (target, keep_eid, metric_type) exists!)
            for it in conn.execute("SELECT interaction_id, target_id, metric_type, data_source FROM interactions WHERE elicitor_id = ?", (drop_eid,)).fetchall():
                exists = conn.execute(
                    "SELECT interaction_id, data_source FROM interactions WHERE target_id = ? AND elicitor_id = ? AND metric_type = ?",
                    (it["target_id"], keep_eid, it["metric_type"]),
                ).fetchone()
                if exists:
                    # Prefer keeping ChEMBL / Curated_Seed over mirrored PubChem_BioAssay duplicate
                    conn.execute("DELETE FROM ortholog_interactions WHERE source_interaction_id = ?", (it["interaction_id"],))
                    conn.execute("DELETE FROM benchmark_splits WHERE interaction_id = ?", (it["interaction_id"],))
                    conn.execute("DELETE FROM interactions WHERE interaction_id = ?", (it["interaction_id"],))
                    dedup_interactions += 1
                else:
                    conn.execute("UPDATE interactions SET elicitor_id = ? WHERE interaction_id = ?", (keep_eid, it["interaction_id"]))
            conn.execute("UPDATE ortholog_interactions SET elicitor_id = ? WHERE elicitor_id = ?", (keep_eid, drop_eid))
            conn.execute("UPDATE elicitors SET active_metabolite_id = ? WHERE active_metabolite_id = ?", (keep_eid, drop_eid))
            conn.execute("DELETE FROM elicitors WHERE elicitor_id = ?", (drop_eid,))
            merged_elicitors += 1

    # Also remove cross-source duplicate interactions on same (target_id, elicitor_id, metric_type) between ChEMBL & PubChem_BioAssay
    cross_dups = conn.execute(
        """
        SELECT i1.interaction_id
        FROM interactions i1
        JOIN interactions i2
          ON i1.target_id = i2.target_id
         AND i1.elicitor_id = i2.elicitor_id
         AND i1.metric_type = i2.metric_type
        WHERE i1.data_source = 'PubChem_BioAssay'
          AND i2.data_source = 'ChEMBL'
        """
    ).fetchall()
    for (iid,) in cross_dups:
        conn.execute("DELETE FROM ortholog_interactions WHERE source_interaction_id = ?", (iid,))
        conn.execute("DELETE FROM benchmark_splits WHERE interaction_id = ?", (iid,))
        conn.execute("DELETE FROM interactions WHERE interaction_id = ?", (iid,))
        dedup_interactions += 1

    # Prune orphaned targets & orphaned non-prodrug elicitors
    orphan_targets = conn.execute(
        "SELECT target_id FROM targets WHERE target_id NOT IN (SELECT DISTINCT target_id FROM interactions)"
    ).fetchall()
    for (tid,) in orphan_targets:
        conn.execute("DELETE FROM ortholog_interactions WHERE ortholog_id IN (SELECT ortholog_id FROM orthologs WHERE source_target_id = ?)", (tid,))
        conn.execute("DELETE FROM orthologs WHERE source_target_id = ?", (tid,))
        conn.execute("DELETE FROM targets WHERE target_id = ?", (tid,))

    orphan_elicitors = conn.execute(
        """
        SELECT elicitor_id FROM elicitors
        WHERE is_prodrug = 0
          AND elicitor_id NOT IN (SELECT DISTINCT elicitor_id FROM interactions)
          AND elicitor_id NOT IN (SELECT DISTINCT active_metabolite_id FROM elicitors WHERE active_metabolite_id IS NOT NULL)
        """
    ).fetchall()
    for (eid,) in orphan_elicitors:
        conn.execute("DELETE FROM elicitors WHERE elicitor_id = ?", (eid,))

    audit["actions"]["duplicate_elicitors_merged"] = merged_elicitors
    audit["actions"]["cross_source_duplicate_interactions_removed"] = dedup_interactions
    audit["actions"]["orphan_targets_pruned"] = len(orphan_targets)
    audit["actions"]["orphan_elicitors_pruned"] = len(orphan_elicitors)
    print(
        f"[3/5] Purged {surrogate_ints} surrogate-assay rows, merged {merged_elicitors} duplicate elicitors, "
        f"removed {dedup_interactions} cross-source duplicates, pruned {len(orphan_targets)} orphan targets & {len(orphan_elicitors)} orphan elicitors."
    )

    # ------------------------------------------------------------------
    # 5. Purify Layer 0 `candidate_targets`: drop <50 aa fragments & ambiguous residues
    # ------------------------------------------------------------------
    bad_cand = conn.execute(
        "SELECT COUNT(*) FROM candidate_targets WHERE seq_length < 50 OR sequence GLOB '*[XBZU*]*'"
    ).fetchone()[0]
    conn.execute("DELETE FROM candidate_targets WHERE seq_length < 50 OR sequence GLOB '*[XBZU*]*'")
    # Refresh in_layer1_validated flag after Layer 1 cleanup
    conn.execute("UPDATE candidate_targets SET in_layer1_validated = 0")
    conn.execute(
        "UPDATE candidate_targets SET in_layer1_validated = 1 WHERE uniprot_id IN (SELECT uniprot_id FROM targets WHERE uniprot_id IS NOT NULL)"
    )
    audit["actions"]["layer0_fragments_and_ambiguous_purged"] = bad_cand
    print(f"[4/5] Purged {bad_cand} tiny (<50 aa) or ambiguous-AA sequences from Layer 0 `candidate_targets`.")

    conn.commit()

    # Re-export Layer 1 & Layer 2 processed TSVs
    pdir = ROOT / "data" / "processed"
    for view_name, fname in [
        ("targets", "targets.tsv"),
        ("elicitors", "elicitors.tsv"),
        ("v_ai_core_dataset", "ai_core_dataset.tsv"),
        ("v_docking_gold_candidates", "docking_gold_candidates.tsv"),
        ("v_dta_quantitative", "dta_quantitative_dataset.tsv"),
        ("orthologs", "layer2_crop_orthologs.tsv"),
        ("ortholog_interactions", "layer2_ortholog_interactions.tsv"),
    ]:
        export_view_to_tsv(conn, view_name, pdir / fname)

    export_processed_layer0_and_summary(conn, pdir)

    after = summarize_db(conn)
    after["dta_quantitative"] = conn.execute("SELECT COUNT(*) FROM interactions WHERE p_activity IS NOT NULL").fetchone()[0]
    after["candidate_targets"] = conn.execute("SELECT COUNT(*) FROM candidate_targets").fetchone()[0]
    after["candidate_priority1"] = conn.execute(
        "SELECT COUNT(*) FROM candidate_targets WHERE elicitor_target_priority = 'Priority_1_HighPotential'"
    ).fetchone()[0]
    audit["after"] = after

    (pdir / "v1_1_purification_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n[5/5] === EliTargetDB v1.1 Purification Audit Summary ===")
    print(json.dumps(audit, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
