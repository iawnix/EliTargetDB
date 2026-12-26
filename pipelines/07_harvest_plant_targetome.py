#!/usr/bin/env python3
"""Pipeline 07: Harvest the full Viridiplantae Swiss-Prot proteome (~42k) + 7-Crop Immune Targetome (~14k)
from UniProtKB stream API, classify druggable immune families & negative-regulator brakes,
populate Layer 0 `candidate_targets` in SQLite, and export FASTA/TSV screening libraries."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import sqlite3
import sys
import time
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.db import SCHEMA_PATH, summarize_db

UNIPROT_FIELDS = ",".join(
    [
        "accession",
        "id",
        "reviewed",
        "protein_name",
        "gene_names",
        "organism_name",
        "organism_id",
        "length",
        "sequence",
        "cc_subcellular_location",
        "xref_pdb",
        "xref_alphafolddb",
        "xref_pfam",
        "xref_interpro",
        "go_p",
        "go_f",
        "keyword",
    ]
)

QUERY_SWISSPROT_PLANTS = "taxonomy_id:33090 AND reviewed:true"
QUERY_CROP7_IMMUNE = (
    "(taxonomy_id:3702 OR taxonomy_id:39947 OR taxonomy_id:4565 OR taxonomy_id:4577 "
    "OR taxonomy_id:4081 OR taxonomy_id:4097 OR taxonomy_id:3847) "
    "AND (go:0006952 OR go:0045087 OR go:0009627 OR go:0009751 OR go:0009753 OR go:0009814 OR keyword:KW-0609)"
)

IMMUNE_RE = re.compile(
    r"(defense response|defence response|immune|immunity|systemic acquired resistance|"
    r"pathogen|disease resistance|hypersensitive response|salicylic acid|jasmonic acid|"
    r"jasmonate|phytoalexin|callose|elicitor|chitin|pattern[- ]triggered|effector[- ]triggered|"
    r"fungus|bacterium|virus|oomycete|herbivor|wounding|pr-?1|npr[134]|eds1|pad4|sag101|adr1|nrg1|"
    r"fls2|bak1|cerk1|bik1|cpk28|lecrk|dorn1|wrky)",
    re.IGNORECASE,
)

HORMONE_RE = re.compile(
    r"(salicylic acid|salicylate|jasmonic acid|jasmonate|ethylene|abscisic acid|cytokinin|"
    r"brassinosteroid|gibberellin|auxin|strigolactone|pipecolic acid|phytohormone|"
    r"hormone[- ]mediated|pyr1|pyl\d|coi1|jaz\d|tir1|gid1|d14|bri1|ahk[234]|acs\d|ein[23])",
    re.IGNORECASE,
)

# Druggable "immune brake" / negative regulator signals (Pfam domain + explicit GO/gene)
BRAKE_PFAMS: set[str] = {
    "PF00201",  # UDP-glycosyltransferases (UGT76B1 / UGT74F1 / UGT74F2)
    "PF00481",  # PP2C phosphatases (PP2CA / ABI1 / ABI2 / HAB1)
    "PF00782",  # Dual-specificity MAPK phosphatases (MKP1 / MKP2)
    "PF04564",  # U-box E3 ubiquitin ligases (PUB12 / PUB13 / PUB22)
    "PF00850",  # Histone deacetylases (HDA6 / HDA19)
    "PF02373",  # JmjC histone demethylases (JMJ14 / REF6)
    "PF03094",  # MLO susceptibility proteins
    "PF03083",  # SWEET sugar transporter S-genes
    "PF09265",  # Cytokinin dehydrogenase (CKX)
}

BRAKE_EXPLICIT_RE = re.compile(
    r"(negative regulation of defense|negative regulation of immune|"
    r"negative regulation of systemic acquired resistance|negative regulation of innate immune|"
    r"\bcpk28\b|\bcyp707a|\bjox\d|\bugt76b1\b|\bugt74f[12]\b|\bmkp[12]\b|\bpub(12|13|22|23|24)\b)",
    re.IGNORECASE,
)

# Authoritative Pfam domain sets for zero-crosstalk structural family classification
PFAM_KINASE = {"PF00069", "PF07714"}
PFAM_PRR_ECTO = {
    "PF01476", "PF23472",  # LysM (CERK1, LYK3)
    "PF00139",             # Legume lectin (DORN1/P2K1, P2K2, LecRK)
    "PF11721", "PF12819",  # Malectin / Malectin-like (IOS1, IGP1, FERONIA)
    "PF01657",             # DUF26 / Stress-antifung (CRKs)
    "PF13947", "PF14380",  # Wall-associated kinase (WAK)
    "PF01453", "PF00954",  # B_lectin / S-domain RLK
    "PF00560", "PF13855", "PF08263",  # LRR (when paired with kinase = LRR-RLK)
}
PFAM_NLR_IMMUNE = {"PF00931", "PF01582", "PF05659", "PF18117"}  # NB-ARC, TIR, RPW8, EDS1/PAD4 EP
PFAM_HORMONE_RECEPTOR = {"PF12313", "PF10604", "PF18511", "PF18791"}  # NPR_C, PYL/PYR, COI1/TIR1
PFAM_DISORDERED_JAZ = {"PF06200", "PF09425"}  # TIFY / Jas intrinsically disordered co-repressors
PFAM_UGT = {"PF00201"}
PFAM_PHOSPHATASE = {"PF00481", "PF00782", "PF00102", "PF00149"}
PFAM_EPIGENETIC = {"PF00850", "PF02373", "PF00856", "PF00583"}
PFAM_E3_UBIQUITIN = {"PF04564", "PF00632", "PF00097", "PF13639", "PF13920", "PF02207", "PF00646", "PF00888"}
PFAM_HISTIDINE_KINASE = {"PF00512", "PF02518"}
PFAM_OXIDOREDUCTASE = {
    "PF00067", "PF03171", "PF00199", "PF00141", "PF00305",
    "PF00743", "PF01794", "PF08022", "PF01565", "PF09265",
}
PFAM_HYDROLASE = {"PF00561", "PF07859", "PF12697", "PF00182", "PF00704", "PF00332"}
PFAM_METABOLIC_ENZYME = {"PF00152", "PF03321", "PF00425", "PF00155", "PF00043", "PF02798", "PF02458"}
PFAM_TRANSPORTER = {"PF03094", "PF03083", "PF00005", "PF01061"}
PFAM_TF = {"PF03106", "PF00170", "PF07716", "PF00847", "PF02365", "PF00249"}


def parse_pfam_set(pfam_raw: str) -> set[str]:
    return {tok.strip().upper() for tok in pfam_raw.split(";") if tok.strip().upper().startswith("PF")}


def classify_candidate_protein(row: dict[str, str]) -> dict[str, Any]:
    """Assign druggable family (Pfam-first, zero text crosstalk), immune/hormone/brake flags, and priority score."""
    pname = row.get("Protein names") or ""
    gnames = row.get("Gene Names") or ""
    go_p = row.get("Gene Ontology (biological process)") or ""
    go_f = row.get("Gene Ontology (molecular function)") or ""
    kw = row.get("Keywords") or ""
    subloc = row.get("Subcellular location [CC]") or ""
    pfam_raw = row.get("Pfam") or ""
    pfams = parse_pfam_set(pfam_raw)

    full_txt = f"{pname} {gnames} {go_p} {go_f} {kw}"
    # Use ONLY protein_name (not GO binding partner text) for fallback text classification
    pl = pname.lower()

    is_immune = 1 if IMMUNE_RE.search(full_txt) else 0
    is_hormone = 1 if HORMONE_RE.search(full_txt) else 0
    is_brake = 1 if (bool(pfams & BRAKE_PFAMS) or bool(BRAKE_EXPLICIT_RE.search(full_txt))) else 0

    # Pfam-first deterministic family classification (eliminates GO-partner crosstalk like PP2CA/SNC1/CRY2)
    if pfams & PFAM_NLR_IMMUNE:
        family = "NLR_Immune_Receptor"
    elif (pfams & PFAM_KINASE) and (pfams & PFAM_PRR_ECTO):
        family = "PRR_RLK_RLP"
    elif pfams & PFAM_HORMONE_RECEPTOR:
        family = "Phytohormone_Receptor_Complex"
    elif (pfams & PFAM_DISORDERED_JAZ) and not (pfams & (PFAM_KINASE | PFAM_HYDROLASE | PFAM_OXIDOREDUCTASE)):
        family = "Disordered_CoRepressor_JAZ"
    elif pfams & PFAM_UGT:
        family = "UGT_Glycosyltransferase"
    elif pfams & PFAM_PHOSPHATASE:
        family = "Phosphatase_PP2C_MKP"
    elif (pfams & PFAM_KINASE) or (pfams & PFAM_HISTIDINE_KINASE):
        family = "Signaling_Kinase_MAPK_CDPK"
    elif pfams & PFAM_EPIGENETIC:
        family = "Epigenetic_Regulator"
    elif pfams & PFAM_E3_UBIQUITIN:
        family = "Ubiquitin_E3_Proteasome"
    elif pfams & PFAM_OXIDOREDUCTASE:
        family = "Oxidoreductase_Redox_CYP"
    elif pfams & PFAM_HYDROLASE:
        family = "Hydrolase_Esterase"
    elif pfams & PFAM_METABOLIC_ENZYME:
        family = "Metabolic_Enzyme"
    elif pfams & PFAM_TRANSPORTER:
        family = "Transporter_Channel"
    elif pfams & PFAM_TF:
        family = "Transcription_Factor"
    else:
        # Clean fallback using protein_name ONLY (never GO molecular function binding partners)
        if any(k in pl for k in ("receptor-like protein kinase", "receptor kinase", "lectin-domain containing receptor", "lysm domain receptor", "lrr receptor-like")):
            family = "PRR_RLK_RLP"
        elif any(k in pl for k in ("disease resistance protein", "tir-nbs-lrr", "cc-nbs-lrr", "rpw8")):
            family = "NLR_Immune_Receptor"
        elif any(k in pl for k in ("glycosyltransferase", "glucosyltransferase")):
            family = "UGT_Glycosyltransferase"
        elif any(k in pl for k in ("protein phosphatase 2c", "mapk phosphatase", "protein phosphatase")):
            family = "Phosphatase_PP2C_MKP"
        elif any(k in pl for k in ("mitogen-activated protein kinase", "calcium-dependent protein kinase", "protein kinase", "histidine kinase")):
            family = "Signaling_Kinase_MAPK_CDPK"
        elif any(k in pl for k in ("regulatory protein npr", "abscisic acid receptor", "coronatine-insensitive", "gibberellin receptor", "strigolactone")):
            family = "Phytohormone_Receptor_Complex"
        elif any(k in pl for k in ("ubiquitin-protein ligase", "u-box", "f-box")):
            family = "Ubiquitin_E3_Proteasome"
        elif any(k in pl for k in ("histone deacetylase", "histone methyltransferase", "lysine-specific demethylase")):
            family = "Epigenetic_Regulator"
        elif any(k in pl for k in ("esterase", "hydrolase", "chitinase", "glucanase", "peptidase", "protease", "lipase")):
            family = "Hydrolase_Esterase"
        elif any(k in pl for k in ("cytochrome p450", "catalase", "peroxidase", "lipoxygenase", "dioxygenase", "monooxygenase", "oxidoreductase", "dehydrogenase", "reductase")):
            family = "Oxidoreductase_Redox_CYP"
        elif any(k in pl for k in ("synthase", "synthetase", "transferase", "ligase", "isomerase", "lyase", "aminotransferase")):
            family = "Metabolic_Enzyme"
        elif any(k in pl for k in ("transcription factor", "wrky", "tga", "myb", "nac ", "erf")):
            family = "Transcription_Factor"
        elif any(k in pl for k in ("transporter", "channel", "mlo-like", "sweet")):
            family = "Transporter_Channel"
        else:
            family = "Other_Plant_Protein"

    # Standalone intrinsically disordered JAZ/TIFY proteins lack a standalone docking pocket
    if family == "Disordered_CoRepressor_JAZ":
        is_brake = 0

    # Compartment-aware docking pH
    sl = subloc.lower()
    if any(k in sl for k in ("secreted", "apoplast", "cell wall", "extracellular")):
        docking_ph = 5.5
    elif "chloroplast" in sl or "plastid" in sl:
        docking_ph = 8.0
    elif "mitochondri" in sl:
        docking_ph = 7.8
    elif "vacuole" in sl:
        docking_ph = 5.5
    else:
        docking_ph = 7.3

    reviewed = 1 if (row.get("Reviewed") or "").strip().lower() == "reviewed" else 0
    has_pdb = bool((row.get("PDB") or "").strip())
    has_af = bool((row.get("AlphaFoldDB") or "").strip())

    # Transparent druggability & immune elicitor target priority score (0-100)
    druggable_core = family in {
        "PRR_RLK_RLP",
        "Signaling_Kinase_MAPK_CDPK",
        "Phytohormone_Receptor_Complex",
        "UGT_Glycosyltransferase",
        "Phosphatase_PP2C_MKP",
        "Hydrolase_Esterase",
        "Oxidoreductase_Redox_CYP",
        "Epigenetic_Regulator",
        "NLR_Immune_Receptor",
        "Ubiquitin_E3_Proteasome",
    }
    score = 0
    if is_immune:
        score += 30
    if is_hormone:
        score += 15
    if is_brake:
        score += 15
    if druggable_core:
        score += 20
    elif family in {"Metabolic_Enzyme", "Transporter_Channel"}:
        score += 10
    if has_pdb:
        score += 10
    elif has_af:
        score += 5
    if reviewed:
        score += 10
    score = min(100, score)

    if (is_immune or is_hormone) and (druggable_core or is_brake) and score >= 60:
        tier = "Priority_1_HighPotential"
    elif (is_immune or is_hormone) and score >= 35:
        tier = "Priority_2_Druggable_Immune"
    elif druggable_core or family in {"Metabolic_Enzyme", "Transporter_Channel"}:
        tier = "Priority_3_Druggable_General"
    else:
        tier = "Priority_4_Background_Proteome"

    gene_symbol = gnames.split()[0] if gnames.strip() else (row.get("Entry") or "")
    af_raw = (row.get("AlphaFoldDB") or "").strip().strip(";")
    af_id = f"AF-{af_raw.split(';')[0]}-F1" if af_raw else None
    pdb_raw = (row.get("PDB") or "").strip().strip(";")

    return {
        "uniprot_id": (row.get("Entry") or "").strip(),
        "entry_name": (row.get("Entry Name") or "").strip(),
        "reviewed": reviewed,
        "gene_symbol": gene_symbol[:80],
        "gene_names": gnames[:250] if gnames else None,
        "protein_name": pname[:300] or gene_symbol,
        "species_name": (row.get("Organism") or "").split("(")[0].strip() or "Viridiplantae",
        "taxon_id": int(row["Organism (ID)"]) if (row.get("Organism (ID)") or "").isdigit() else 33090,
        "seq_length": int(row["Length"]) if (row.get("Length") or "").isdigit() else len(row.get("Sequence") or ""),
        "sequence": (row.get("Sequence") or "").strip(),
        "is_immune_related": is_immune,
        "is_hormone_related": is_hormone,
        "is_negative_regulator_brake": is_brake,
        "druggable_family": family,
        "elicitor_target_priority": tier,
        "priority_score": score,
        "subcellular_location": subloc[:250] if subloc else None,
        "docking_ph": docking_ph,
        "pdb_ids": pdb_raw[:250] if pdb_raw else None,
        "alphafold_id": af_id,
        "pfam_domains": (pfam_raw.strip().strip(";")[:250]) if pfam_raw else None,
        "interpro_domains": ((row.get("InterPro") or "").strip().strip(";")[:300]) or None,
        "go_biological_process": go_p[:400] if go_p else None,
        "go_molecular_function": go_f[:400] if go_f else None,
        "keywords": kw[:300] if kw else None,
    }


def download_uniprot_stream_tsv(query: str, dest_gz: Path, label: str) -> Path:
    """Stream gzipped TSV directly from UniProtKB REST API with retries."""
    dest_gz.parent.mkdir(parents=True, exist_ok=True)
    if dest_gz.exists() and dest_gz.stat().st_size > 10000:
        print(f"  [CACHE] Reusing existing {dest_gz.name} ({dest_gz.stat().st_size / 1e6:.2f} MB)", flush=True)
        return dest_gz

    url = "https://rest.uniprot.org/uniprotkb/stream"
    params = {
        "query": query,
        "format": "tsv",
        "fields": UNIPROT_FIELDS,
        "compressed": "true",
    }
    print(f"  [DOWNLOAD] Streaming {label} from UniProtKB...", flush=True)
    for attempt in range(1, 4):
        try:
            with requests.get(url, params=params, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                total = 0
                with dest_gz.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            fh.write(chunk)
                            total += len(chunk)
            print(f"  [OK] Downloaded {dest_gz.name} ({total / 1e6:.2f} MB)", flush=True)
            return dest_gz
        except Exception as exc:
            print(f"  [RETRY {attempt}/3] Stream error for {label}: {exc}", flush=True)
            time.sleep(3 * attempt)
    raise RuntimeError(f"Failed to download UniProt stream for {label}")


def parse_gzipped_tsv(gz_path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            if row.get("Entry") and row.get("Sequence"):
                rows.append(row)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Harvest full plant Swiss-Prot + 7-crop immune targetome.")
    parser.add_argument("--force-redownload", action="store_true", help="Ignore cached UniProt stream files.")
    args = parser.parse_args()

    raw_dir = ROOT / "data" / "raw" / "targetome"
    sp_gz = raw_dir / "uniprot_viridiplantae_swissprot.tsv.gz"
    crop_gz = raw_dir / "uniprot_crop7_immune.tsv.gz"
    if args.force_redownload:
        for p in (sp_gz, crop_gz):
            if p.exists():
                p.unlink()

    print("[1/4] Downloading UniProtKB Viridiplantae Swiss-Prot + 7-Crop Immune streams...", flush=True)
    download_uniprot_stream_tsv(QUERY_SWISSPROT_PLANTS, sp_gz, "Viridiplantae Swiss-Prot (all reviewed)")
    download_uniprot_stream_tsv(QUERY_CROP7_IMMUNE, crop_gz, "7-Crop Defense/Immune/Hormone Pool")

    print("[2/4] Parsing, deduplicating, and classifying druggable immune potential...", flush=True)
    sp_rows = parse_gzipped_tsv(sp_gz)
    crop_rows = parse_gzipped_tsv(crop_gz)
    print(f"  Parsed Swiss-Prot Viridiplantae: {len(sp_rows):,} | 7-Crop Immune: {len(crop_rows):,}", flush=True)

    merged: dict[str, dict[str, Any]] = {}
    for raw in sp_rows:
        rec = classify_candidate_protein(raw)
        rec["targetome_source"] = "SwissProt_Viridiplantae"
        merged[rec["uniprot_id"]] = rec

    for raw in crop_rows:
        acc = (raw.get("Entry") or "").strip()
        if acc in merged:
            merged[acc]["targetome_source"] = "Both_SwissProt_And_Crop7Immune"
            # Boost immune flag if captured by official Crop7 GO immune query
            if merged[acc]["is_immune_related"] == 0:
                merged[acc]["is_immune_related"] = 1
                merged[acc]["priority_score"] = min(100, merged[acc]["priority_score"] + 20)
        else:
            rec = classify_candidate_protein(raw)
            rec["targetome_source"] = "Crop7_Immune_TrEMBL"
            merged[acc] = rec

    print(f"  Merged unique plant candidate targets: {len(merged):,}", flush=True)

    print("[3/4] Applying schema update & bulk-inserting into SQLite `candidate_targets`...", flush=True)
    db_path = ROOT / "data" / "processed" / "elitargetdb.sqlite"
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))

    layer1_accs = {
        r[0] for r in conn.execute("SELECT uniprot_id FROM targets WHERE uniprot_id IS NOT NULL")
    }
    conn.execute("DELETE FROM candidate_targets")

    batch_params = []
    for acc, rec in merged.items():
        in_l1 = 1 if acc in layer1_accs else 0
        batch_params.append(
            (
                rec["uniprot_id"],
                rec["entry_name"],
                rec["reviewed"],
                rec["gene_symbol"],
                rec["gene_names"],
                rec["protein_name"],
                rec["species_name"],
                rec["taxon_id"],
                rec["seq_length"],
                rec["sequence"],
                in_l1,
                rec["targetome_source"],
                rec["is_immune_related"],
                rec["is_hormone_related"],
                rec["is_negative_regulator_brake"],
                rec["druggable_family"],
                rec["elicitor_target_priority"],
                rec["priority_score"],
                rec["subcellular_location"],
                rec["docking_ph"],
                rec["pdb_ids"],
                rec["alphafold_id"],
                rec["pfam_domains"],
                rec["interpro_domains"],
                rec["go_biological_process"],
                rec["go_molecular_function"],
                rec["keywords"],
            )
        )

    conn.executemany(
        """
        INSERT INTO candidate_targets (
            uniprot_id, entry_name, reviewed, gene_symbol, gene_names, protein_name,
            species_name, taxon_id, seq_length, sequence, in_layer1_validated,
            targetome_source, is_immune_related, is_hormone_related, is_negative_regulator_brake,
            druggable_family, elicitor_target_priority, priority_score, subcellular_location,
            docking_ph, pdb_ids, alphafold_id, pfam_domains, interpro_domains,
            go_biological_process, go_molecular_function, keywords
        ) VALUES (
            ?, ?, ?, ?, ?, ?,
            ?, ?, ?, ?, ?,
            ?, ?, ?, ?,
            ?, ?, ?, ?,
            ?, ?, ?, ?, ?,
            ?, ?, ?
        )
        """,
        batch_params,
    )
    conn.commit()
    print(f"  Inserted {len(batch_params):,} rows into `candidate_targets`.", flush=True)

    print("[4/4] Exporting Priority & Full Targetome TSV + FASTA libraries...", flush=True)
    pdir = ROOT / "data" / "processed"

    # 1) High-priority screening subset (Priority 1 & 2) -> plain TSV + FASTA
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

    prio_tsv = pdir / "candidate_targets_priority.tsv"
    prio_fa = pdir / "candidate_targets_priority.fasta"
    tsv_cols = [c for c in prio_rows[0].keys() if c != "sequence"] if prio_rows else []
    with prio_tsv.open("w", encoding="utf-8", newline="") as ft, prio_fa.open("w", encoding="utf-8") as ff:
        w = csv.writer(ft, delimiter="\t")
        w.writerow(tsv_cols)
        for r in prio_rows:
            w.writerow([r[c] for c in tsv_cols])
            ff.write(
                f">{r['uniprot_id']}|{r['gene_symbol']}|{r['species_name']}|{r['druggable_family']}|score={r['priority_score']}\n"
                f"{r['sequence']}\n"
            )
    print(f"  Exported {len(prio_rows):,} priority candidate targets -> {prio_tsv.name} & {prio_fa.name}", flush=True)

    # 2) Full ~54k Targetome -> gzipped TSV + gzipped FASTA (compact & fast to distribute)
    full_tsv_gz = pdir / "candidate_targets_full.tsv.gz"
    full_fa_gz = pdir / "candidate_targets_full.fasta.gz"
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
    with gzip.open(full_tsv_gz, "wt", encoding="utf-8", newline="") as ft, gzip.open(
        full_fa_gz, "wt", encoding="utf-8"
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
    print(f"  Exported {n_full:,} full targetome sequences -> {full_tsv_gz.name} & {full_fa_gz.name}", flush=True)

    # Structured QC report
    by_priority = {
        r[0]: r[1]
        for r in conn.execute(
            "SELECT elicitor_target_priority, COUNT(*) FROM candidate_targets GROUP BY elicitor_target_priority ORDER BY COUNT(*) DESC"
        )
    }
    by_family = {
        r[0]: r[1]
        for r in conn.execute(
            "SELECT druggable_family, COUNT(*) FROM candidate_targets GROUP BY druggable_family ORDER BY COUNT(*) DESC"
        )
    }
    by_source = {
        r[0]: r[1]
        for r in conn.execute(
            "SELECT targetome_source, COUNT(*) FROM candidate_targets GROUP BY targetome_source ORDER BY COUNT(*) DESC"
        )
    }
    top_species = {
        r[0]: r[1]
        for r in conn.execute(
            "SELECT species_name, COUNT(*) FROM candidate_targets GROUP BY species_name ORDER BY COUNT(*) DESC LIMIT 12"
        )
    }
    report = {
        "candidate_targets_total": n_full,
        "priority_1_and_2_count": len(prio_rows),
        "immune_related_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_immune_related=1").fetchone()[0],
        "hormone_related_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_hormone_related=1").fetchone()[0],
        "negative_regulator_brake_count": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE is_negative_regulator_brake=1").fetchone()[0],
        "with_alphafold_id": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE alphafold_id IS NOT NULL").fetchone()[0],
        "with_pdb_id": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE pdb_ids IS NOT NULL").fetchone()[0],
        "overlap_with_layer1": conn.execute("SELECT COUNT(*) FROM candidate_targets WHERE in_layer1_validated=1").fetchone()[0],
        "by_priority": by_priority,
        "by_druggable_family": by_family,
        "by_source": by_source,
        "top_12_species": top_species,
        "db_summary": summarize_db(conn),
    }
    (pdir / "pipeline07_targetome_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print("\n=== Pipeline 07 Targetome Report ===")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
