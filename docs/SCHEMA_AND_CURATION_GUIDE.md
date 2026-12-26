# EliTargetDB Schema & Curation Guide

**EliTargetDB** is a structured, docking-ready and ML-ready dataset of **small-molecule plant immune elicitors, defense priming agents, and their plant molecular targets**.

## 1. Three-Layer Dataset Architecture

| Layer | Tables | Purpose |
| :--- | :--- | :--- |
| **Layer 1: Core Experimental** | `targets`, `elicitors`, `interactions` | Experimentally characterized small-molecule–target pairs (plus SAR series and true negatives). |
| **Layer 2: Pocket-Aware Orthologs** | `orthologs`, `ortholog_interactions` | Cross-crop expansion across 12+ major crops, strictly gated by binding-pocket sequence identity, key contact conservation, and 3D pocket RMSD. |
| **Layer 3: ML & VS Benchmarks** | `benchmark_splits` (+ decoys in `data/benchmarks/`) | Leakage-free `cold_target`, `cold_scaffold`, and `cold_both` splits, plus property-matched decoys. |

## 2. Confidence Tiers (Strict Direct-Target Discipline)

| Tier | Definition | Docking Gold? | Ortholog Transfer? |
| :--- | :--- | :---: | :---: |
| `Tier1_Structural` | Experimental complex 3D structure (X-ray / Cryo-EM / NMR) confirming direct ligand–target binding. | Yes | Yes |
| `Tier1_Biophysical` | Direct physical binding or purified enzyme inhibition/activation (SPR, ITC, MST, BLI, PAL, CETSA/TPP, radioligand binding, kinetics + mutagenesis). | Yes | Yes |
| `Tier2_GeneticBiochemical` | Clear genetic epistasis (mutant loses elicitor response) plus biochemical/pathway-level dependency, without direct biophysical $K_d$ yet. | No | No |
| `Tier3_PathwayOmics` | Transcriptomic, proteomic, or phenotypic link only. Excluded from DTI gold training. | No | No |

## 3. Small-Molecule & Docking-Ready Rules

1. **Prodrug vs. Active Metabolite**: Commercial plant activators (e.g., BTH/Acibenzolar-S-methyl, Probenazole, Tiadinil, Isotianil, MeSA, MeJA) often require in-planta metabolic activation. Both `parent_smiles` and `active_smiles` are recorded; virtual screening and DTI binding models must use `active_smiles`.
2. **Stereochemistry & True Negatives**: Stereochemistry is strictly preserved (`isomericSmiles=True`). Inactive enantiomers (e.g., `(S)-BABA` vs. active `(R)-BABA` on `IBI1`) are explicitly stored with `activity_label = 0` as high-value negative controls.
3. **Compartment-Aware pH**: `docking_ph` defaults to `5.5` for apoplastic/ectodomain targets (e.g., `DORN1/P2K1`, `LecRK-I.8`) and `7.3` for cytoplasmic/nuclear targets (e.g., `NPR1`, `IBI1`, `UGT76B1`).
4. **Oligomers & Cofactors**: Molecular glue complexes and cofactor-dependent receptors (e.g., `COI1` requiring `InsP5` and `JAZ` degron peptide; `NPR1` dimeric/oligomeric interfaces) explicitly populate `oligomer_state`, `required_cofactors`, and `partner_proteins`.
5. **External ID Verification Policy**: External database identifiers (`uniprot_id`, `pdb_id`, `pubchem_cid`, `pmid`) must be API-verified via Pipeline 1/2 rather than guessed; unenriched fields remain `NULL` with `enrichment_status = 'pending_api_enrichment'`.
