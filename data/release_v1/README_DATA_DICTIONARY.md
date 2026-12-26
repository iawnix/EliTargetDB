# EliTargetDB v1.2 Release Package (Sequences, SMILES, Provenance & Annotations)

This directory (`data/release_v1/`) contains the clean, self-contained, fully provenance-annotated sequence and chemical dataset of **EliTargetDB v1.2** (purified & standardized via `pipelines/10_clean_to_v1_1.py` + `pipelines/11_curate_v1_2.py`; 3D structures can be attached downstream using the `pdb_id` and `alphafold_id` columns).

## File Inventory

| File | Records | Purpose |
| :--- | :---: | :--- |
| `01_proteins_layer1_validated.tsv` / `.fasta` | 112 | Experimentally validated plant immune targets (100% UniProt-verified sequences, Pfam/InterPro/GO annotations, `uniprot_url`). |
| `02_elicitors_small_molecules.tsv` / `.smi` | 217 | Small-molecule elicitors, active metabolites, and SAR compounds (standardized `canonical_isomeric_smiles`, `parent_smiles` for prodrugs, `inchikey`, PubChem/ChEMBL URLs, physicochemical descriptors). |
| `03_interactions_layer1_core.tsv` | 336 | Layer 1 experimental Target–Elicitor interactions with confidence tiers, `data_source`, `pmid`, `doi`, `source_url`, and verbatim `evidence_quote`. |
| `04_interactions_dta_quantitative.tsv` | 111 | Quantitative affinity regression subset (`p_activity = -log10 M`, `Kd`/`Ki`/`IC50`/`EC50`). |
| `05_proteins_layer2_crop_orthologs.tsv` / `.fasta` | 1,191 | Layer 2 pocket/identity-conserved crop ortholog sequences across 16 major crops (Ensembl Plants Compara provenance). |
| `06_interactions_layer2_crop_expanded.tsv` | 3,537 | Layer 2 cross-crop DTI pairs with explicit `source_interaction_id` and `protein_cluster_id` lineage. |
| `07_targetome_priority_candidates.tsv` / `.fasta` | 16,316 | Layer 0 high-priority potential immune targetome (`Priority_1_HighPotential` + `Priority_2_Druggable_Immune`) for novel target discovery. |
| `08_targetome_full_viridiplantae.tsv.gz` / `.fasta.gz` | 51,593 | Full Layer 0 *Viridiplantae* Swiss-Prot + 7-Crop Immune targetome for proteome-wide reverse screening and off-target profiling. |
| `09_benchmark_splits_layer1.tsv` | 672 | Leakage-free `cold_target` (protein family clustered) and `cold_scaffold` splits. |

## Provenance Standards

- **Protein Sequences**: Every Layer 1 & Layer 0 sequence links directly to its authoritative UniProtKB accession (`uniprot_url`) and carries official `pfam_domains`, `interpro_domains`, `go_biological_process`, and `go_molecular_function` annotations. Layer 2 crop orthologs trace to Ensembl Plants Compara gene IDs and their Layer 1 source target.
- **Small Molecules**: Every compound carries standardized `canonical_isomeric_smiles`, `inchikey`, `pubchem_cid`/`chembl_id` URLs, physicochemical descriptors (`molecular_formula`, `molecular_weight`, `xlogp`, `hbd`, `hba`, `tpsa`), and explicit `is_prodrug` / `parent_smiles` / `active_metabolite_id` linkage.
- **Interactions**: Every Layer 1 pair records `data_source` (`Curated_Seed`, `RCSB_PDB_Harvest`, `PubMed_LLM_Mined`, `PubChem_BioAssay`, `ChEMBL`), `confidence_tier`, `pmid`/`doi`/`source_url`, and a grounded `evidence_quote`.
