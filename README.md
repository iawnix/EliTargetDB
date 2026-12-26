# EliTargetDB (v1.2)

**EliTargetDB** is a structured multi-layer database and automated pipeline toolkit for **small-molecule plant immune elicitors, defense priming agents, and their plant molecular targets**, built for:

1. **AI Target Prediction (DTI / DTA)** with leakage-free Cold-Target (family-clustered) and Cold-Scaffold splits.
2. **Structure-Based Virtual Screening & Reverse Docking (SBVS)** with prodrug-to-active-metabolite resolution, compartment-aware pH protonation, Holo PDB receptors, and exact 3D binding pocket boxes.
3. **Novel Elicitor Target Discovery** via a **51,593-protein Plant Potential Immune Targetome (`candidate_targets`)** covering the reviewed *Viridiplantae* Swiss-Prot proteome plus 7 major crop defense proteomes, annotated with druggable families, negative-regulator "immune brake" flags, and AlphaFold DB IDs.

## Four-Layer Architecture (v1.2 Publication-Grade Release)

- **Layer 0 (`candidate_targets`)**: 51,593 non-fragment, unambiguous *Viridiplantae* Swiss-Prot + 7-crop immune/hormone proteins (2,094 Priority 1, 16,316 Priority 1+2, 1,106 immune brakes) for reverse target prediction and off-target profiling.
- **Layer 1 (`targets`, `elicitors`, `interactions`)**: 112 experimentally validated plant targets (10-class controlled immune pathway vocabulary, 0 `Other` target classes) × 217 small-molecule elicitors/ligands (100% canonical SMILES/InChIKey/MW, 117 CAS numbers) → 336 core interactions (99.7% `expert_verified`, explicit `elicitor_scope`: 102 `Core_Immune_Elicitor`, 34 `Defense_Phytohormone_Modulator`, 200 `Structural_Pocket_Analog`; `Tier1_Structural`: 169, `Tier1_Biophysical`: 142 with 111 quantitative `p_activity` values and 19 true negatives, `Tier2_GeneticBiochemical`: 25).
- **Layer 2 (`orthologs`, `ortholog_interactions`)**: 1,191 pocket-conserved crop orthologs across 16 major agricultural crops via Ensembl Plants Compara → 3,537 cross-crop interaction pairs.
- **Layer 3 (`benchmark_splits`)**: Leakage-free `cold_target` and `cold_scaffold` benchmark splits (0 cross-fold cluster/scaffold leakage).

## End-to-End Pipeline Execution

```bash
# 0. Validate gold-standard seed dataset and initialize SQLite DB
python3 pipelines/00_build_seed_db.py

# 1. Enrich seed DB (UniProt, PubChem, RCSB PDB + 3D pockets) & harvest plant immune Holo PDB complexes
python3 pipelines/01_enrich_and_harvest_pdb.py --max-pdb-harvest 1500

# 2. Harvest PubMed / Europe PMC literature corpus with Stage-1 triage
python3 pipelines/02_harvest_bioassay_and_literature.py --lit-source pubmed --skip-chembl

# 4. Filter & ingest plant immune Holo PDB complexes (concurrent UniProt + 5A pocket extraction)
python3 pipelines/04_ingest_pdb_immune_complexes.py --max-complexes 800 --workers 8

# 5. Anti-hallucination quote check & ingestion of LLM-mined literature records
python3 pipelines/05_ingest_literature_extractions.py --input data/curated/mined_literature_records.json

# 6. Harvest quantitative affinities (Kd/Ki/IC50/EC50 + pActivity) & SAR true negatives (PubChem BioAssay + ChEMBL)
python3 pipelines/06_harvest_quantitative_affinities.py --workers 6

# 3. Expand Tier-1 targets into pocket-conserved crop orthologs & build leakage-free ML splits
python3 pipelines/03_expand_crop_orthologs.py --workers 6

# 7. Harvest full Viridiplantae Swiss-Prot + 7-crop immune potential targetome
python3 pipelines/07_harvest_plant_targetome.py

# 10. Apply v1.1 scientific purification (remove non-core species, cofactors/ions, surrogate assays, duplicates, fragments)
python3 pipelines/10_clean_to_v1_1.py

# 11. Apply v1.2 publication-grade curation (controlled ontology, CAS/PMID backfill, landmark elicitor expansion)
python3 pipelines/11a_fetch_v1_2_enrichment.py
python3 pipelines/11_curate_v1_2.py
python3 pipelines/03_expand_crop_orthologs.py --skip-orthologs

# 8. Enrich annotations and export self-contained data/release_v1/ package with SHA-256 manifest
python3 pipelines/08_enrich_annotations_and_release.py --export-only

# 9. Export static Web Portal JSON bundles (web/data/*.json)
python3 pipelines/09_build_web_portal.py

# Launch local Web Portal (open http://localhost:8080/web/)
python3 -m http.server 8080

# Run all unit & release-consistency tests
python3 -m unittest discover -s tests -v
```
