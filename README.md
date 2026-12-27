# EliTargetDB (v2.0 Platform · Data Release v1.2)

**EliTargetDB** is a publication-grade, full-stack multi-layer database (**FastAPI + SQLite FTS5 + Interactive 3D Web Portal + Docker/Podman**) for **small-molecule plant immune elicitors, defense priming agents, and their plant molecular targets**, built for:

1. **Authoritative Plant Immunity Knowledgebase**: Entity-centric Target & Elicitor cards (`ETDB_Txxxx` / `ETDB_Exxxx`), interactive `3Dmol.js` 5Å binding-pocket viewer, 10-class controlled immune pathway vocabulary, CAS/FRAC/prodrug provenance, REST API (`/docs`), and community submission workflow.
2. **AI Target Prediction (DTI / DTA)** with leakage-free Cold-Target (family-clustered) and Cold-Scaffold splits.
3. **Structure-Based Virtual Screening & Reverse Docking (SBVS)** with prodrug-to-active-metabolite resolution, compartment-aware pH protonation, Holo PDB receptors, and exact 3D binding pocket boxes.
4. **Novel Elicitor Target Discovery** via a **51,593-protein Plant Potential Immune Targetome (`candidate_targets`)** searchable in milliseconds via SQLite FTS5, plus online Sequence & SMILES Similarity Search tools.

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

# 9. Export static Web Portal JSON bundles (web/data/*.json) & build SQLite FTS5 search indexes
python3 pipelines/09_build_web_portal.py
python3 pipelines/12_build_search_indexes.py

# Option A (Recommended, No Docker): Unified Native Linux Install / Status / Uninstall
# All settings live in deploy/config.env (from deploy/config.env.example)
./deploy/install.sh                                          # Local setup (assets + .venv + config.env)
./deploy/start_native.sh                                     # Launch foreground server
# Or production systemd + Caddy/Nginx auto-HTTPS:
./deploy/install.sh --mode systemd --proxy caddy --domain elitargetdb.example.org
./deploy/status.sh                                           # Check service & /api/v1/health
./deploy/uninstall.sh                                        # Clean symmetric uninstall (zero leftovers)
# Web Portal: http://localhost:8000/web/  |  Swagger API Docs: http://localhost:8000/docs

# Option B (Optional): Docker / Podman Compose
docker compose up -d --build
# (or: podman compose up -d --build)

# Run all 35 unit, release-consistency, REST API & security tests
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -v
```
