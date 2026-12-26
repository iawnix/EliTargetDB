-- EliTargetDB Relational Schema (SQLite 3)
-- Designed for Small-Molecule Plant Immune Elicitor DTI/DTA Modeling & Structure-Based Virtual Screening

PRAGMA foreign_keys = ON;

-- ============================================================================
-- 1. TARGETS: Core experimentally characterized plant immune target proteins
-- ============================================================================
CREATE TABLE IF NOT EXISTS targets (
    target_id               TEXT PRIMARY KEY,              -- e.g. ETDB_T0001
    gene_symbol             TEXT NOT NULL,                 -- e.g. NPR1, SABP2, IBI1, COI1
    gene_aliases            TEXT,                          -- JSON array of aliases
    protein_name            TEXT NOT NULL,
    species_name            TEXT NOT NULL,                 -- e.g. Arabidopsis thaliana
    taxon_id                INTEGER NOT NULL,              -- NCBI Taxonomy ID (e.g. 3702)
    gene_id                 TEXT,                          -- TAIR / RAP-DB / EnsemblPlants ID
    uniprot_id              TEXT,                          -- Canonical UniProt accession
    target_class            TEXT NOT NULL CHECK (target_class IN (
        'Intracellular_Receptor',
        'PRR_RLK',
        'PRR_RLP',
        'Co_Receptor',
        'Metabolic_Enzyme',
        'Glycosyltransferase',
        'tRNA_Synthetase',
        'E3_Ubiquitin_Ligase_Complex',
        'Esterase_Hydrolase',
        'Redox_Enzyme',
        'Kinase',
        'Transcription_Factor',
        'Epigenetic_Regulator',
        'Chaperone_Binding_Protein',
        'Negative_Regulator',
        'Other'
    )),
    subcellular_location    TEXT NOT NULL CHECK (subcellular_location IN (
        'apoplast_extracellular',
        'plasma_membrane_ectodomain',
        'plasma_membrane_kinase_domain',
        'cytoplasm',
        'nucleus',
        'cytoplasm_nucleus',
        'chloroplast_stroma',
        'mitochondria',
        'vacuole',
        'unknown'
    )),
    docking_ph              REAL NOT NULL DEFAULT 7.3,     -- pH used for ligand protonation
    sequence                TEXT,                          -- Canonical amino acid FASTA sequence
    oligomer_state          TEXT DEFAULT 'monomer',        -- monomer / homodimer / heterocomplex
    required_cofactors      TEXT,                          -- JSON array, e.g. ["InsP5", "Zn2+"]
    partner_proteins        TEXT,                          -- JSON array, e.g. ["JAZ1"] for molecular glues
    pdb_id                  TEXT,                          -- Best Holo PDB ID if available
    pdb_chain               TEXT,                          -- Target chain ID(s)
    pdb_ligand_id           TEXT,                          -- Co-crystallized ligand CCD ID
    alphafold_id            TEXT,                          -- AlphaFold DB accession
    structure_source        TEXT CHECK (structure_source IN ('PDB_Holo', 'PDB_Apo', 'AlphaFold', 'Homology', 'Pending')),
    pocket_source           TEXT CHECK (pocket_source IN ('Cocrystal_5A', 'Mutagenesis_Guided', 'P2Rank', 'fpocket', 'Pending')),
    pocket_center_x         REAL,
    pocket_center_y         REAL,
    pocket_center_z         REAL,
    pocket_size_x           REAL,
    pocket_size_y           REAL,
    pocket_size_z           REAL,
    pocket_residues         TEXT,                          -- JSON array of key pocket residues, e.g. ["R211", "S115"]
    immune_pathway          TEXT NOT NULL,                 -- e.g. "SA/SAR", "JA/ISR", "Priming/eIF2a", "eATP/PTI"
    growth_defense_tradeoff TEXT CHECK (growth_defense_tradeoff IN (
        'Low_Priming_Preferred',
        'Moderate',
        'High_Growth_Penalty',
        'Context_Dependent',
        'Unknown'
    )) DEFAULT 'Unknown',
    enrichment_status       TEXT NOT NULL DEFAULT 'pending_api_enrichment',
    notes                   TEXT,
    created_at              TEXT NOT NULL DEFAULT (datetime('now'))
);

CREATE INDEX IF NOT EXISTS idx_targets_uniprot ON targets(uniprot_id);
CREATE INDEX IF NOT EXISTS idx_targets_taxon ON targets(taxon_id);
CREATE INDEX IF NOT EXISTS idx_targets_gene ON targets(gene_symbol, taxon_id);

-- ============================================================================
-- 2. ELICITORS: Chemical small-molecule immune elicitors & active metabolites
-- ============================================================================
CREATE TABLE IF NOT EXISTS elicitors (
    elicitor_id             TEXT PRIMARY KEY,              -- e.g. ETDB_E0001
    name                    TEXT NOT NULL,
    synonyms                TEXT,                          -- JSON array
    modality                TEXT NOT NULL DEFAULT 'Small_Molecule' CHECK (modality IN (
        'Small_Molecule',
        'Peptide',
        'Oligosaccharide',
        'Lipid'
    )),
    frac_group              TEXT,                          -- e.g. P01, P02, P03, P07, Non-FRAC
    chemical_class          TEXT NOT NULL,                 -- e.g. Benzothiadiazole, Salicylate, Beta-amino acid
    source_type             TEXT NOT NULL CHECK (source_type IN (
        'Endogenous_Phytohormone',
        'Endogenous_DAMP_Metabolite',
        'Synthetic_Agrochemical',
        'Synthetic_Research_Probe',
        'Microbial_Natural_Product',
        'Plant_Natural_Product'
    )),
    commercial_status       TEXT NOT NULL CHECK (commercial_status IN (
        'Commercial_Agrochemical',
        'Field_Trial',
        'Research_Tool',
        'Endogenous_Signal',
        'Inactive_Control'
    )),
    is_prodrug              INTEGER NOT NULL DEFAULT 0 CHECK (is_prodrug IN (0, 1)),
    active_metabolite_id    TEXT,                          -- FK to elicitors(elicitor_id) if is_prodrug=1
    parent_smiles           TEXT,                          -- Applied / administered form SMILES
    active_smiles           TEXT NOT NULL,                 -- Bioactive form SMILES used for docking/AI
    canonical_smiles        TEXT,                          -- RDKit canonicalized active SMILES
    inchikey                TEXT,                          -- Standard InChIKey of active form
    stereochemistry_note    TEXT,                          -- e.g. "R-enantiomer active; S-enantiomer inactive"
    pubchem_cid             INTEGER,
    chembl_id               TEXT,
    cas_number              TEXT,
    molecular_weight        REAL,
    enrichment_status       TEXT NOT NULL DEFAULT 'pending_api_enrichment',
    notes                   TEXT,
    created_at              TEXT NOT NULL DEFAULT (datetime('now')),
    FOREIGN KEY (active_metabolite_id) REFERENCES elicitors(elicitor_id)
);

CREATE INDEX IF NOT EXISTS idx_elicitors_inchikey ON elicitors(inchikey);
CREATE INDEX IF NOT EXISTS idx_elicitors_frac ON elicitors(frac_group);

-- ============================================================================
-- 3. INTERACTIONS: Layer 1 experimental Target-Elicitor evidence & affinity
-- ============================================================================
CREATE TABLE IF NOT EXISTS interactions (
    interaction_id          TEXT PRIMARY KEY,              -- e.g. ETDB_I0001
    target_id               TEXT NOT NULL,
    elicitor_id             TEXT NOT NULL,
    interaction_type        TEXT NOT NULL CHECK (interaction_type IN (
        'Direct_Binding',
        'Enzymatic_Inhibition',
        'Enzymatic_Substrate_Activation',
        'Molecular_Glue_Complex',
        'Allosteric_Modulation',
        'Genetic_Epistasis_Dependent',
        'Pathway_Association'
    )),
    mode_of_action          TEXT NOT NULL CHECK (mode_of_action IN (
        'Agonist',
        'Antagonist_Inhibitor',
        'Molecular_Glue',
        'Prodrug_Hydrolysis',
        'Priming_Modulator',
        'Inactive_Negative_Control',
        'Unknown'
    )),
    activity_label          INTEGER NOT NULL CHECK (activity_label IN (0, 1)), -- 1=active/binder, 0=true negative
    confidence_tier         TEXT NOT NULL CHECK (confidence_tier IN (
        'Tier1_Structural',
        'Tier1_Biophysical',
        'Tier2_GeneticBiochemical',
        'Tier3_PathwayOmics'
    )),
    assay_type              TEXT NOT NULL,                 -- e.g. "ITC", "SPR", "X-ray crystallography", "Enzymatic inhibition"
    metric_type             TEXT CHECK (metric_type IN ('Kd', 'Ki', 'IC50', 'EC50', 'DeltaTm', 'Binary')),
    metric_relation         TEXT CHECK (metric_relation IN ('=', '<', '<=', '>', '>=', '~')),
    metric_value            REAL,                          -- Raw value in metric_unit
    metric_unit             TEXT CHECK (metric_unit IN ('pM', 'nM', 'uM', 'mM', 'C', 'None')),
    p_activity              REAL,                          -- Standardized -log10(M) for DTA regression
    mutagenesis_validated   INTEGER NOT NULL DEFAULT 0 CHECK (mutagenesis_validated IN (0, 1)),
    mutagenesis_notes       TEXT,                          -- e.g. "R432Q abolishes SA binding"
    immune_phenotype        TEXT,                          -- e.g. "SAR activation, PR1 induction, priming"
    host_pathogen_system    TEXT,                          -- e.g. "Arabidopsis thaliana x Pseudomonas syringae pv. tomato DC3000"
    pmid                    TEXT,                          -- PubMed ID (verified)
    doi                     TEXT,
    publication_year        INTEGER,
    citation_short          TEXT,                          -- e.g. "Luna et al., Nat Chem Biol 2014"
    evidence_quote          TEXT NOT NULL,                 -- Concise factual summary or verbatim quote
    data_source             TEXT NOT NULL DEFAULT 'Curated_Seed',
    curation_status         TEXT NOT NULL DEFAULT 'seed_curated' CHECK (curation_status IN (
        'seed_curated',
        'auto_mined_unverified',
        'expert_verified',
        'flagged_for_review'
    )),
    created_at              TEXT NOT NULL DEFAULT (datetime('now')),
    FOREIGN KEY (target_id) REFERENCES targets(target_id),
    FOREIGN KEY (elicitor_id) REFERENCES elicitors(elicitor_id)
);

CREATE INDEX IF NOT EXISTS idx_interactions_target ON interactions(target_id);
CREATE INDEX IF NOT EXISTS idx_interactions_elicitor ON interactions(elicitor_id);
CREATE INDEX IF NOT EXISTS idx_interactions_tier ON interactions(confidence_tier);
CREATE INDEX IF NOT EXISTS idx_interactions_label ON interactions(activity_label);

-- ============================================================================
-- 4. ORTHOLOGS: Layer 2 crop orthologs with pocket conservation scores
-- ============================================================================
CREATE TABLE IF NOT EXISTS orthologs (
    ortholog_id             TEXT PRIMARY KEY,              -- e.g. ETDB_O0001
    source_target_id        TEXT NOT NULL,                 -- FK to Layer 1 target
    species_name            TEXT NOT NULL,
    taxon_id                INTEGER NOT NULL,
    gene_id                 TEXT NOT NULL,
    uniprot_id              TEXT,
    sequence                TEXT,
    global_seq_identity     REAL CHECK (global_seq_identity BETWEEN 0.0 AND 1.0),
    pocket_seq_identity     REAL CHECK (pocket_seq_identity BETWEEN 0.0 AND 1.0),
    key_residues_conserved  INTEGER CHECK (key_residues_conserved IN (0, 1)),
    pocket_rmsd_angstrom    REAL,
    alphafold_id            TEXT,
    transfer_confidence     TEXT NOT NULL CHECK (transfer_confidence IN (
        'High',
        'Medium',
        'Low_Excluded'
    )),
    ortholog_method         TEXT NOT NULL,                 -- e.g. "OrthoFinder+Foldseek"
    created_at              TEXT NOT NULL DEFAULT (datetime('now')),
    FOREIGN KEY (source_target_id) REFERENCES targets(target_id)
);

CREATE INDEX IF NOT EXISTS idx_orthologs_source ON orthologs(source_target_id);
CREATE INDEX IF NOT EXISTS idx_orthologs_taxon ON orthologs(taxon_id);
CREATE INDEX IF NOT EXISTS idx_orthologs_conf ON orthologs(transfer_confidence);

-- ============================================================================
-- 5. ORTHOLOG_INTERACTIONS: Layer 2 pocket-aware expanded DTI pairs
-- ============================================================================
CREATE TABLE IF NOT EXISTS ortholog_interactions (
    ortholog_interaction_id TEXT PRIMARY KEY,
    source_interaction_id   TEXT NOT NULL,
    ortholog_id             TEXT NOT NULL,
    elicitor_id             TEXT NOT NULL,
    inherited_label         INTEGER NOT NULL CHECK (inherited_label IN (0, 1)),
    transfer_confidence     TEXT NOT NULL CHECK (transfer_confidence IN ('High', 'Medium')),
    protein_cluster_id      TEXT NOT NULL,                 -- Shared with source_target to prevent split leakage
    created_at              TEXT NOT NULL DEFAULT (datetime('now')),
    FOREIGN KEY (source_interaction_id) REFERENCES interactions(interaction_id),
    FOREIGN KEY (ortholog_id) REFERENCES orthologs(ortholog_id),
    FOREIGN KEY (elicitor_id) REFERENCES elicitors(elicitor_id)
);

-- ============================================================================
-- 6. BENCHMARK_SPLITS: Leakage-free train/val/test assignments
-- ============================================================================
CREATE TABLE IF NOT EXISTS benchmark_splits (
    split_id                INTEGER PRIMARY KEY AUTOINCREMENT,
    interaction_id          TEXT NOT NULL,
    split_scheme            TEXT NOT NULL CHECK (split_scheme IN (
        'cold_target',
        'cold_scaffold',
        'cold_both',
        'random_baseline'
    )),
    fold_name               TEXT NOT NULL CHECK (fold_name IN ('train', 'val', 'test')),
    protein_cluster_id      TEXT,
    scaffold_smiles         TEXT,
    FOREIGN KEY (interaction_id) REFERENCES interactions(interaction_id),
    UNIQUE (interaction_id, split_scheme)
);

-- ============================================================================
-- VIEWS: Ready-to-consume slices for AI training & Docking VS
-- ============================================================================
CREATE VIEW IF NOT EXISTS v_ai_core_dataset AS
SELECT
    i.interaction_id,
    t.target_id,
    t.gene_symbol,
    t.species_name,
    t.taxon_id,
    t.uniprot_id,
    t.target_class,
    t.subcellular_location,
    t.docking_ph,
    t.pdb_id,
    t.immune_pathway,
    t.growth_defense_tradeoff,
    e.elicitor_id,
    e.name AS elicitor_name,
    e.frac_group,
    e.chemical_class,
    e.is_prodrug,
    e.active_smiles,
    e.canonical_smiles,
    e.inchikey,
    i.interaction_type,
    i.mode_of_action,
    i.activity_label,
    i.confidence_tier,
    i.assay_type,
    i.metric_type,
    i.metric_relation,
    i.metric_value,
    i.metric_unit,
    i.p_activity,
    i.mutagenesis_validated,
    i.citation_short,
    i.pmid
FROM interactions i
JOIN targets t ON i.target_id = t.target_id
JOIN elicitors e ON i.elicitor_id = e.elicitor_id;

CREATE VIEW IF NOT EXISTS v_docking_gold_candidates AS
SELECT *
FROM v_ai_core_dataset
WHERE confidence_tier IN ('Tier1_Structural', 'Tier1_Biophysical');

-- ============================================================================
-- 7. CANDIDATE_TARGETS: Layer 0 Plant Potential Immune Targetome (~50k+ proteins)
--    Used for reverse target prediction, novel target discovery & off-target screening
-- ============================================================================
CREATE TABLE IF NOT EXISTS candidate_targets (
    uniprot_id                  TEXT PRIMARY KEY,
    entry_name                  TEXT,
    reviewed                    INTEGER NOT NULL CHECK (reviewed IN (0, 1)),
    gene_symbol                 TEXT,
    gene_names                  TEXT,
    protein_name                TEXT NOT NULL,
    species_name                TEXT NOT NULL,
    taxon_id                    INTEGER NOT NULL,
    seq_length                  INTEGER NOT NULL,
    sequence                    TEXT NOT NULL,
    in_layer1_validated         INTEGER NOT NULL DEFAULT 0 CHECK (in_layer1_validated IN (0, 1)),
    targetome_source            TEXT NOT NULL,
    is_immune_related           INTEGER NOT NULL DEFAULT 0 CHECK (is_immune_related IN (0, 1)),
    is_hormone_related          INTEGER NOT NULL DEFAULT 0 CHECK (is_hormone_related IN (0, 1)),
    is_negative_regulator_brake INTEGER NOT NULL DEFAULT 0 CHECK (is_negative_regulator_brake IN (0, 1)),
    druggable_family            TEXT NOT NULL,
    elicitor_target_priority    TEXT NOT NULL CHECK (elicitor_target_priority IN (
        'Priority_1_HighPotential',
        'Priority_2_Druggable_Immune',
        'Priority_3_Druggable_General',
        'Priority_4_Background_Proteome'
    )),
    priority_score              INTEGER NOT NULL,
    subcellular_location        TEXT,
    docking_ph                  REAL NOT NULL DEFAULT 7.3,
    pdb_ids                     TEXT,
    alphafold_id                TEXT,
    pfam_domains                TEXT,
    interpro_domains            TEXT,
    go_biological_process       TEXT,
    go_molecular_function       TEXT,
    keywords                    TEXT,
    created_at                  TEXT NOT NULL DEFAULT (datetime('now'))
);

CREATE INDEX IF NOT EXISTS idx_cand_taxon ON candidate_targets(taxon_id);
CREATE INDEX IF NOT EXISTS idx_cand_priority ON candidate_targets(elicitor_target_priority, priority_score DESC);
CREATE INDEX IF NOT EXISTS idx_cand_family ON candidate_targets(druggable_family);
CREATE INDEX IF NOT EXISTS idx_cand_immune ON candidate_targets(is_immune_related, is_hormone_related);
CREATE INDEX IF NOT EXISTS idx_cand_brake ON candidate_targets(is_negative_regulator_brake);

CREATE VIEW IF NOT EXISTS v_high_priority_candidate_targets AS
SELECT
    uniprot_id, entry_name, reviewed, gene_symbol, protein_name, species_name, taxon_id,
    seq_length, in_layer1_validated, targetome_source, is_immune_related, is_hormone_related,
    is_negative_regulator_brake, druggable_family, elicitor_target_priority, priority_score,
    subcellular_location, docking_ph, pdb_ids, alphafold_id, pfam_domains, go_biological_process
FROM candidate_targets
WHERE elicitor_target_priority IN ('Priority_1_HighPotential', 'Priority_2_Druggable_Immune')
ORDER BY priority_score DESC, reviewed DESC, uniprot_id;
