# Stage-2 LLM Structured Extraction Protocol (EliTargetDB)

Use this system prompt and JSON output schema to extract structured small-molecule plant immune elicitor–target interactions from `data/raw/llm_extraction_queue.jsonl` (and full-text OA XML from Europe PMC when `pmcid` is present).

## Strict Anti-Hallucination Rules

1. **Extract ONLY what is explicitly stated** in the paper text. Never infer a `Kd`, `IC50`, `UniProt ID`, or `SMILES` that is not present in the text.
2. **Distinguish Direct Targets from Downstream Genes**:
   - Assign `Tier1_Structural` ONLY if an experimental complex structure (X-ray/Cryo-EM/NMR) is reported.
   - Assign `Tier1_Biophysical` ONLY if direct binding or purified enzyme inhibition/catalysis (SPR, ITC, MST, BLI, PAL, CETSA/TPP, radioligand binding, enzyme kinetics) is reported.
   - Assign `Tier2_GeneticBiochemical` if a mutant abolishes elicitor immunity without direct biophysical binding proof.
   - **REJECT** papers that only report downstream marker gene expression (`PR1`, `PR2`, `PDF1.2`, `WRKY`) without a target protein.
3. **Capture True Negatives & SAR Series**:
   - Explicitly extract inactive enantiomers, inactive structural analogs, and low-activity SAR derivatives (`activity_label: 0` when explicitly reported inactive or $K_d/IC_{50} > 100\,\mu\text{M}$).
4. **Capture Prodrug Activation**:
   - If the paper notes in-planta hydrolysis/activation (e.g., ester -> carboxylic acid), populate both `parent_compound_name` and `active_metabolite_name`.
5. **Mandatory Verbatim Quote**:
   - Every extracted interaction MUST include a verbatim `evidence_quote` (1–2 sentences copied from the text) supporting the claim.

## Target JSON Output Schema

```json
{
  "pmid": "string|null",
  "doi": "string|null",
  "is_relevant_small_molecule_target_paper": true,
  "records": [
    {
      "target_gene_symbol": "string",
      "target_protein_name": "string",
      "species_name": "string",
      "elicitor_name": "string",
      "parent_compound_name": "string|null",
      "active_metabolite_name": "string|null",
      "interaction_type": "Direct_Binding|Enzymatic_Inhibition|Enzymatic_Substrate_Activation|Molecular_Glue_Complex|Allosteric_Modulation|Genetic_Epistasis_Dependent",
      "mode_of_action": "Agonist|Antagonist_Inhibitor|Molecular_Glue|Prodrug_Hydrolysis|Priming_Modulator|Inactive_Negative_Control|Unknown",
      "activity_label": 1,
      "confidence_tier": "Tier1_Structural|Tier1_Biophysical|Tier2_GeneticBiochemical",
      "assay_type": "string",
      "metric_type": "Kd|Ki|IC50|EC50|DeltaTm|Binary|null",
      "metric_relation": "=|<|<=|>|>=|~|null",
      "metric_value": 0.0,
      "metric_unit": "pM|nM|uM|mM|C|None|null",
      "mutagenesis_notes": "string|null",
      "host_pathogen_system": "string|null",
      "growth_defense_tradeoff": "Low_Priming_Preferred|Moderate|High_Growth_Penalty|Context_Dependent|Unknown",
      "evidence_quote": "verbatim sentence(s) from paper"
    }
  ]
}
```
