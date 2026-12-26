"""Unit tests for API parsers, PDB binding pocket extraction, and Europe PMC triage."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from elitargetdb.alignment import compute_pocket_conservation_from_aligned_pair
from elitargetdb.apis import extract_pdb_binding_pocket, filter_biological_ligands

# Import triage function from Pipeline 02
sys.path.insert(0, str(ROOT / "pipelines"))
import importlib.util

_spec = importlib.util.spec_from_file_location(
    "pipe02", ROOT / "pipelines" / "02_harvest_bioassay_and_literature.py"
)
assert _spec and _spec.loader
_pipe02 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_pipe02)


class TestApisAndTriage(unittest.TestCase):
    def test_filter_biological_ligands_excludes_solvents(self) -> None:
        mock_entities = [
            {"nonpolymer_comp": {"chem_comp": {"id": "GOL", "name": "Glycerol", "formula_weight": 92.1}}},
            {"nonpolymer_comp": {"chem_comp": {"id": "SO4", "name": "Sulfate", "formula_weight": 96.0}}},
            {
                "nonpolymer_comp": {
                    "chem_comp": {"id": "SAL", "name": "Salicylic acid", "formula_weight": 138.12},
                    "rcsb_chem_comp_descriptor": {"SMILES_stereo": "O=C(O)c1ccccc1O", "InChIKey": "YGSDEFSMJLZEOE-UHFFFAOYSA-N"},
                }
            },
        ]
        ligs = filter_biological_ligands(mock_entities)
        self.assertEqual(len(ligs), 1)
        self.assertEqual(ligs[0]["ccd_id"], "SAL")

    def test_extract_pdb_binding_pocket(self) -> None:
        # Minimal synthetic PDB with one SAL ligand and two nearby protein atoms + one far atom
        pdb_text = "\n".join(
            [
                "ATOM      1  CA  ARG A 419      10.000  10.000  10.000  1.00 20.00           C  ",
                "ATOM      2  OG  SER A  81      12.000  10.000  10.000  1.00 20.00           O  ",
                "ATOM      3  CA  ALA A 999      50.000  50.000  50.000  1.00 20.00           C  ",
                "HETATM    4  C1  SAL A 501      11.000  10.000  10.000  1.00 15.00           C  ",
                "HETATM    5  O1  SAL A 501      11.500  10.500  10.000  1.00 15.00           O  ",
                "END",
            ]
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            p = Path(tmpdir) / "mock.pdb"
            p.write_text(pdb_text, encoding="utf-8")
            pocket = extract_pdb_binding_pocket(p, "SAL", cutoff_angstrom=5.0)
            self.assertIsNotNone(pocket)
            assert pocket is not None
            self.assertEqual(pocket["ligand_ccd"], "SAL")
            self.assertEqual(pocket["pocket_residues"], ["A:ARG419", "A:SER81"])
            self.assertAlmostEqual(pocket["pocket_center"][0], 11.25, places=2)

    def test_europe_pmc_triage_scoring(self) -> None:
        res_direct = _pipe02.score_paper(
            "Crystal structure of NPR4 reveals salicylic acid binding in plant immunity",
            "Using ITC and X-ray crystallography we determined Kd = 23 nM for direct binding to NPR4 in Arabidopsis.",
        )
        self.assertEqual(res_direct["triage_bucket"], "Tier1_DirectBinding_Priority")

        res_sar = _pipe02.score_paper(
            "Synthesis and SAR of novel benzothiadiazole derivatives as plant activators",
            "We synthesized 32 derivatives and measured EC50 against rice blast and systemic acquired resistance.",
        )
        self.assertEqual(res_sar["triage_bucket"], "Agrochem_SAR_Priority")

    def test_pocket_conservation_mapper(self) -> None:
        # Reference sequence: M A R S L V (pos 1..6), pocket residues at R3 and S4
        conserved = compute_pocket_conservation_from_aligned_pair(
            "MARSLV", "MARSLV", ["A:ARG3", "A:SER4"]
        )
        self.assertEqual(conserved["transfer_confidence"], "High")
        self.assertEqual(conserved["pocket_seq_identity"], 1.0)
        self.assertEqual(conserved["key_residues_conserved"], 1)

        mutated = compute_pocket_conservation_from_aligned_pair(
            "MARSLV", "MAASLV", ["A:ARG3", "A:SER4"]
        )
        self.assertEqual(mutated["key_residues_conserved"], 0)
        self.assertEqual(mutated["transfer_confidence"], "Low_Excluded")

    def test_quote_grounding_and_pdb_filter(self) -> None:
        spec4 = importlib.util.spec_from_file_location(
            "pipe04", ROOT / "pipelines" / "04_ingest_pdb_immune_complexes.py"
        )
        assert spec4 and spec4.loader
        pipe04 = importlib.util.module_from_spec(spec4)
        spec4.loader.exec_module(pipe04)

        spec5 = importlib.util.spec_from_file_location(
            "pipe05", ROOT / "pipelines" / "05_ingest_literature_extractions.py"
        )
        assert spec5 and spec5.loader
        pipe05 = importlib.util.module_from_spec(spec5)
        spec5.loader.exec_module(pipe05)

        self.assertTrue(
            pipe04.is_immune_relevant_pdb(
                {
                    "ligand_ccd": "SAL",
                    "ligand_smiles": "O=C(O)c1ccccc1O",
                    "uniprot_id": "Q5ICL9",
                    "title": "Structural basis of salicylic acid perception by NPR4",
                    "protein_description": "Regulatory protein NPR4",
                    "ligand_name": "2-HYDROXYBENZOIC ACID",
                }
            )
        )
        self.assertFalse(
            pipe04.is_immune_relevant_pdb(
                {
                    "ligand_ccd": "PLM",
                    "ligand_smiles": "CCCCCCCCCCCCCCCC(=O)O",
                    "uniprot_id": "P93002",
                    "title": "NPR1 with palmitic acid artifact",
                    "protein_description": "Regulatory protein NPR1",
                    "ligand_name": "PALMITIC ACID",
                }
            )
        )
        self.assertTrue(
            pipe05.verify_quote_grounding(
                "CPK28 was identified as a target of MET.",
                "In this study, CALCIUM-DEPENDENT PROTEIN KINASE 28 (CPK28) was identified as a target of MET.",
            )
        )
        self.assertFalse(
            pipe05.verify_quote_grounding(
                "Completely fabricated sentence with fake Kd 1 nM.",
                "In this study, CALCIUM-DEPENDENT PROTEIN KINASE 28 (CPK28) was identified as a target of MET.",
            )
        )

    def test_quantitative_activity_classifier(self) -> None:
        spec6 = importlib.util.spec_from_file_location(
            "pipe06", ROOT / "pipelines" / "06_harvest_quantitative_affinities.py"
        )
        assert spec6 and spec6.loader
        pipe06 = importlib.util.module_from_spec(spec6)
        spec6.loader.exec_module(pipe06)

        self.assertEqual(pipe06.classify_activity("Active", "IC50", "=", 6.5), 1)
        self.assertEqual(pipe06.classify_activity("Inactive", "IC50", ">", 4.0), 0)
        self.assertEqual(pipe06.classify_activity(None, "Kd", "=", 3.5), 0)
        self.assertEqual(pipe06.normalize_metric_type("AC50"), "EC50")
        self.assertEqual(pipe06.normalize_unit("µM"), "uM")

    def test_candidate_targetome_classifier(self) -> None:
        spec7 = importlib.util.spec_from_file_location(
            "pipe07", ROOT / "pipelines" / "07_harvest_plant_targetome.py"
        )
        assert spec7 and spec7.loader
        pipe07 = importlib.util.module_from_spec(spec7)
        spec7.loader.exec_module(pipe07)

        res = pipe07.classify_candidate_protein(
            {
                "Entry": "Q9C768",
                "Entry Name": "UGT76B1_ARATH",
                "Reviewed": "reviewed",
                "Protein names": "UDP-glycosyltransferase 76B1",
                "Gene Names": "UGT76B1 At3g11340",
                "Organism": "Arabidopsis thaliana (Mouse-ear cress)",
                "Organism (ID)": "3702",
                "Length": "448",
                "Sequence": "MEE",
                "Subcellular location [CC]": "Cytoplasm.",
                "AlphaFoldDB": "Q9C768;",
                "Pfam": "PF00201;",
                "Gene Ontology (biological process)": "negative regulation of defense response; salicylic acid metabolic process",
                "Gene Ontology (molecular function)": "UDP-glycosyltransferase activity",
                "Keywords": "Plant defense; Transferase",
            }
        )
        self.assertEqual(res["druggable_family"], "UGT_Glycosyltransferase")
        self.assertEqual(res["is_immune_related"], 1)
        self.assertEqual(res["is_negative_regulator_brake"], 1)
        self.assertEqual(res["elicitor_target_priority"], "Priority_1_HighPotential")
        self.assertGreaterEqual(res["priority_score"], 80)

        # Regression checks: PP2CA (not Kinase), SNC1 (NLR not Hydrolase), CRY2 (not brake), TIFY10A (disordered JAZ)
        pp2ca = pipe07.classify_candidate_protein(
            {
                "Entry": "P49598", "Reviewed": "reviewed", "Protein names": "Protein phosphatase 2C 37",
                "Gene Names": "PP2CA", "Organism": "Arabidopsis thaliana", "Organism (ID)": "3702",
                "Length": "399", "Sequence": "M", "Pfam": "PF00481;",
                "Gene Ontology (molecular function)": "protein kinase binding; protein serine/threonine phosphatase activity",
                "Gene Ontology (biological process)": "abscisic acid-activated signaling pathway; defense response",
            }
        )
        self.assertEqual(pp2ca["druggable_family"], "Phosphatase_PP2C_MKP")

        snc1 = pipe07.classify_candidate_protein(
            {
                "Entry": "O23530", "Reviewed": "reviewed", "Protein names": "Protein SUPPRESSOR OF npr1-1, CONSTITUTIVE 1",
                "Gene Names": "SNC1", "Organism": "Arabidopsis thaliana", "Organism (ID)": "3702",
                "Length": "1314", "Sequence": "M", "Pfam": "PF00931;PF01582;PF07725;",
                "Gene Ontology (molecular function)": "NAD+ nucleosidase activity",
                "Gene Ontology (biological process)": "defense response; systemic acquired resistance",
            }
        )
        self.assertEqual(snc1["druggable_family"], "NLR_Immune_Receptor")
        self.assertEqual(snc1["is_negative_regulator_brake"], 0)

        cry2 = pipe07.classify_candidate_protein(
            {
                "Entry": "Q96524", "Reviewed": "reviewed", "Protein names": "Cryptochrome-2",
                "Gene Names": "CRY2", "Organism": "Arabidopsis thaliana", "Organism (ID)": "3702",
                "Length": "612", "Sequence": "M", "Pfam": "PF00875;PF03441;",
                "Gene Ontology (biological process)": "photoperiodism; response to blue light",
            }
        )
        self.assertEqual(cry2["druggable_family"], "Other_Plant_Protein")
        self.assertEqual(cry2["is_negative_regulator_brake"], 0)

        jaz = pipe07.classify_candidate_protein(
            {
                "Entry": "Q9LMA8", "Reviewed": "reviewed", "Protein names": "Protein TIFY 10A",
                "Gene Names": "TIFY10A JAZ1", "Organism": "Arabidopsis thaliana", "Organism (ID)": "3702",
                "Length": "253", "Sequence": "M", "Pfam": "PF09425;PF06200;",
                "Gene Ontology (biological process)": "jasmonic acid mediated signaling pathway; defense response",
            }
        )
        self.assertEqual(jaz["druggable_family"], "Disordered_CoRepressor_JAZ")
        self.assertNotEqual(jaz["elicitor_target_priority"], "Priority_1_HighPotential")


if __name__ == "__main__":
    unittest.main()
