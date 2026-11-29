import io
import json
from contextlib import redirect_stdout
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from biohack.evaluate_submission import (
    MoleculePrediction, read_binder_predictions, read_extraction, read_molecule_predictions,
    read_binder_answers, report_binder_scores, read_scoring_rows, report_molecule_scores, score_molecules,
)


class SubmissionReaderTest(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.write_panels("0004.json", "0004")
        self.write_panels("0787.json", "0787a", "0787b")
        self.structures = self.root / "structures.csv"
        self.targets = self.root / "targets.csv"

    def write_panels(self, name, *ids):
        (self.root / name).write_text(json.dumps({"panels": [
            {"spectrum_id": sid, "peaks": [], "header": {}} for sid in ids
        ]}))

    def test_stacked_ids_and_empty_vs_missing(self):
        panels = read_extraction(self.root)
        self.assertEqual(list(panels), ["0004", "0787a", "0787b"])
        self.structures.write_text("spectrum_id,smiles,inchikey14\n0004,CCO,\n0787a,,\n")
        molecules = read_molecule_predictions(self.structures, panels)
        self.assertFalse(molecules["0004"].is_empty)
        self.assertTrue(molecules["0787a"].is_empty)
        self.assertNotIn("0787b", molecules)
        self.targets.write_text("target_id,spectrum_id,rank\n1,0787b,1\n1,,2\n2,0787b,1\n")
        binders = read_binder_predictions(self.targets, panels)
        self.assertEqual(binders, {"1": {1: "0787b", 2: ""}, "2": {1: "0787b"}})

    def test_duplicate_extraction(self):
        self.write_panels("duplicate.json", "0787b")
        with self.assertRaisesRegex(ValueError, "duplicate extracted spectrum_id '0787b'"):
            read_extraction(self.root)

    def test_duplicate_molecule_prediction(self):
        self.structures.write_text("spectrum_id,smiles,inchikey14\n0004,CCO,\n0004,CCC,\n")
        with self.assertRaisesRegex(ValueError, "structures.csv:3: duplicate molecule spectrum_id '0004'"):
            read_molecule_predictions(self.structures, read_extraction(self.root))

    def test_unknown_binder_id(self):
        self.targets.write_text("target_id,spectrum_id,rank\n1,0787c,1\n")
        with self.assertRaisesRegex(ValueError, "targets.csv:2: spectrum_id '0787c' absent from extraction"):
            read_binder_predictions(self.targets, read_extraction(self.root))

    def test_invalid_headers_and_row_width(self):
        cases = [
            ("spectrum_id,smile,inchikey14\n", "missing columns: smiles"),
            ("spectrum_id,smiles,smiles,inchikey14\n", "repeated CSV column names: smiles"),
            ("spectrum_id,smiles,inchikey14,score\n", "expected final structures.csv.*unexpected columns: score"),
            ("spectrum_id,smiles,inchikey14\n0004,CCO\n", "malformed row: expected 3 fields, found 2"),
        ]
        for content, message in cases:
            with self.subTest(message=message):
                self.structures.write_text(content)
                with self.assertRaisesRegex(ValueError, message):
                    read_molecule_predictions(self.structures, read_extraction(self.root))

    def test_four_scoring_outcomes_and_denominators(self):
        predictions = self.root / "predictions.csv"
        predictions.write_text("spectrum_id,smiles\n0004,OCC\n0787a,CCC\n0787b,\n")
        answers = {sid: MoleculePrediction("CCO", "") for sid in ("0004", "0787a", "0787b", "0787c")}
        audit = score_molecules(read_scoring_rows(predictions), answers)
        self.assertEqual([row["outcome"] for row in audit], ["correct", "wrong", "no_call", "missing"])
        output = io.StringIO()
        with redirect_stdout(output):
            report_molecule_scores(audit)
        self.assertIn("top-1=1/4 (25.00%)", output.getvalue())
        self.assertIn("accuracy among valid calls=1/2 (50.00%)", output.getvalue())

    def test_conflicting_key_and_smiles_is_invalid(self):
        predictions = {"0004": MoleculePrediction("CCC", "LFQSCWFLJHTTHZ")}
        answers = {"0004": MoleculePrediction("", "LFQSCWFLJHTTHZ")}
        [row] = score_molecules(predictions, answers)
        self.assertEqual(row["outcome"], "invalid")
        self.assertIn("disagree", row["reason"])

    def test_connectivity_agrees_across_stereoisomers(self):
        answers = {"0004": MoleculePrediction("C[C@H](O)Cl", "")}
        predictions = {"0004": MoleculePrediction("C[C@@H](O)Cl", "")}
        [row] = score_molecules(predictions, answers)
        self.assertEqual(row["outcome"], "correct")

    def test_labelled_binder_ranks_and_empty_target(self):
        self.targets.write_text("target_id,spectrum_id,rank\n1,0004,1\n2,0787a,1\n2,0787b,2\n")
        answers = self.root / "binder_answers.csv"
        answers.write_text("target_id,spectrum_id\n1,0004\n2,0787b\n3,0787a\n")
        picks = read_binder_predictions(self.targets, read_extraction(self.root))
        output = io.StringIO()
        with redirect_stdout(output):
            report_binder_scores(picks, read_binder_answers(answers))
        report = output.getvalue()
        self.assertIn("Target 1: 1 guesses; correct rank: 1", report)
        self.assertIn("Target 2: 2 guesses; correct rank: 2", report)
        self.assertIn("Target 3: 0 guesses; correct rank: miss", report)
        self.assertIn("Binder top-1: 1/3; top-3: 2/3", report)

    def test_invalid_binder_rank_sequences_and_ids(self):
        cases = [
            ("1,0004,1\n1,0787a,1\n", "duplicate rank 1"),
            ("1,0004,1\n1,0004,2\n", "duplicate binder spectrum_id '0004'"),
            ("1,0004,2\n", "consecutive starting at 1"),
            ("1,0004,4\n", "rank must be an integer from 1 to 3"),
            ("6,0004,1\n", "unknown target_id '6'"),
        ]
        for rows, message in cases:
            with self.subTest(message=message):
                self.targets.write_text("target_id,spectrum_id,rank\n" + rows)
                with self.assertRaisesRegex(ValueError, message):
                    read_binder_predictions(self.targets, read_extraction(self.root))

    def test_binder_without_answer_key(self):
        self.targets.write_text("target_id,spectrum_id,rank\n1,0004,1\n")
        output = io.StringIO()
        with redirect_stdout(output):
            report_binder_scores(read_binder_predictions(self.targets))
        self.assertIn("Target 5: 0 guesses; correct rank: unavailable", output.getvalue())
        self.assertIn("Binder top-1 and top-3: unavailable (no answer key)", output.getvalue())

    def test_handoff_verifies_exact_structure_and_flags_wrong_structure(self):
        from biohack.audit_handoff import audit_handoff

        self.targets.write_text("target_id,spectrum_id,rank\n1,0004,1\n2,0787a,1\n")
        picks = read_binder_predictions(self.targets, read_extraction(self.root))
        links = self.root / "ligand_map.csv"
        manifest = self.root / "ligands.csv"
        docking = self.root / "docking.csv"
        ranker = self.root / "ranker_audit.csv"
        links.write_text("spectrum_id,ligand_id,smiles\n0004,L1,CCO\n0787a,L2,CCC\n")
        manifest.write_text("ligand_id,smiles\nL1,CCO\nL2,CCC\n")
        docking.write_text("target_id,spectrum_id,ligand_id,smiles,score,pose_file\n"
                           "1,0004,L1,CCO,-8,pose1.sdf\n2,0787a,L2,COC,-7,pose2.sdf\n")
        ranker.write_text("target_id,spectrum_id,rank,docking_row,matched_ligand_id,matched_smiles\n"
                          "1,0004,1,2,L1,CCO\n2,0787a,1,3,L2,CCC\n")
        rows, issues = audit_handoff(picks, ligand_map=links, manifest=manifest,
                                    docking=docking, rank_audit=ranker)
        self.assertEqual(issues, [])
        self.assertEqual([row["status"] for row in rows], ["verified", "conflict"])
        self.assertEqual(rows[0]["ligand_id"], "L1")
        self.assertEqual(rows[1]["reason"], "docked SMILES conflicts with manifest structure")

    def test_handoff_reports_ambiguity_and_missing_ranker_audit(self):
        from biohack.audit_handoff import audit_handoff

        links = self.root / "ligand_map.csv"
        manifest = self.root / "ligands.csv"
        docking = self.root / "docking.csv"
        links.write_text("spectrum_id,ligand_id,smiles\n0004,L1,CCO\n0004,L2,CCC\n")
        manifest.write_text("ligand_id,smiles\nL1,CCO\nL2,CCC\n")
        docking.write_text("target_id,spectrum_id,score\n1,0004,-8\n")
        [row], _ = audit_handoff({"1": {1: "0004"}}, ligand_map=links,
                                 manifest=manifest, docking=docking)
        self.assertEqual(row["status"], "unverified")
        self.assertIn("competing structures", row["reason"])
        self.assertIn("missing ranker audit", row["reason"])
