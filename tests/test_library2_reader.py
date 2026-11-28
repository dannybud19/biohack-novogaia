import csv
import io
import json
from contextlib import redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from biohack.library2 import read_panels, run_csv


FIXTURE = Path(__file__).parent / "fixtures" / "library2" / "0004.json"


class ReadPanelsTest(unittest.TestCase):
    def test_reads_file_and_directory(self):
        for source in (FIXTURE, FIXTURE.parent):
            with self.subTest(source=source):
                first, second = list(read_panels(source))
                self.assertEqual([first["spectrum_id"], second["spectrum_id"]], ["0004a", "0004b"])
                self.assertEqual(first["peaks"], [[71.25, 0.5], [112.5, 1.0]])
                self.assertEqual(second["peaks"], [[82.5, 0], [123.75, 1.0]])
                self.assertEqual(
                    first["header"],
                    {"PEPMASS": "200.1200", "ADDUCT": "[M+H]+", "CHARGE": "1+"},
                )
                self.assertEqual(second["header"], {"IONMODE": "positive"})

    def test_invalid_peak_reports_filename_and_spectrum_id(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / FIXTURE.name
            image = json.loads(FIXTURE.read_text(encoding="utf-8"))
            image["panels"][1]["peaks"] = [[82.5]]
            path.write_text(json.dumps(image), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, r"0004\.json.*0004b.*peak 1"):
                list(read_panels(path))

    def test_batch_skips_invalid_panel_and_scores_next_panel(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            image = root / "two_panels.json"
            image.write_text(json.dumps({"panels": [
                {"spectrum_id": "0004a", "header": {}, "peaks": [[-1, 5], [0, 20]]},
                {"spectrum_id": "0004b", "header": {"ADDUCT": "[M+H]+"},
                 "peaks": [[33.03349, 1]]},
            ]}), encoding="utf-8")
            candidates = root / "candidates.csv"
            candidates.write_text("candidate_id,smiles\nethanol,CCO\n", encoding="utf-8")
            output = root / "predictions.csv"
            debug = io.StringIO()
            with redirect_stderr(debug):
                self.assertEqual(run_csv(candidates, image, output), (2, 1))

            with output.open(newline="", encoding="utf-8") as stream:
                first, second = csv.DictReader(stream)
            self.assertEqual(first["spectrum_id"], "0004a")
            self.assertTrue(all(not value for key, value in first.items() if key != "spectrum_id"))
            self.assertEqual(second["spectrum_id"], "0004b")
            self.assertEqual(second["candidate_id"], "ethanol")
            self.assertEqual(float(second["score"]), 1.0)
            self.assertIn(
                "two_panels.json: panel 1 (spectrum_id='0004a'), peak 1: "
                "invalid m/z or intensity (value=[-1, 5])",
                debug.getvalue(),
            )
            self.assertNotIn("peak 2", debug.getvalue())

    def test_default_batch_uses_mass_only_for_usable_pepmass(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            image = root / "query.json"
            panels = [
                {"spectrum_id": "0004a", "header": {"PEPMASS": "69.03109", "ADDUCT": "[M+Na]+"},
                 "peaks": [[33.03349, 1]]},
                {"spectrum_id": "0004b", "header": {"ADDUCT": "[M+H]+"},
                 "peaks": [[33.03349, 1]]},
                {"spectrum_id": "0004c", "header": {"PEPMASS": "unreadable", "ADDUCT": "[M+H]+"},
                 "peaks": [[33.03349, 1]]},
            ]
            image.write_text(json.dumps({"panels": panels}), encoding="utf-8")
            candidates = root / "candidates.csv"
            candidates.write_text("candidate_id,smiles\nethanol,CCO\n", encoding="utf-8")
            output = root / "predictions.csv"
            debug = io.StringIO()
            with redirect_stderr(debug):
                self.assertEqual(run_csv(candidates, image, output), (3, 0))
            with output.open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([row["candidate_id"] for row in rows], ["ethanol"] * 3)
            self.assertEqual(rows[0]["n_candidates_in_mass_window"], "1")
            self.assertEqual(rows[0]["score"], "")
            self.assertEqual([float(row["score"]) for row in rows[1:]], [1.0, 1.0])
            self.assertIn("0004a: auto selected mass-only", debug.getvalue())
            self.assertIn("0004b: auto selected fragment-only", debug.getvalue())
            self.assertIn("0004c: auto selected fragment-only", debug.getvalue())
