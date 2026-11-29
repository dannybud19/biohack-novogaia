import json
import tempfile
import unittest
from pathlib import Path

from biohack.evaluate import evaluate_extraction


class ExtractionEvaluationTest(unittest.TestCase):
    def test_stacked_ids_missing_prediction_and_metrics(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            extracted = root / "0004.json"
            extracted.write_text(json.dumps({"panels": [{
                "spectrum_id": "0004a",
                "peaks": [[50.05, 0.8], [90, 0.5]],
                "header": {"PEPMASS": 100.001, "IONMODE": "positive"},
            }]}))
            truth = root / "truth.mgf"
            truth.write_text(
                "BEGIN IONS\nTITLE=0004a\nPEPMASS=100\nIONMODE=Positive\n"
                "50 1\n70 0.5\nEND IONS\n"
                "BEGIN IONS\nTITLE=0004b\nPEPMASS=200\n60 1\nEND IONS\n"
            )
            first, second = evaluate_extraction(extracted, truth)
            self.assertEqual([first["spectrum_id"], second["spectrum_id"]], ["0004a", "0004b"])
            self.assertEqual((first["matched_peaks"], first["recall"], first["precision"]), (1, 0.5, 0.5))
            self.assertAlmostEqual(first["mean_absolute_mz_error"], 0.05)
            self.assertAlmostEqual(first["mean_absolute_intensity_error"], 0.2)
            self.assertEqual(first["header_accuracy"], 1.0)
            self.assertFalse(second["prediction_present"])
            self.assertEqual(second["recall"], 0)
            self.assertEqual(second["header_accuracy"], 0)
