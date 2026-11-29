import csv
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from biohack.library2 import FRAGMENT_RULE_VERSION, _fragments, parse_candidate, precursor_mz


class PrecursorFallbackTest(TestCase):
    def test_csv_rescues_only_an_empty_mass_window_with_fragment_evidence(self):
        candidate = parse_candidate("SYN001", "CCOC(C)=O")
        adduct = "[M+H]+"
        expected = precursor_mz(candidate, adduct)
        mz = _fragments(candidate.structure, adduct, FRAGMENT_RULE_VERSION)["peaks"][0]["mz"]

        with TemporaryDirectory() as directory:
            root = Path(directory)
            candidates = root / "candidates.csv"
            candidates.write_text(f"candidate_id,smiles\n{candidate.candidate_id},{candidate.smiles}\n")
            extracted = root / "0004.json"
            outside = {"PEPMASS": f"{expected + 1:.6f}"}
            panels = [
                ("0004a", {"PEPMASS": f"{expected:.6f}"}, mz),
                ("0004b", {}, mz),
                ("0004c", outside, mz),
                ("0004d", outside, expected + 100),
                ("0004e", {**outside, "FORMULA": "CH4"}, mz),
                ("0004f", {**outside, "ADDUCT": "[M+unknown]+"}, mz),
                ("0004g", {"PRECURSOR_MZ": outside["PEPMASS"]}, mz),
            ]
            extracted.write_text(json.dumps({"panels": [
                {"spectrum_id": sid, "header": {"ADDUCT": adduct, **header}, "peaks": [[peak, 1.0]]}
                for sid, header, peak in panels
            ]}))

            def predict(name, *flags):
                output = root / f"{name}.csv"
                run = subprocess.run(
                    [sys.executable, "-m", "biohack.library2", "--candidates", str(candidates),
                     "--extracted", str(extracted), "--output", str(output), *flags],
                    check=True, capture_output=True, text=True,
                )
                with output.open(newline="") as stream:
                    return {r["spectrum_id"]: r for r in csv.DictReader(stream)}, run.stderr

            baseline, _ = predict("baseline")
            fallback, log = predict("fallback", "--precursor-fallback")

        self.assertEqual(set(baseline), set(fallback))
        for sid in ("0004a", "0004b"):
            self.assertEqual(baseline[sid], fallback[sid])
            self.assertEqual(fallback[sid]["candidate_id"], "SYN001")
        for sid in ("0004c", "0004g"):
            self.assertEqual(baseline[sid]["candidate_id"], "")
            self.assertEqual(fallback[sid]["candidate_id"], "SYN001")
            self.assertEqual(fallback[sid]["n_candidates_in_mass_window"], "0")
            self.assertIn(f"{sid}: precursor fallback", log)
        for sid in ("0004d", "0004e", "0004f"):
            self.assertEqual(fallback[sid]["candidate_id"], "")
        self.assertIn("adduct=[M+H]+ mass_error_da=-1.000000", log)
        self.assertNotIn("0004f: precursor fallback", log)
