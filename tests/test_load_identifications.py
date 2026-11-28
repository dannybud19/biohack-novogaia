import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from biohack.load_identifications import load_identifications


class LoadIdentificationsTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.library1 = self.root / "ids_library1.csv"
        self.library2 = self.root / "ids_library2.csv"
        self.extracted = self.root / "extracted"
        self.extracted.mkdir()
        self.library1.write_text(
            "spectrum_id,smiles,inchikey14,score,n_matched_peaks,runner_up_smiles\n"
            "0004a,CCO,LFQSCWFLJHTTHZ,0.8,3,COC\n"
            "0004b, ,,,,\n", encoding="utf-8",
        )
        self.library2.write_text(
            "spectrum_id,candidate_id,smiles,inchikey14,score,n_candidates_in_mass_window\n"
            "0004a,0012,COC,LCGLNKUTAGEVQW,0.0,\n"
            "0004b,0013,CCC,ATUOYWHBWRKTHZ,,2\n", encoding="utf-8",
        )
        self.write_panels("0004.json", "0004a", "0004b")

    def write_panels(self, filename, *ids):
        (self.extracted / filename).write_text(json.dumps({
            "panels": [{"spectrum_id": sid} for sid in ids],
        }), encoding="utf-8")

    def test_stacked_ids_and_scores_stay_separate(self):
        first, _, third, fourth = load_identifications(
            self.library1, self.library2, extracted=self.extracted,
        )
        self.assertEqual((first.spectrum_id, first.source_library), ("0004a", "library1"))
        self.assertEqual((first.similarity_score, first.fragment_score), (0.8, None))
        self.assertEqual((first.n_matched_peaks, first.runner_up_smiles), (3, "COC"))
        self.assertEqual((third.spectrum_id, third.source_library), ("0004a", "library2"))
        self.assertEqual((third.candidate_id, third.similarity_score, third.fragment_score),
                         ("0012", None, 0.0))
        self.assertEqual(third.evidence_status, "fragment")
        self.assertEqual((fourth.spectrum_id, fourth.evidence_status), ("0004b", "mass_only"))

    def test_blank_smiles_is_retained_as_no_call(self):
        rows = load_identifications(self.library1, self.library2)
        self.assertEqual((rows[1].spectrum_id, rows[1].smiles, rows[1].evidence_status),
                         ("0004b", "", "no_call"))

    def test_duplicate_extracted_id_reports_both_locations(self):
        self.write_panels("other.json", "0004a")
        with self.assertRaisesRegex(ValueError, r"other\.json.*duplicate.*0004a.*0004\.json"):
            load_identifications(self.library1, self.library2, extracted=self.extracted)

    def test_missing_column(self):
        self.library2.write_text("spectrum_id,score\n0004a,0.1\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, r"ids_library2\.csv.*missing.*smiles"):
            load_identifications(self.library1, self.library2)

    def test_check_rejects_unknown_csv_id(self):
        self.write_panels("0004.json", "0004a")
        with self.assertRaisesRegex(ValueError, r"0004b.*absent from extracted JSON"):
            load_identifications(self.library1, self.library2, extracted=self.extracted)
