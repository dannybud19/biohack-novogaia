import unittest

from biohack.library2 import rank_candidates


def candidate(identifier, error, score, *, adduct="[M+H]+", supported=True):
    return {
        "candidate_id": identifier,
        "inchikey14": identifier,
        "structure": identifier,
        "hypotheses": [{
            "adduct": adduct,
            "mass_error_da": error,
            "score": score,
            "fragments": {"status": "ok" if supported else "unsupported_ion"},
        }],
    }


class HybridRankingTest(unittest.TestCase):
    def test_fragments_break_numerical_mass_tie(self):
        record = {
            "mass_screening": {"observed_mz": 200.0},
            "candidates": [
                candidate("A", 0.0001, 0.0),
                candidate("B", 0.0001 + 1e-12, 0.25),
            ],
        }
        mass, _ = rank_candidates(record, "mass-only")
        hybrid, reason = rank_candidates(record, "hybrid")
        self.assertEqual(mass[0]["candidate_id"], "A")
        self.assertEqual(hybrid[0]["candidate_id"], "B")
        self.assertIn("broke numerical mass tie", reason)

    def test_unsupported_adduct_does_not_discard_mass_winner(self):
        record = {
            "mass_screening": {"observed_mz": 200.0},
            "candidates": [
                candidate("A", 0.0001, 0.0, adduct="[M+K]+", supported=False),
                candidate("B", 0.0001, 0.25),
            ],
        }
        fragment, _ = rank_candidates(record, "fragment-only")
        hybrid, reason = rank_candidates(record, "hybrid")
        self.assertEqual(fragment[0]["candidate_id"], "B")
        self.assertEqual(hybrid[0]["candidate_id"], "A")
        self.assertIn("unsupported fragment ion", reason)
