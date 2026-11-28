import unittest

from biohack.library2 import FRAGMENT_RULE_VERSION, TWO_CUT_RULE_VERSION, parse_candidate, screen_panel


class TwoCutFragmentsTest(unittest.TestCase):
    def test_two_cut_middle_fragment_is_opt_in(self):
        candidate = parse_candidate("diethyl_ether", "CCOCC")
        panel = {
            "spectrum_id": "synthetic",
            "header": {"ADDUCT": "[M+H]+"},
            "peaks": [[19.01784, 1.0]],
        }
        original = screen_panel(panel, [candidate], fragment_rule=FRAGMENT_RULE_VERSION)
        default = screen_panel(panel, [candidate])
        expanded = screen_panel(panel, [candidate], fragment_rule=TWO_CUT_RULE_VERSION)
        self.assertEqual(default, original)
        self.assertEqual(original["candidates"][0]["matched_peak_count"], 0)
        match = expanded["candidates"][0]
        self.assertEqual(match["matched_mz"], [19.01784])
        peaks = match["hypotheses"][0]["fragments"]["peaks"]
        fragment = next(peak for peak in peaks if abs(peak["mz"] - 19.01784) < 1e-5)
        self.assertTrue(all(len(h["bond_cuts"]) == 2 for h in fragment["explanations"]))
