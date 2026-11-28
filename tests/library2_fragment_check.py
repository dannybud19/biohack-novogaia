"""Check fragment ranking against controlled peaks and the local stand-in."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from biohack.library2 import (
    FRAGMENT_TOLERANCE_DA,
    _match_fragments,
    load_candidates,
    parse_candidate,
    read_panels,
    screen_panel,
)


def show_rankings(record):
    for rank, candidate in enumerate(record["candidates"][:5], start=1):
        print(
            f"  {rank}. {candidate['candidate_id']} score={candidate['score']:.6f} "
            f"matched={candidate['matched_peak_count']} m/z={candidate['matched_mz']}"
        )


def check_known_answer():
    candidates = [parse_candidate("ethanol", "CCO"), parse_candidate("propanol", "CCCO")]
    record = screen_panel({
        "spectrum_id": "synthetic",
        "header": {"ADDUCT": "[M+H]+"},
        "peaks": [[33.03349, 25], [47.04914, 75]],
    }, candidates, fragment_da=0.001)
    winner, runner_up = record["candidates"]
    assert winner["candidate_id"] == "propanol"
    assert winner["matched_mz"] == [33.03349, 47.04914]
    assert math.isclose(winner["score"], 1.0)
    assert runner_up["matched_mz"] == [33.03349]
    assert math.isclose(runner_up["score"], 0.25)
    explanation = winner["hypotheses"][0]["fragments"]["peaks"][0]["explanations"][0]
    assert explanation["formula"] and explanation["predicted_mz"] > 0
    assert len(explanation["bond_cut"]) == 2
    print("Known answer PASS")
    show_rankings(record)

    # The strongest observed peak can use either mass; the weaker one can
    # only use the first. The duplicate must not create a third match.
    matching = _match_fragments(
        [[100.01, 8], [99.99, 4], [100, 2]], [100, 100, 100.02], 0.011,
    )
    assert matching["matched_mz"] == [99.99, 100.01]
    assert math.isclose(matching["score"], 12 / 14)
    print("One-to-one and duplicate masses PASS")


def check_standin(folder, fragment_da):
    candidates, rejected = load_candidates(folder / "mock_candidates.csv")
    assert not rejected, rejected
    panel = next(read_panels(folder / "queries/known_adduct.json"))
    record = screen_panel(panel, candidates, ppm=2, fragment_da=fragment_da)
    print(f"Measured stand-in (fragment tolerance ±{fragment_da:g} Da)")
    show_rankings(record)

    answer = json.loads((folder / "answer_key.json").read_text(encoding="utf-8"))
    ranking = record["candidates"]
    for rank, candidate in enumerate(ranking, start=1):
        if candidate["inchikey14"] == answer["inchikey14"]:
            print(f"True structure rank: {rank}/{len(ranking)}; survived mass filter: yes")
            if rank > 1:
                winner = ranking[0]
                extra = Counter(winner["matched_mz"]) - Counter(candidate["matched_mz"])
                print(f"Winner-only matched m/z: {sorted(extra.elements())}")
            return
    print("True structure rank: unranked; survived mass filter: no")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--standin", type=Path, default=Path("outputs/library2_standin"))
    parser.add_argument("--fragment-da", type=float, default=FRAGMENT_TOLERANCE_DA)
    args = parser.parse_args()
    check_known_answer()
    check_standin(args.standin, args.fragment_da)


if __name__ == "__main__":
    main()
