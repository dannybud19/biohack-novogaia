"""Reproduce the local measured-spectrum shortlist check."""

import argparse
import csv
import json
from decimal import Decimal
from pathlib import Path

from biohack.library import read_mgf
from biohack.library2 import load_candidates, read_panels, run, shortlist_panel


LIBRARY_TITLE = "LIB000016"
HEADER_FIELDS = {"PEPMASS", "IONMODE", "ADDUCT", "CHARGE", "FORMULA", "INSTRUMENT_TYPE"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    args = parser.parse_args()
    output = Path("outputs/library2_standin")
    output.mkdir(parents=True, exist_ok=True)

    spectra = read_mgf(args.data / "ms_database/library.mgf")
    try:
        spectrum = next((s for s in spectra if s.meta.get("TITLE") == LIBRARY_TITLE), None)
    finally:
        spectra.close()
    if spectrum is None:
        raise ValueError(f"{LIBRARY_TITLE} was not found in the supplied MGF")

    header = {
        key: value for key, value in spectrum.meta.items()
        if value.lower() != "nan" and (
            key in HEADER_FIELDS or key.startswith(("COLLISION_ENERGY", "NORMALIZED_COLLISION_ENERGY"))
        )
    }
    rounded_mz = format(Decimal(header["PEPMASS"].split()[0]), ".2f")
    peaks = list(zip(spectrum.mz.tolist(), spectrum.intensity.tolist()))
    query_dir = output / "queries"
    query_dir.mkdir(exist_ok=True)
    queries = []
    for label, query_header in (
        ("known_adduct", header),
        ("rounded_precursor", {**header, "PEPMASS": rounded_mz}),
    ):
        path = query_dir / f"{label}.json"
        path.write_text(json.dumps({
            "image": f"{label}.png",
            "panels": [{"spectrum_id": label, "peaks": peaks, "header": query_header}],
        }, indent=2), encoding="utf-8")
        queries.append(path)

    true_key = spectrum.meta["INCHIKEY"][:14]
    reference_candidates, _ = load_candidates(args.data / "candidates/candidates.csv")
    neutral_mz = float(spectrum.meta["PARENT_MASS"])
    nearby = sorted(
        (candidate for candidate in reference_candidates if candidate.inchikey14 != true_key),
        key=lambda candidate: abs(candidate.exact_mass - neutral_mz),
    )[:2]
    mock_path = output / "mock_candidates.csv"
    with mock_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["candidate_id", "smiles"])
        writer.writerow(["mock_01", "CCOC(=O)C(N)Cc1cc2ccccc2[nH]1"])
        writer.writerow(["mock_02", spectrum.meta["SMILES"]])
        for index, candidate in enumerate(nearby, start=3):
            writer.writerow([f"mock_{index:02}", candidate.smiles])

    answer_path = output / "answer_key.json"
    answer_path.write_text(json.dumps({"inchikey14": true_key}, indent=2), encoding="utf-8")
    answer = json.loads(answer_path.read_text(encoding="utf-8"))
    for query in queries:
        result_path = output / f"{query.stem}_shortlist.jsonl"
        rejected = run(mock_path, query, result_path, ppm=2, shortlist_only=True)
        assert not rejected, rejected
        with result_path.open(encoding="utf-8") as stream:
            next(stream)  # Run metadata.
            record = json.loads(next(stream))
        mass = record["mass_screening"]
        survived = any(c["inchikey14"] == answer["inchikey14"] for c in record["candidates"])
        print(
            f"{record['spectrum_id']}: observed={mass['observed_mz']:.8f}, "
            f"adducts={', '.join(mass['adduct_hypotheses'])}, "
            f"half-window=±{mass['window_da']:.8f} Da, "
            f"retained={record['n_candidates_retained']}, true_survived={survived}"
        )
        assert mass["status"] == "applied"
        assert mass["adduct_hypotheses"] == ["[M+H]+"]
        assert survived
        assert record["n_candidates_retained"] == 2
        if query.stem == "rounded_precursor":
            true_match = next(c for c in record["candidates"] if c["inchikey14"] == true_key)
            assert abs(true_match["hypotheses"][0]["mass_error_da"]) > mass["observed_mz"] * 2e-6

    panel = next(read_panels(queries[0]))
    del panel["header"]["PEPMASS"]
    candidates, _ = load_candidates(mock_path)
    skipped = shortlist_panel(panel, candidates, ppm=2)
    assert skipped["mass_screening"]["status"] == "skipped"
    assert skipped["mass_screening"]["window_da"] is None
    assert skipped["n_candidates_retained"] == 2
    print(f"missing_precursor: status=skipped, retained={skipped['n_candidates_retained']}")


if __name__ == "__main__":
    main()
