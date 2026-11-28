"""Validate the Library 2 CSV CLI with the generated local stand-in."""

import csv
import json
import re
import subprocess
import sys
from pathlib import Path

from rdkit import Chem


HEADER = [
    "spectrum_id", "candidate_id", "smiles", "inchikey14", "score",
    "n_candidates_in_mass_window",
]
STANDIN = Path("outputs/library2_standin")


def run_sample(source, destination):
    return subprocess.run([
        sys.executable, "-m", "biohack.library2",
        "--extracted", str(source),
        "--candidates", str(STANDIN / "mock_candidates.csv"),
        "--output", str(destination),
        "--ppm", "2",
        "--ranking", "fragment-only",
    ], capture_output=True, check=True, text=True).stderr


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == HEADER, reader.fieldnames
        return list(reader)


def validate_call(row, candidates):
    assert row["candidate_id"] == "mock_01", row
    assert row["smiles"] == candidates[row["candidate_id"]], row
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(row["smiles"]))[:14]
    assert re.fullmatch("[A-Z]{14}", row["inchikey14"]) and row["inchikey14"] == key, row
    assert 0 < float(row["score"]) <= 1, row
    assert row["n_candidates_in_mass_window"] == "2", row


def main():
    output = STANDIN / "runner_validation"
    output.mkdir(parents=True, exist_ok=True)
    source = STANDIN / "queries/known_adduct.json"
    with (STANDIN / "mock_candidates.csv").open(newline="", encoding="utf-8") as stream:
        candidates = {row["candidate_id"]: row["smiles"] for row in csv.DictReader(stream)}
    single_csv = output / "single.csv"
    run_sample(source, single_csv)
    rows = read_rows(single_csv)
    assert [row["spectrum_id"] for row in rows] == ["known_adduct"], rows
    validate_call(rows[0], candidates)
    print("PASS stand-in CSV header, spectrum ID, and candidate fields")

    image = json.loads(source.read_text(encoding="utf-8"))
    first = {**image["panels"][0], "spectrum_id": "0004a"}
    second = {**first, "spectrum_id": "0004b",
              "header": {**first["header"], "PEPMASS": "233.13"}}
    sample_dir = output / "two_panel_input"
    sample_dir.mkdir(exist_ok=True)
    (sample_dir / "0004.json").write_text(
        json.dumps({"image": "0004.png", "panels": [first, second]}), encoding="utf-8",
    )
    two_csv = output / "two_panel.csv"
    first_debug = run_sample(sample_dir, two_csv)
    rows = read_rows(two_csv)
    assert [row["spectrum_id"] for row in rows] == ["0004a", "0004b"], rows
    for row in rows:
        validate_call(row, candidates)
        assert f"{row['spectrum_id']}: rank 2 mock_02" in first_debug, first_debug
    print("PASS two-panel directory input preserves both IDs and writes both calls")
    first_csv = two_csv.read_bytes()
    assert run_sample(sample_dir, two_csv) == first_debug
    assert two_csv.read_bytes() == first_csv
    print("PASS repeated run reproduces CSV bytes and debug rankings")

    no_call_json = output / "no_call.json"
    first["header"]["PEPMASS"] = "999.00000"
    no_call_json.write_text(json.dumps({"panels": [first]}), encoding="utf-8")
    no_call_csv = output / "no_call.csv"
    debug = run_sample(no_call_json, no_call_csv)
    assert "0004a: no-call (no compatible candidate in the mass window)" in debug, debug
    assert read_rows(no_call_csv) == [dict(zip(HEADER, ["0004a", "", "", "", "", "0"]))]
    print("PASS no-call keeps the spectrum ID, blanks the call fields, and reports the reason")


if __name__ == "__main__":
    main()
