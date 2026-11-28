
"""Run Library 1 matching on all extracted spectrum panels."""

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, "src")

from biohack.match import load_library, search


INPUT_DIR = Path("outputs/extracted")
OUTPUT_FILE = Path("outputs/ids_library1.csv")


def parse_precursor(header):
    """Read precursor mass from an extracted spectrum header."""

    value = header.get("PEPMASS") or header.get("PRECURSOR_MZ")

    if not value:
        return None

    try:
        return float(str(value).split()[0])
    except (ValueError, TypeError):
        return None


def main():
    files = sorted(INPUT_DIR.glob("*.json"))

    if not files:
        raise FileNotFoundError(
            f"No JSON files found in {INPUT_DIR}"
        )

    print(f"Found {len(files)} JSON files.")

    print("Loading reference library...")
    library = load_library()

    print(f"Loaded {len(library)} reference spectra.")

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    columns = [
        "spectrum_id",
        "smiles",
        "inchikey14",
        "score",
        "n_matched_peaks",
        "runner_up_smiles",
    ]

    total_panels = 0
    successful = 0
    missing_precursor = 0
    errors = 0

    with OUTPUT_FILE.open("w", newline="") as csvfile:
        writer = csv.DictWriter(
            csvfile,
            fieldnames=columns
        )
        writer.writeheader()

        for file_index, file in enumerate(files, start=1):

            try:
                data = json.loads(file.read_text())

                for panel in data.get("panels", []):
                    total_panels += 1

                    spectrum_id = panel.get("spectrum_id", "")

                    header = panel.get("header") or {}
                    precursor = parse_precursor(header)
                    ionmode = header.get("IONMODE")

                    if precursor is None:
                        missing_precursor += 1

                    peaks = panel.get("peaks") or []

                    mz = [peak[0] for peak in peaks]
                    intensity = [peak[1] for peak in peaks]

                    if not mz:
                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": "",
                            "inchikey14": "",
                            "score": "",
                            "n_matched_peaks": 0,
                            "runner_up_smiles": "",
                        })
                        continue

                    hits, candidate_count = search(
                        library,
                        precursor=precursor,
                        mz=mz,
                        intensity=intensity,
                        ionmode=ionmode,
                        top=5,
                    )

                    if hits:
                        score, matched_peaks, best_record = hits[0]

                        runner_up_smiles = (
                            hits[1][2][2] if len(hits) > 1 else ""
                        )

                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": best_record[2],
                            "inchikey14": best_record[3],
                            "score": round(float(score), 6),
                            "n_matched_peaks": matched_peaks,
                            "runner_up_smiles": runner_up_smiles,
                        })

                        successful += 1

                    else:
                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": "",
                            "inchikey14": "",
                            "score": "",
                            "n_matched_peaks": 0,
                            "runner_up_smiles": "",
                        })

            except Exception as error:
                errors += 1
                print(f"Error in {file.name}: {error}")

            if file_index % 100 == 0:
                print(
                    f"Processed {file_index}/{len(files)} files; "
                    f"{total_panels} panels so far."
                )

    print("\nBatch matching finished.")
    print("JSON files:", len(files))
    print("Spectrum panels:", total_panels)
    print("Successful matches:", successful)
    print("Panels without precursor mass:", missing_precursor)
    print("Files with errors:", errors)
    print("Output:", OUTPUT_FILE)


if __name__ == "__main__":
    main()
