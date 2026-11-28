
"""Run Library 1 matching with checkpoints and resume support."""

import csv
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, "src")

from biohack.match import load_library, search


INPUT_DIR = Path("outputs/extracted")
OUTPUT_FILE = Path("outputs/ids_library1.csv")
CHECKPOINT_FILE = Path("outputs/ids_library1.checkpoint.csv")
STATE_FILE = Path("outputs/ids_library1.progress.json")

CHECKPOINT_EVERY = 10

COLUMNS = [
    "spectrum_id",
    "smiles",
    "inchikey14",
    "score",
    "n_matched_peaks",
    "runner_up_smiles",
]


def parse_precursor(header):
    value = header.get("PEPMASS") or header.get("PRECURSOR_MZ")

    if not value:
        return None

    try:
        return float(str(value).split()[0])
    except (ValueError, TypeError):
        return None


def save_state(file_index, byte_offset, counters):
    """Save checkpoint progress safely."""
    state = {
        "next_file_index": file_index,
        "byte_offset": byte_offset,
        **counters,
    }

    temporary = STATE_FILE.with_suffix(".tmp")
    temporary.write_text(json.dumps(state, indent=2))
    temporary.replace(STATE_FILE)


def main():
    files = sorted(INPUT_DIR.glob("*.json"))

    if not files:
        raise FileNotFoundError("No extracted JSON files found.")

    print(f"Found {len(files)} JSON files.", flush=True)

    print("Loading reference library...", flush=True)
    library = load_library()
    print(f"Loaded {len(library)} reference spectra.", flush=True)

    counters = {
        "total_panels": 0,
        "successful": 0,
        "missing_precursor": 0,
        "empty_panels": 0,
    }

    start_index = 0

    # Resume from the last completed checkpoint.
    if STATE_FILE.exists() and CHECKPOINT_FILE.exists():
        state = json.loads(STATE_FILE.read_text())

        start_index = state["next_file_index"]

        for key in counters:
            counters[key] = state.get(key, 0)

        byte_offset = state["byte_offset"]

        # Discard anything written after the last saved checkpoint.
        with CHECKPOINT_FILE.open("r+b") as checkpoint:
            checkpoint.truncate(byte_offset)

        print(
            f"Resuming from file {start_index + 1}/{len(files)}.",
            flush=True,
        )

    else:
        # Start a completely new run.
        with CHECKPOINT_FILE.open("w", newline="") as checkpoint:
            writer = csv.DictWriter(
                checkpoint,
                fieldnames=COLUMNS,
            )
            writer.writeheader()
            checkpoint.flush()
            os.fsync(checkpoint.fileno())
            byte_offset = checkpoint.tell()

        save_state(start_index, byte_offset, counters)
        print("Starting a new batch.", flush=True)

    with CHECKPOINT_FILE.open("a", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=COLUMNS)

        try:
            for file_index in range(start_index, len(files)):
                file = files[file_index]
                data = json.loads(file.read_text())

                for panel in data.get("panels", []):
                    counters["total_panels"] += 1

                    spectrum_id = panel.get("spectrum_id", "")
                    header = panel.get("header") or {}

                    precursor = parse_precursor(header)
                    ionmode = header.get("IONMODE")

                    if precursor is None:
                        counters["missing_precursor"] += 1

                    peaks = panel.get("peaks") or []

                    if not peaks:
                        counters["empty_panels"] += 1
                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": "",
                            "inchikey14": "",
                            "score": "",
                            "n_matched_peaks": 0,
                            "runner_up_smiles": "",
                        })
                        continue

                    mz = [peak[0] for peak in peaks]
                    intensity = [peak[1] for peak in peaks]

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
                        runner_up = (
                            hits[1][2][2] if len(hits) > 1 else ""
                        )

                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": best_record[2],
                            "inchikey14": best_record[3],
                            "score": round(float(score), 6),
                            "n_matched_peaks": matched_peaks,
                            "runner_up_smiles": runner_up,
                        })
                        counters["successful"] += 1

                    else:
                        writer.writerow({
                            "spectrum_id": spectrum_id,
                            "smiles": "",
                            "inchikey14": "",
                            "score": "",
                            "n_matched_peaks": 0,
                            "runner_up_smiles": "",
                        })

                # Checkpoint after every 100 completed JSON files.
                completed = file_index + 1

                if (
                    completed % CHECKPOINT_EVERY == 0
                    or completed == len(files)
                ):
                    csvfile.flush()
                    os.fsync(csvfile.fileno())

                    byte_offset = csvfile.tell()

                    save_state(
                        completed,
                        byte_offset,
                        counters,
                    )

                    print(
                        f"CHECKPOINT SAVED | "
                        f"Files: {completed}/{len(files)} | "
                        f"Panels: {counters['total_panels']} | "
                        f"Matches: {counters['successful']}",
                        flush=True,
                    )

        except KeyboardInterrupt:
            print(
                "\nInterrupted. Your last saved checkpoint is safe.",
                flush=True,
            )
            print(
                "Run the same command again to resume.",
                flush=True,
            )
            return

    # Only publish the final CSV after every input file is processed.
    CHECKPOINT_FILE.replace(OUTPUT_FILE)

    if STATE_FILE.exists():
        STATE_FILE.unlink()

    print("\nBATCH COMPLETE", flush=True)
    print("JSON files:", len(files))
    print("Spectrum panels:", counters["total_panels"])
    print("Successful matches:", counters["successful"])
    print("Missing precursor mass:", counters["missing_precursor"])
    print("Empty panels:", counters["empty_panels"])
    print("Output:", OUTPUT_FILE)


if __name__ == "__main__":
    main()
