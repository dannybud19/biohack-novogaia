"""The whole pipeline: spectrum images in, every submission file out.

    uv run python -m biohack                          run every stage
    uv run python -m biohack --skip-extract           reuse outputs/extracted/
    uv run python -m biohack --skip-extract --skip-library1
                                                      rerun Library 2, the merge and targets

Stages, each reading the previous stage's files:

    1 extract    images -> outputs/extracted/*.json, submission_files/spectra.mgf  (biohack.extract)
    2 library1   every spectrum -> outputs/ids_library1.csv                   (biohack.run_library1)
    3 library2   spectra Library 1 is unsure of -> outputs/ids_library2.csv   (biohack.library2)
    4 merge      -> submission_files/structures.csv
    5 targets    -> submission_files/targets.csv (manual picks, else a placeholder)

The stage modules belong to their owners; this file only calls them. No network is used.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import json
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from biohack import extract, library2, run_library1
from biohack.library import read_mgf

EXTRACTED = extract.OUT
SPECTRA = extract.MGF
LIBRARY1_CSV = run_library1.OUTPUT_FILE
LIBRARY2_CSV = library2.OUTPUT_PATH
WORK = Path("outputs/pipeline")                 # intermediate files and logs, gitignored
LIBRARY2_INPUT = WORK / "library2_input"
STRUCTURES = Path("submission_files/structures.csv")
SOURCES = WORK / "structures_sources.csv"       # which library each structure came from
TARGETS = Path("submission_files/targets.csv")
MANUAL_PICKS = Path("src/biohack/manual_picks.csv")

# Provisional: Milica chooses the real cut-off (briefing, Library 1 step 5).
DEFAULT_THRESHOLD = 0.7
TARGET_IDS = (1, 2, 3, 4, 5)
GUESSES_PER_TARGET = 3
CHUNKS_PER_WORKER = 4           # small chunks keep the Library 2 workers evenly loaded


class StageError(Exception):
    """A stage could not run or did not produce its output."""


# --------------------------------------------------------------------------- shared helpers

def extracted_images() -> list[tuple[str, dict]]:
    """(file name, parsed JSON) for every extracted image, in file-name order."""
    files = sorted(EXTRACTED.glob("*.json"))
    if not files:
        raise StageError(f"no extracted spectra in {EXTRACTED}/ (run without --skip-extract)")
    return [(f.name, json.loads(f.read_text())) for f in files]


def spectrum_ids() -> list[str]:
    """Every panel's spectrum id, in the order the libraries read them."""
    return [panel["spectrum_id"] for _, image in extracted_images() for panel in image["panels"]]


def read_rows(path: Path) -> dict[str, dict]:
    """A stage's CSV as {spectrum_id: row}."""
    if not path.exists():
        raise StageError(f"{path} is missing (run that stage first)")
    with path.open(newline="") as stream:
        return {row["spectrum_id"]: row for row in csv.DictReader(stream)}


def confident(row: dict | None, threshold: float) -> bool:
    """Is a Library 1 row a match we trust?"""
    if not row or not row.get("smiles") or not row.get("score"):
        return False
    return float(row["score"]) >= threshold


def write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    """Write a CSV in one step, so a failed run never leaves half a file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


# --------------------------------------------------------------------------- 1 extract

def stage_extract(workers: int | None) -> None:
    """Read every image (biohack.extract)."""
    status = extract.main([] if workers is None else ["--workers", str(workers)])
    if status != 0:
        raise StageError("extraction failed")


# --------------------------------------------------------------------------- 2 library 1

def stage_library1(fresh: bool) -> None:
    """Search Library 1 for every spectrum (biohack.run_library1).

    Its checkpoint lets an interrupted run resume. After a fresh extraction the
    checkpoint describes old spectra, so it is discarded.
    """
    if fresh:
        for leftover in (run_library1.CHECKPOINT_FILE, run_library1.STATE_FILE):
            leftover.unlink(missing_ok=True)
    started = time.time()
    run_library1.main()
    if not LIBRARY1_CSV.exists() or LIBRARY1_CSV.stat().st_mtime < started:
        raise StageError("Library 1 did not finish; run the same command again to resume")


# --------------------------------------------------------------------------- 3 library 2

def _write_library2_input(skip: set[str], chunks: int) -> list[Path]:
    """Copy the panels Library 2 should see into chunk folders; returns the non-empty ones."""
    shutil.rmtree(LIBRARY2_INPUT, ignore_errors=True)
    selected = []
    for name, image in extracted_images():
        panels = [p for p in image["panels"] if p["spectrum_id"] not in skip]
        if panels:
            selected.append((name, {**image, "panels": panels}))
    folders = []
    size = max(1, -(-len(selected) // max(1, chunks)))    # ceiling division
    for k in range(0, len(selected), size):
        folder = LIBRARY2_INPUT / f"chunk_{len(folders):03d}"
        folder.mkdir(parents=True)
        for name, image in selected[k:k + size]:
            (folder / name).write_text(json.dumps(image))
        folders.append(folder)
    return folders


def _library2_chunk(folder: str) -> tuple[str, int, int]:
    """Run Gerald's matcher on one chunk; its per-spectrum notes go to a log file."""
    folder = Path(folder)
    output = folder.with_suffix(".csv")
    with open(folder.with_suffix(".log"), "w") as log, contextlib.redirect_stderr(log):
        panels, no_calls = library2.run_csv(library2.CANDIDATES_PATH, folder, output)
    return str(output), panels, no_calls


def stage_library2(threshold: float, workers: int) -> None:
    """Run Library 2 on every spectrum without a confident Library 1 match."""
    library1 = read_rows(LIBRARY1_CSV)
    sure = {sid for sid, row in library1.items() if confident(row, threshold)}
    folders = _write_library2_input(sure, workers * CHUNKS_PER_WORKER)
    rows, panels, no_calls = [], 0, 0
    if folders:
        with ProcessPoolExecutor(workers) as pool:
            for output, n, missed in pool.map(_library2_chunk, map(str, folders)):
                rows += list(read_rows(Path(output)).values())
                panels += n
                no_calls += missed
    write_csv(LIBRARY2_CSV, list(library2.CSV_COLUMNS), rows)
    print(f"Library 2: {panels} spectra searched ({len(sure)} skipped as confident Library 1 "
          f"matches), {panels - no_calls} calls, logs in {LIBRARY2_INPUT}/")


# --------------------------------------------------------------------------- 4 merge

def choose_structure(sid: str, library1: dict, library2_rows: dict, threshold: float) -> dict:
    """The merge rule from the team briefing.

    Library 1 if its score passes the threshold, else a Library 2 candidate,
    else Library 1's best guess anyway (a wrong guess costs nothing).
    """
    first, second = library1.get(sid), library2_rows.get(sid)
    if confident(first, threshold):
        source, row = "library1", first
    elif second and second.get("smiles"):
        source, row = "library2", second
    elif first and first.get("smiles"):
        source, row = "library1_guess", first
    else:
        source, row = "none", {}
    return {"spectrum_id": sid, "smiles": row.get("smiles", ""),
            "inchikey14": row.get("inchikey14", ""), "source": source,
            "score": row.get("score", "")}


def stage_merge(threshold: float) -> None:
    """Write structures.csv: one row per spectrum, blank when nothing was found."""
    library1 = read_rows(LIBRARY1_CSV)
    library2_rows = read_rows(LIBRARY2_CSV)
    rows = [choose_structure(sid, library1, library2_rows, threshold) for sid in spectrum_ids()]
    write_csv(STRUCTURES, ["spectrum_id", "smiles", "inchikey14"], rows)
    write_csv(SOURCES, ["spectrum_id", "source", "score"], rows)
    counts = {s: sum(r["source"] == s for r in rows)
              for s in ("library1", "library2", "library1_guess", "none")}
    print(f"structures: {len(rows)} spectra {counts} (threshold {threshold})")


# --------------------------------------------------------------------------- 5 targets

def manual_picks(known: set[str]) -> list[dict] | None:
    """Rows from src/biohack/manual_picks.csv, checked; None if the file does not exist."""
    if not MANUAL_PICKS.exists():
        return None
    with MANUAL_PICKS.open(newline="") as stream:
        rows = [{k: row[k].strip() for k in ("target_id", "spectrum_id", "rank")}
                for row in csv.DictReader(stream)]
    for target in TARGET_IDS:
        mine = [r for r in rows if r["target_id"] == str(target)]
        if len(mine) > GUESSES_PER_TARGET:
            raise StageError(f"{MANUAL_PICKS}: target {target} has more than "
                             f"{GUESSES_PER_TARGET} picks, which would score zero")
    unknown = sorted({r["spectrum_id"] for r in rows} - known)
    if unknown:
        raise StageError(f"{MANUAL_PICKS}: spectra not in {SPECTRA}: {' '.join(unknown)}")
    return rows


def placeholder_picks(known: set[str]) -> list[dict]:
    """Three distinct guesses per target until docking exists.

    Prefers spectra matched to a Library 2 candidate, then any spectrum with a
    structure, then any spectrum; a guess costs nothing when it is wrong.
    """
    sources = read_rows(SOURCES) if SOURCES.exists() else {}
    preference = {"library2": 0, "library1": 1, "library1_guess": 1}
    ranked = sorted(known, key=lambda sid: (preference.get(sources.get(sid, {}).get("source"), 2),
                                            sid))
    need = len(TARGET_IDS) * GUESSES_PER_TARGET
    if len(ranked) < need:
        raise StageError(f"only {len(ranked)} spectra; {need} are needed for the placeholder")
    return [{"target_id": target, "spectrum_id": ranked[k * GUESSES_PER_TARGET + rank - 1],
             "rank": rank}
            for k, target in enumerate(TARGET_IDS) for rank in range(1, GUESSES_PER_TARGET + 1)]


def stage_targets() -> None:
    """Write targets.csv from manual picks, or a placeholder."""
    if not SPECTRA.exists():
        raise StageError(f"{SPECTRA} is missing (run without --skip-extract)")
    known = {s.meta["TITLE"] for s in read_mgf(SPECTRA)}
    rows = manual_picks(known)
    origin = str(MANUAL_PICKS)
    if rows is None:
        rows, origin = placeholder_picks(known), "placeholder"
    write_csv(TARGETS, ["target_id", "spectrum_id", "rank"], rows)
    print(f"targets: {len(rows)} rows from {origin}")


# --------------------------------------------------------------------------- command line

STAGES = ("extract", "library1", "library2", "merge", "targets")


def _parse_args(argv) -> argparse.Namespace:
    ap = argparse.ArgumentParser(prog="python -m biohack", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for stage in STAGES:
        ap.add_argument(f"--skip-{stage}", action="store_true", help=f"skip the {stage} stage")
    ap.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                    help=f"Library 1 score trusted without Library 2 (default {DEFAULT_THRESHOLD})")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2),
                    help="processes for extraction and Library 2")
    return ap.parse_args(argv)


def run(args: argparse.Namespace) -> None:
    """Run every stage that is not skipped, in order."""
    started = time.time()
    steps = {
        "extract": lambda: stage_extract(args.workers),
        "library1": lambda: stage_library1(fresh=not args.skip_extract),
        "library2": lambda: stage_library2(args.threshold, args.workers),
        "merge": lambda: stage_merge(args.threshold),
        "targets": stage_targets,
    }
    for stage in STAGES:
        if getattr(args, f"skip_{stage}"):
            print(f"== {stage}: skipped", flush=True)
            continue
        print(f"== {stage}", flush=True)
        t = time.time()
        steps[stage]()
        print(f"== {stage}: done in {time.time() - t:.0f} s", flush=True)
    print(f"pipeline finished in {time.time() - started:.0f} s")


def main(argv=None) -> int:
    """Run the pipeline; returns the process exit status."""
    try:
        run(_parse_args(argv))
    except StageError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
