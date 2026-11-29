"""The whole pipeline: spectrum images in, every submission file out.

    uv run python -m biohack                          every stage; docking is skipped
    uv run python -m biohack --skip-extract --skip-library1 --collect
                                                      fetch docking results, then targets and check
    uv run python -m biohack --help                   every flag

Stages, each reading the previous stage's files:

    1 extract    images -> outputs/extracted/*.json, submission_files/spectra.mgf  (biohack.extract)
    2 library1   every spectrum -> outputs/ids_library1.csv                   (biohack.run_library1)
    3 library2   spectra Library 1 is unsure of -> outputs/ids_library2.csv   (biohack.library2)
    4 merge      -> submission_files/structures.csv
    5 ligands    -> outputs/docking_handoff/ligands.csv, ligand_map.csv     (biohack.ligand_mapping)
    6 dock       skipped by default; --modal runs it on Modal, --collect fetches a finished run
                 -> outputs/docking.csv, outputs/docking_results/          (biohack.modal_dock)
    7 targets    src/biohack/manual_picks.csv if present (every run), this run's docking
                 picks filling any open ranks; poses from assets/consensus_poses/ if they
                 match the manual picks, else from this run's docking
                 -> submission_files/targets.csv, poses/
    8 evaluate   check the submission files                       (biohack.evaluate_submission)

The stage modules belong to their owners; this file only calls them. Only --modal
and --collect use the network (Modal); every other stage runs offline.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path

from biohack import dock, extract, library2, run_library1
from biohack.build_ligand_map import LIGAND_COLUMNS, MAP_COLUMNS
from biohack.evaluate_submission import read_binder_predictions
from biohack.library import read_mgf
from biohack.ligand_mapping import build_ligand_mapping
from biohack.load_identifications import Identification
from biohack.pipeline_workers import run_library2_chunk

EXTRACTED = extract.OUT
SPECTRA = extract.MGF
LIBRARY1_CSV = run_library1.OUTPUT_FILE
LIBRARY2_CSV = library2.OUTPUT_PATH
WORK = Path("outputs/pipeline")                 # intermediate files and logs, gitignored
LIBRARY2_INPUT = WORK / "library2_input"
STRUCTURES = Path("submission_files/structures.csv")
SOURCES = WORK / "structures_sources.csv"       # which library each structure came from
TARGETS = Path("submission_files/targets.csv")
POSES = Path("submission_files/poses")
LIGANDS = Path("outputs/docking_handoff/ligands.csv")         # Gerald's docking manifest
LIGAND_MAP = Path("outputs/docking_handoff/ligand_map.csv")   # spectrum -> ligand provenance
DOCKING_CSV = Path("outputs/docking.csv")                     # every scored molecule-target pair
STAGED = Path("outputs/docking_results")                      # targets.csv and poses from docking
HANDOFF_AUDIT = Path("outputs/evaluation/binder_handoff_audit.csv")
MANUAL_PICKS = Path("src/biohack/manual_picks.csv")           # optional human override
# Poses of the manual picks: the tracked copy first, the old gitignored location as a fallback.
CONSENSUS_POSES = (Path("assets/consensus_poses"), Path("outputs/consensus_poses"))
MODAL_APP = Path(__file__).with_name("modal_dock.py")
RESULTS_VOLUME = "biohack-docking-results"                    # modal_dock.RESULTS

# Provisional: Milica chooses the real cut-off (briefing, Library 1 step 5).
DEFAULT_THRESHOLD = 0.7
TARGET_IDS = (1, 2, 3, 4, 5)
DOCKING_FILES = ("docking.csv", "targets.csv",
                 *(f"poses/target_{target}.sdf" for target in TARGET_IDS))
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


def stage_library2(threshold: float, workers: int) -> None:
    """Run Library 2 on every spectrum without a confident Library 1 match."""
    library1 = read_rows(LIBRARY1_CSV)
    sure = {sid for sid, row in library1.items() if confident(row, threshold)}
    folders = _write_library2_input(sure, workers * CHUNKS_PER_WORKER)
    rows, panels, no_calls = [], 0, 0
    if folders:
        with ProcessPoolExecutor(workers) as pool:
            for output, n, missed in pool.map(run_library2_chunk, map(str, folders)):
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


# --------------------------------------------------------------------------- 5 ligands

def stage_ligands() -> None:
    """Gerald's ligand mapping for every proposed structure (biohack.ligand_mapping).

    Ids are a hash of the exact SMILES, the same ones docking assigns, so the
    map and manifest written here join with outputs/docking.csv.
    """
    sources = read_rows(SOURCES) if SOURCES.exists() else {}
    candidates = read_rows(LIBRARY2_CSV) if LIBRARY2_CSV.exists() else {}
    identifications = []
    for row in dock.load_structures(STRUCTURES):
        from_library2 = sources.get(row.spectrum_id, {}).get("source") == "library2"
        identifications.append(Identification(
            spectrum_id=row.spectrum_id,
            smiles=row.smiles,
            source_library="library2" if from_library2 else "library1",
            candidate_id=(candidates.get(row.spectrum_id, {}).get("candidate_id") or None
                          if from_library2 else None),
            evidence_status="unscored" if row.smiles else "no_call",
            inchikey14=row.inchikey14 or None,
        ))
    mapping = build_ligand_mapping(identifications)
    write_csv(LIGANDS, list(LIGAND_COLUMNS),
              [{"ligand_id": lid, "smiles": smiles} for lid, smiles in sorted(mapping.ligands.items())])
    write_csv(LIGAND_MAP, list(MAP_COLUMNS),
              [{**asdict(link.identification), "ligand_id": link.ligand_id,
                "evidence_status": link.evidence_status} for link in mapping.links])
    no_calls = sum(not row.smiles for row in identifications)
    print(f"ligands: {len(mapping.ligands)} distinct structures from {len(identifications)} "
          f"spectra ({no_calls} without one) -> {LIGANDS}, {LIGAND_MAP}")


# --------------------------------------------------------------------------- 6 dock

def _modal(*arguments: str) -> subprocess.CompletedProcess:
    """Run the Modal command line from this environment."""
    return subprocess.run([sys.executable, "-m", "modal", *arguments], text=True)


def run_modal_screen(staging: Path) -> None:
    """Dock the shortlist on Modal (biohack.modal_dock), writing its results into staging."""
    result = _modal("run", str(MODAL_APP), "--structures", str(STRUCTURES),
                    "--docking-csv", str(staging / "docking.csv"),
                    "--targets-csv", str(staging / "targets.csv"),
                    "--poses-dir", str(staging / "poses"))
    if result.returncode != 0:
        raise StageError("the Modal docking run failed (see its output above)")


def collect_results(label: str, staging: Path) -> None:
    """Download a finished screen's files from the Modal results volume."""
    for relative in DOCKING_FILES:
        destination = staging / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        if _modal("volume", "get", RESULTS_VOLUME, f"{label}/{relative}",
                  str(destination)).returncode != 0:
            raise StageError(f"{RESULTS_VOLUME}:{label}/{relative} could not be fetched; "
                             "has that docking run finished?")


def check_docking_results(staging: Path) -> None:
    """Refuse results that are incomplete or would make an invalid targets.csv."""
    missing = [rel for rel in DOCKING_FILES if not (staging / rel).is_file()]
    if missing:
        raise StageError(f"docking results incomplete, missing: {' '.join(missing)}")
    known = {s.meta["TITLE"] for s in read_mgf(SPECTRA)}
    try:
        read_binder_predictions(staging / "targets.csv", known)
    except ValueError as error:
        raise StageError(f"docking produced an invalid targets.csv: {error}") from error
    for target in TARGET_IDS:
        if not (staging / "poses" / f"target_{target}.sdf").stat().st_size:
            print(f"warning: no poses for target {target}", flush=True)


def stage_dock(mode: str, label: str) -> bool:
    """Run or fetch docking; returns True when new results were published.

    Results land in a fresh folder and replace outputs/docking.csv and
    outputs/docking_results/ only once complete, so a failed run changes nothing.
    """
    if mode == "skip":
        print("docking skipped: pass --modal to run it on Modal, or --collect to fetch "
              "the results of a finished run", flush=True)
        return False
    if not STRUCTURES.exists() or not SPECTRA.exists():
        raise StageError(f"docking needs {STRUCTURES} and {SPECTRA}")
    STAGED.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix="docking_incoming_", dir=STAGED.parent))
    try:
        if mode == "modal":
            run_modal_screen(staging)
        else:
            collect_results(label, staging)
        check_docking_results(staging)
        (staging / "docking.csv").replace(DOCKING_CSV)
        shutil.rmtree(STAGED, ignore_errors=True)
        staging.rename(STAGED)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    print(f"docking results: {DOCKING_CSV}, {STAGED}/", flush=True)
    return True


# --------------------------------------------------------------------------- 7 targets

def _replace_file(source: Path, destination: Path) -> None:
    """Copy a file into place in one step."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    shutil.copyfile(source, temporary)
    temporary.replace(destination)


def read_docking_picks(path: Path) -> dict[int, list[str]]:
    """Docking's targets.csv as {target: spectrum ids in rank order}."""
    with path.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["spectrum_id"]]
    rows.sort(key=lambda row: (int(row["target_id"]), int(row["rank"])))
    picks: dict[int, list[str]] = {target: [] for target in TARGET_IDS}
    for row in rows:
        picks.setdefault(int(row["target_id"]), []).append(row["spectrum_id"])
    return picks


def read_manual_picks(known: set[str]) -> dict[int, dict[int, str]] | None:
    """src/biohack/manual_picks.csv as {target: {rank: spectrum id}}; None if absent.

    Checked before anything is written: at most three picks per target (more
    would score zero), ranks 1 to 3 used once each, and only spectrum ids that
    are in the submitted spectra.mgf. Extra columns, such as a reason, are fine.
    """
    if not MANUAL_PICKS.exists():
        return None
    picks: dict[int, dict[int, str]] = {}
    with MANUAL_PICKS.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        missing = {"target_id", "spectrum_id", "rank"} - set(reader.fieldnames or [])
        if missing:
            raise StageError(f"{MANUAL_PICKS}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            where = f"{MANUAL_PICKS}:{reader.line_num}"
            try:
                target, rank = int(row["target_id"]), int(row["rank"])
            except ValueError as error:
                raise StageError(f"{where}: target_id and rank must be whole numbers") from error
            sid = row["spectrum_id"].strip()
            if target not in TARGET_IDS:
                raise StageError(f"{where}: unknown target_id {target}")
            if not 1 <= rank <= dock.MAX_PICKS_PER_TARGET:
                raise StageError(f"{where}: rank must be 1 to {dock.MAX_PICKS_PER_TARGET}")
            mine = picks.setdefault(target, {})
            if len(mine) >= dock.MAX_PICKS_PER_TARGET:
                raise StageError(f"{where}: target {target} has more than "
                                 f"{dock.MAX_PICKS_PER_TARGET} picks, which would score zero")
            if rank in mine or sid in mine.values():
                raise StageError(f"{where}: target {target} repeats a rank or a spectrum")
            if sid not in known:
                raise StageError(f"{where}: spectrum {sid!r} is not in {SPECTRA}")
            mine[rank] = sid
    return picks


def layer_picks(docking: dict[int, list[str]],
                manual: dict[int, dict[int, str]] | None) -> dict[int, list[str]]:
    """Manual picks take the ranks they name; docking fills the ranks left open.

    Ranks are renumbered from 1 so they stay consecutive even if docking
    cannot fill a gap.
    """
    layered = {}
    for target in sorted(set(docking) | set(manual or {})):
        fixed = (manual or {}).get(target, {})
        spare = iter(sid for sid in docking.get(target, []) if sid not in fixed.values())
        slots = [fixed.get(rank) or next(spare, None)
                 for rank in range(1, dock.MAX_PICKS_PER_TARGET + 1)]
        layered[target] = [sid for sid in slots if sid]
    return layered


def pose_titles(path: Path) -> list[str]:
    """The title line (spectrum id) of every record in an SDF file, in file order."""
    records = path.read_text().split("$$$$")
    return [record.lstrip("\r\n").splitlines()[0].strip()
            for record in records if record.strip()]


def matching_consensus_poses(picks: dict[int, list[str]]) -> Path | None:
    """The first CONSENSUS_POSES folder holding, for every target, a pose of exactly its picks.

    assets/consensus_poses/ is tracked, so a fresh checkout has it;
    outputs/consensus_poses/ is read only if the tracked copy is absent or does not match.
    """
    for folder in CONSENSUS_POSES:
        if not folder.is_dir():
            continue
        problem = None
        for target in TARGET_IDS:
            path = folder / f"target_{target}.sdf"
            if not path.is_file():
                problem = f"{path} is missing"
            elif sorted(pose_titles(path)) != sorted(picks.get(target, [])):
                problem = f"{path} does not hold exactly the picks for target {target}"
            if problem:
                break
        if problem is None:
            return folder
        print(f"warning: {problem}; poses in {folder}/ not installed", flush=True)
    return None


def stage_targets(docked: bool) -> None:
    """Install the binder picks and their poses.

    src/biohack/manual_picks.csv, if present, is applied on every run: its
    picks take the ranks they name and this run's docking, if any, fills the
    rest. Poses come from assets/consensus_poses/ (else outputs/) when manual picks are
    applied and that folder holds a pose of exactly the picks for every
    target; otherwise from this run's docking. With neither manual picks nor
    new docking results, targets.csv and the poses are left exactly as they are.
    """
    if not docked and not MANUAL_PICKS.exists():
        print(f"no new docking results and no {MANUAL_PICKS}: "
              f"{TARGETS} and {POSES}/ left as they are", flush=True)
        return
    known = {s.meta["TITLE"] for s in read_mgf(SPECTRA)}
    manual = read_manual_picks(known)
    docking = read_docking_picks(STAGED / "targets.csv") if docked else {}
    picks = layer_picks(docking, manual)
    pose_dir = matching_consensus_poses(picks) if manual is not None else None
    if pose_dir is None and docked:
        pose_dir = STAGED / "poses"
    temporary = TARGETS.with_name(TARGETS.name + ".tmp")
    dock.write_targets_csv(temporary, picks)
    try:
        read_binder_predictions(temporary, known)
    except ValueError as error:
        temporary.unlink(missing_ok=True)
        raise StageError(f"the combined picks make an invalid targets.csv: {error}") from error
    temporary.replace(TARGETS)
    chosen = sum(len(sids) for sids in picks.values())
    by_hand = sum(len(ranks) for ranks in (manual or {}).values())
    origin = f", {by_hand} from {MANUAL_PICKS}" if manual is not None else ""
    if pose_dir is None:
        print(f"targets: {chosen} picks in {TARGETS}{origin}; no matching poses to install, "
              f"{POSES}/ left as it is", flush=True)
        return
    poses = 0
    for target in TARGET_IDS:
        source = pose_dir / f"target_{target}.sdf"
        _replace_file(source, POSES / source.name)
        poses += source.read_text().count("$$$$")
    print(f"targets: {chosen} picks in {TARGETS}{origin}; {poses} poses from {pose_dir}/ "
          f"in {POSES}/", flush=True)


# --------------------------------------------------------------------------- 8 evaluate

def stage_evaluate() -> None:
    """Gerald's submission check (biohack.evaluate_submission); its report prints as it runs."""
    command = [sys.executable, "-m", "biohack.evaluate_submission", "--extracted", str(EXTRACTED),
               "--structures", str(STRUCTURES), "--targets", str(TARGETS)]
    if all(path.exists() for path in (LIGAND_MAP, LIGANDS, DOCKING_CSV)):
        command += ["--ligand-map", str(LIGAND_MAP), "--docking-manifest", str(LIGANDS),
                    "--docking-results", str(DOCKING_CSV), "--handoff-audit", str(HANDOFF_AUDIT)]
    sys.stdout.flush()
    if subprocess.run(command).returncode != 0:
        raise StageError("evaluate_submission rejected the submission files (see above)")


# --------------------------------------------------------------------------- command line

STAGES = ("extract", "library1", "library2", "merge", "ligands", "dock", "targets", "evaluate")


def _parse_args(argv) -> argparse.Namespace:
    ap = argparse.ArgumentParser(prog="python -m biohack", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for stage in STAGES:
        ap.add_argument(f"--skip-{stage}", action="store_true", help=f"skip the {stage} stage")
    docking = ap.add_mutually_exclusive_group()
    docking.add_argument("--modal", action="store_true",
                         help="run the docking screen on Modal (hours; needs a Modal account)")
    docking.add_argument("--collect", action="store_true",
                         help="fetch a finished screen's results from the Modal volume")
    ap.add_argument("--docking-label", default="full",
                    help="run to fetch with --collect: full (default) or smoke")
    ap.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                    help=f"Library 1 score trusted without Library 2 (default {DEFAULT_THRESHOLD})")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2),
                    help="processes for extraction and Library 2")
    return ap.parse_args(argv)


def docking_mode(args: argparse.Namespace) -> str:
    """skip (the default), modal or collect."""
    if args.modal:
        return "modal"
    return "collect" if args.collect else "skip"


def run(args: argparse.Namespace) -> None:
    """Run every stage that is not skipped, in order."""
    started = time.time()
    state = {"docked": False}

    def dock_step() -> None:
        state["docked"] = stage_dock(docking_mode(args), args.docking_label)

    steps = {
        "extract": lambda: stage_extract(args.workers),
        "library1": lambda: stage_library1(fresh=not args.skip_extract),
        "library2": lambda: stage_library2(args.threshold, args.workers),
        "merge": lambda: stage_merge(args.threshold),
        "ligands": stage_ligands,
        "dock": dock_step,
        "targets": lambda: stage_targets(state["docked"]),
        "evaluate": stage_evaluate,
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
