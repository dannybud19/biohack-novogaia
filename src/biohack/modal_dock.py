"""Run the Vina screen on Modal: a fast pass, then a careful one.

    modal run src/biohack/modal_dock.py --smoke          # 5 molecules, scratch output
    modal run src/biohack/modal_dock.py                  # the whole shortlist

Every molecule on the shortlist is docked into all five pockets at low
exhaustiveness, then the best few per target are docked again much harder and
their poses are kept.  The heavy work happens in containers; this file's local
half only reads the inputs, decides the shortlist and writes the results.

Receptor PDBQT files are built once per target and parked on a Modal Volume,
so the chunks read them instead of having them resent.  Each one is named
after a hash of the cleaned receptor, so changing the cleaning rules can never
leave a chunk docking into a stale pocket.
"""

from __future__ import annotations

import hashlib
import time
from pathlib import Path

import modal

from biohack import dock

IMAGE = (
    modal.Image.micromamba(python_version="3.11")
    .micromamba_install(
        # meeko imports scipy and gemmi at module load without declaring them.
        "vina=1.2.5", "openbabel", "rdkit", "numpy<2", "pandas", "scipy", "gemmi",
        channels=["conda-forge"],
    )
    .pip_install("meeko==0.8.0")
    .add_local_python_source("biohack")
)

app = modal.App("biohack-docking", image=IMAGE)

RECEPTORS = modal.Volume.from_name("biohack-docking-receptors", create_if_missing=True)
RECEPTOR_DIR = Path("/receptors")

# Results are written on the worker, not here, so a detached run survives the
# laptop going to sleep.  The local half downloads them afterwards if it is
# still connected; otherwise `modal volume get` collects them later.
RESULTS = modal.Volume.from_name("biohack-docking-results", create_if_missing=True)
RESULT_DIR = Path("/results")

DOCK_CPU = 4
PREP_CPU = 2


def _box(spec: dict) -> dock.Box:
    return dock.Box(int(spec["target_id"]), tuple(spec["centre"]), tuple(spec["size"]))


def receptor_name(target_id: int, cleaned_pdb: str) -> str:
    """A filename that changes whenever the cleaned receptor changes."""
    digest = hashlib.sha256(cleaned_pdb.encode("utf-8")).hexdigest()[:12]
    return f"target_{target_id}_{digest}.pdbqt"


@app.function(timeout=1800, cpu=PREP_CPU, memory=8192, volumes={"/receptors": RECEPTORS})
def prepare_receptor(box_spec: dict, cleaned_pdb: str, name: str) -> dict:
    """Protonate and convert one cleaned receptor, then prove Vina accepts it."""
    box = _box(box_spec)
    started = time.monotonic()
    destination = RECEPTOR_DIR / name
    RECEPTORS.reload()
    if destination.exists():
        pdbqt, removed, cached = destination.read_text(encoding="utf-8"), (), True
    else:
        pdbqt = dock.receptor_pdb_to_pdbqt(cleaned_pdb)
        pdbqt, removed = dock.strip_unsupported_receptor_atoms(pdbqt)
        cached = False
    atoms = sum(line.startswith(("ATOM", "HETATM")) for line in pdbqt.splitlines())
    # Building the maps here turns a bad receptor into one clear failure now,
    # rather than the same failure repeated across every docking chunk.
    with dock.VinaSession(pdbqt, box, cpu=PREP_CPU):
        pass
    if not cached:
        destination.write_text(pdbqt, encoding="utf-8")
        RECEPTORS.commit()
    return {
        "target_id": box.target_id,
        "atoms": atoms,
        "removed_types": list(removed),
        "cached": cached,
        "seconds": round(time.monotonic() - started, 1),
    }


@app.function(timeout=14400, cpu=DOCK_CPU, memory=8192, retries=1, volumes={"/receptors": RECEPTORS})
def dock_chunk(
    box_spec: dict,
    name: str,
    ligands: list[dict],
    exhaustiveness: int,
    keep_poses: bool,
) -> list[dict]:
    """Dock a handful of ligands into one pocket, reusing one set of maps."""
    box = _box(box_spec)
    RECEPTORS.reload()
    pdbqt = (RECEPTOR_DIR / name).read_text(encoding="utf-8")
    results: list[dict] = []
    with dock.VinaSession(pdbqt, box, cpu=DOCK_CPU) as session:
        for ligand in ligands:
            row = {
                "ligand_id": ligand["ligand_id"],
                "target_id": box.target_id,
                "score": None,
                "error": None,
                "pose_sdf": None,
                "exhaustiveness": exhaustiveness,
            }
            try:
                ligand_text = dock.ligand_pdbqt(ligand["smiles"])
            except Exception:  # noqa: BLE001 - record and carry on
                import traceback

                row["error"] = "ligand prep: " + traceback.format_exc(limit=6).strip()
                results.append(row)
                continue
            outcome = session.dock(
                ligand["ligand_id"], ligand_text,
                exhaustiveness=exhaustiveness, keep_pose=keep_poses,
            )
            row["score"] = outcome.score
            row["error"] = outcome.error
            if keep_poses and outcome.pose_pdbqt and outcome.score is not None:
                try:
                    mol = dock.pose_to_mol(outcome.pose_pdbqt, ligand["smiles"])
                    row["pose_sdf"] = dock.mol_to_sdf_block(mol, {
                        "spectrum_id": ligand["spectrum_id"],
                        "ligand_id": ligand["ligand_id"],
                        "target_id": box.target_id,
                        "vina_score_kcal_per_mol": f"{outcome.score:.2f}",
                        "exhaustiveness": exhaustiveness,
                        "smiles": ligand["smiles"],
                    })
                except Exception as error:  # noqa: BLE001 - a score without a pose still counts
                    row["error"] = f"pose: {type(error).__name__}: {error}"[:300]
            results.append(row)
    return results


def _chunks(items: list, size: int) -> list[list]:
    return [items[start:start + size] for start in range(0, len(items), size)]


def _report_failures(rows: dict, label: str, *, fatal: bool) -> None:
    """Print why dockings failed, grouped, so a silent zero can never pass."""
    failures = [row for row in rows.values() if row["score"] is None]
    scored = len(rows) - len(failures)
    print(f"{label}: {scored} scored, {len(failures)} failed", flush=True)
    if not failures:
        return
    grouped: dict[str, int] = {}
    for row in failures:
        reason = (row["error"] or "unknown").strip().splitlines()[-1]
        grouped[reason] = grouped.get(reason, 0) + 1
    for reason, count in sorted(grouped.items(), key=lambda item: -item[1])[:10]:
        print(f"  {count:5d}  {reason}", flush=True)
    print("  first full traceback:", flush=True)
    for line in (failures[0]["error"] or "").splitlines():
        print(f"    {line}", flush=True)
    if fatal and scored == 0:
        raise SystemExit(f"{label}: every docking failed; see the traceback above")


def _ligand_payload(candidate: dock.Candidate) -> dict:
    return {
        "ligand_id": candidate.ligand_id,
        "smiles": candidate.smiles,
        "spectrum_id": candidate.spectrum_id,
    }




@app.function(timeout=86400, memory=8192, volumes={"/receptors": RECEPTORS, "/results": RESULTS})
def run_screen(job: dict) -> dict:
    """Prepare the receptors, run both passes, write the results to the volume.

    The whole screen runs here rather than on the laptop, so a detached run
    finishes even if the machine that started it goes to sleep.
    """
    started = time.monotonic()
    box_specs = {int(key): value for key, value in job["box_specs"].items()}
    boxes = {target_id: _box(spec) for target_id, spec in box_specs.items()}
    names = {int(key): value for key, value in job["names"].items()}
    candidates = [
        dock.Candidate(
            entry["ligand_id"], entry["smiles"],
            tuple(entry["spectrum_ids"]), entry["molecular_weight"],
        )
        for entry in job["candidates"]
    ]
    by_id = {candidate.ligand_id: candidate for candidate in candidates}
    fast_exhaustiveness = job["fast_exhaustiveness"]
    refine_exhaustiveness = job["refine_exhaustiveness"]

    print("preparing receptors ...", flush=True)
    prep_args = [
        (box_specs[target_id], job["receptor_pdb"][str(target_id)], names[target_id])
        for target_id in sorted(boxes)
    ]
    for report in prepare_receptor.starmap(prep_args):
        note = f", dropped types {report['removed_types']}" if report["removed_types"] else ""
        cached = " (cached)" if report["cached"] else ""
        print(f"  target {report['target_id']}: {report['atoms']} atoms "
              f"in {report['seconds']}s{cached}{note}", flush=True)

    payload = [_ligand_payload(candidate) for candidate in candidates]
    fast_jobs = [
        (box_specs[target_id], names[target_id], chunk, fast_exhaustiveness, False)
        for target_id in sorted(boxes)
        for chunk in _chunks(payload, job["chunk_size"])
    ]
    print(f"fast pass: {len(candidates)} x {len(boxes)} dockings at exhaustiveness "
          f"{fast_exhaustiveness}, in {len(fast_jobs)} chunks", flush=True)
    fast: dict[tuple[str, int], dict] = {}
    done = 0
    for results in dock_chunk.starmap(fast_jobs, order_outputs=False):
        for row in results:
            fast[(row["ligand_id"], row["target_id"])] = row
        done += 1
        if done % 25 == 0 or done == len(fast_jobs):
            scored = sum(row["score"] is not None for row in fast.values())
            print(f"  {done}/{len(fast_jobs)} chunks, {scored} scores, "
                  f"{(time.monotonic() - started) / 60:.1f} min", flush=True)
    _report_failures(fast, "fast pass", fatal=True)

    refine_jobs = []
    for target_id in sorted(boxes):
        ranked = sorted(
            (row for (_, tid), row in fast.items() if tid == target_id and row["score"] is not None),
            key=lambda row: row["score"],
        )[: job["refine_top"]]
        chosen = [_ligand_payload(by_id[row["ligand_id"]]) for row in ranked]
        refine_jobs += [
            (box_specs[target_id], names[target_id], chunk, refine_exhaustiveness, True)
            for chunk in _chunks(chosen, job["refine_chunk_size"])
        ]
    print(f"refining top {job['refine_top']} per target at exhaustiveness "
          f"{refine_exhaustiveness}, in {len(refine_jobs)} chunks", flush=True)
    refined: dict[tuple[str, int], dict] = {}
    done = 0
    for results in dock_chunk.starmap(refine_jobs, order_outputs=False):
        for row in results:
            refined[(row["ligand_id"], row["target_id"])] = row
        done += 1
        if done % 10 == 0 or done == len(refine_jobs):
            print(f"  {done}/{len(refine_jobs)} chunks, "
                  f"{(time.monotonic() - started) / 60:.1f} min", flush=True)
    if refined:
        _report_failures(refined, "refinement", fatal=False)

    out_dir = RESULT_DIR / job["label"]
    summary = _write_results(
        candidates=candidates, boxes=boxes, fast=fast, refined=refined, out_dir=out_dir,
        fast_exhaustiveness=fast_exhaustiveness, refine_exhaustiveness=refine_exhaustiveness,
    )
    summary["minutes"] = round((time.monotonic() - started) / 60, 1)
    summary["label"] = job["label"]
    RESULTS.commit()
    print(f"done in {summary['minutes']} min; results on volume at {out_dir}", flush=True)
    return summary


def _write_results(
    *, candidates, boxes, fast, refined, out_dir, fast_exhaustiveness, refine_exhaustiveness,
) -> dict:
    """Rank each target, then write docking.csv, targets.csv and the poses."""
    out_dir = Path(out_dir)
    rows: list[dict] = []
    picks: dict[int, list[str]] = {}
    per_target: dict[str, dict] = {}
    failures = 0

    for target_id in sorted(boxes):
        scored = []
        for candidate in candidates:
            key = (candidate.ligand_id, target_id)
            fast_row = fast.get(key)
            refined_row = refined.get(key)
            best = refined_row if refined_row and refined_row["score"] is not None else fast_row
            if best is None:
                continue
            if best["score"] is None:
                failures += 1
            scored.append((candidate, fast_row, refined_row, best))

        scored.sort(key=lambda item: (item[3]["score"] is None, item[3]["score"] or 0.0))
        top = [item for item in scored if item[3]["score"] is not None][: dock.MAX_PICKS_PER_TARGET]
        picks[target_id] = [candidate.spectrum_id for candidate, _, _, _ in top]

        blocks = []
        for position, (candidate, _, refined_row, _) in enumerate(top, start=1):
            if refined_row and refined_row.get("pose_sdf"):
                blocks.append(refined_row["pose_sdf"])
            else:
                print(f"  warning: target {target_id} rank {position} "
                      f"({candidate.spectrum_id}) has no pose", flush=True)
        written = dock.write_poses_sdf(out_dir / "poses" / f"target_{target_id}.sdf", blocks)

        rank_of = {candidate.ligand_id: index for index, (candidate, _, _, _) in enumerate(top, start=1)}
        for candidate, fast_row, refined_row, best in scored:
            rank = rank_of.get(candidate.ligand_id)
            rows.append({
                "spectrum_id": candidate.spectrum_id,
                "target_id": target_id,
                "score": "" if best["score"] is None else f"{best['score']:.2f}",
                "pose_file": f"poses/target_{target_id}.sdf" if rank else "",
                "ligand_id": candidate.ligand_id,
                "smiles": candidate.smiles,
                "molecular_weight": f"{candidate.molecular_weight:.1f}",
                "rank_in_target": rank or "",
                "fast_score": "" if not fast_row or fast_row["score"] is None else f"{fast_row['score']:.2f}",
                "refined_score": "" if not refined_row or refined_row["score"] is None else f"{refined_row['score']:.2f}",
                "exhaustiveness": refine_exhaustiveness if refined_row else fast_exhaustiveness,
                "all_spectrum_ids": ";".join(candidate.spectrum_ids),
                "error": best["error"] or "",
            })
        best_score = top[0][3]["score"] if top else None
        per_target[str(target_id)] = {
            "scored": len(scored),
            "poses": written,
            "best_score": best_score,
            "picks": picks[target_id],
            "top": [
                {"spectrum_id": candidate.spectrum_id, "score": item["score"], "smiles": candidate.smiles}
                for candidate, _, _, item in top
            ],
        }
        print(f"target {target_id}: {len(scored)} scored, {written} poses, "
              f"best {best_score if best_score is None else f'{best_score:.2f}'} kcal/mol, "
              f"picks {picks[target_id]}", flush=True)

    dock.write_docking_csv(out_dir / "docking.csv", rows)
    dock.write_targets_csv(out_dir / "targets.csv", picks)
    print(f"wrote {len(rows)} rows of docking.csv, targets.csv and poses to {out_dir}", flush=True)
    if failures:
        print(f"{failures} molecule-target pairs failed to score", flush=True)
    return {
        "rows": len(rows),
        "failures": failures,
        "molecules": len(candidates),
        "per_target": per_target,
    }


def _download(remote_rel: str, local_path: Path) -> bool:
    """Copy one result file off the volume, if it is there."""
    try:
        local_path.parent.mkdir(parents=True, exist_ok=True)
        with local_path.open("wb") as stream:
            for chunk in RESULTS.read_file(remote_rel):
                stream.write(chunk)
        return True
    except Exception as error:  # noqa: BLE001 - the volume copy stays authoritative
        print(f"  could not fetch {remote_rel}: {type(error).__name__}: {error}")
        return False


@app.local_entrypoint()
def main(
    structures: str = "submission_files/structures.csv",
    proteins: str = "data/proteins",
    docking_csv: str = "outputs/docking.csv",
    targets_csv: str = "submission_files/targets.csv",
    poses_dir: str = "submission_files/poses",
    limit: int = 0,
    chunk_size: int = 32,
    refine_chunk_size: int = 8,
    fast_exhaustiveness: int = 4,
    refine_exhaustiveness: int = 16,
    refine_top: int = 30,
    smoke: bool = False,
) -> None:
    """Shortlist here, dock and rank on Modal, then fetch the results."""
    label = "full"
    if smoke:
        limit = limit or 5
        refine_top = min(refine_top, 3)
        label = "smoke"
        docking_csv, targets_csv = "outputs/docking_smoke.csv", "outputs/targets_smoke.csv"
        poses_dir = "outputs/poses_smoke"
        print(f"SMOKE TEST: {limit} molecules, writing to outputs/ only")

    proteins_path = Path(proteins)
    boxes = dock.load_pockets(proteins_path / "pockets.csv")
    shortlist = dock.build_shortlist(dock.load_structures(structures))
    candidates = list(shortlist.kept)
    print(f"shortlist: {len(candidates)} molecules to dock, {len(shortlist.dropped)} set aside")
    for reason, count in shortlist.reason_counts().items():
        print(f"  {count:5d}  {reason}")
    if limit:
        candidates = candidates[:limit]
        print(f"limited to {len(candidates)} molecules")
    if not candidates:
        raise SystemExit("nothing to dock")

    receptor_pdb: dict[str, str] = {}
    names: dict[str, str] = {}
    for target_id, box in sorted(boxes.items()):
        text = (proteins_path / f"target_{target_id}.pdb").read_text(encoding="utf-8")
        prep = dock.clean_receptor_pdb(text, box)
        receptor_pdb[str(target_id)] = prep.pdb
        names[str(target_id)] = receptor_name(target_id, prep.pdb)
        kept = ", ".join(prep.kept_hetero) or "nothing"
        print(f"target {target_id}: {prep.dropped_waters} waters out, kept {kept}")

    job = {
        "label": label,
        "candidates": [
            {
                "ligand_id": candidate.ligand_id,
                "smiles": candidate.smiles,
                "spectrum_ids": list(candidate.spectrum_ids),
                "molecular_weight": candidate.molecular_weight,
            }
            for candidate in candidates
        ],
        "box_specs": {
            str(target_id): {"target_id": target_id, "centre": list(box.centre), "size": list(box.size)}
            for target_id, box in boxes.items()
        },
        "names": names,
        "receptor_pdb": receptor_pdb,
        "chunk_size": chunk_size,
        "refine_chunk_size": refine_chunk_size,
        "fast_exhaustiveness": fast_exhaustiveness,
        "refine_exhaustiveness": refine_exhaustiveness,
        "refine_top": refine_top,
    }

    summary = run_screen.remote(job)

    print("\nfetching results from the volume ...")
    _download(f"{label}/docking.csv", Path(docking_csv))
    _download(f"{label}/targets.csv", Path(targets_csv))
    for target_id in sorted(boxes):
        _download(f"{label}/poses/target_{target_id}.sdf", Path(poses_dir) / f"target_{target_id}.sdf")
    print(f"wrote {docking_csv}, {targets_csv} and {poses_dir}/")
    print(f"{summary['rows']} rows, {summary['molecules']} molecules, "
          f"{summary['failures']} failed pairs, {summary['minutes']} min")
