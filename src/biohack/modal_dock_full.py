"""Dock every shortlisted molecule at exhaustiveness 16, with no fast prefilter.

    modal run src/biohack/modal_dock_full.py --calibrate
    modal run src/biohack/modal_dock_full.py --mode shortlist --spawn --budget-usd 34
    modal run src/biohack/modal_dock_full.py --mode excluded  --spawn --budget-usd 10
    modal run src/biohack/modal_dock_full.py --mode pairs --pairs-json ... --seeds 7,2026
    modal run src/biohack/modal_dock_full.py --mode rescore --from-label full16

The two-stage screen in :mod:`biohack.modal_dock` ranks on an exhaustiveness-4
fast pass and only re-docks the top 30 per target.  That prefilter is noisy, so
a molecule the fast pass mis-scores never gets a careful look and can never be
picked.  This docks every molecule into every pocket at exhaustiveness 16 and
ranks on that alone, reusing exhaustiveness-16 scores that already exist so no
docking is paid for twice.

Four passes share one budget and one deadline:

``shortlist``  every shortlisted molecule into all five pockets.
``excluded``   the molecules the shortlist's size and lipid heuristics dropped.
``pairs``      named molecule-target pairs, optionally at extra Vina seeds, for
               measuring how much of a score is search noise.
``rescore``    every stored pose scored again with Vinardo, for consensus.

Two things make it safe to leave running unattended:

* **It stops itself.**  Chunks go out in waves.  Before each wave the run
  checks the clock and prices the wave from the per-docking time it has
  actually measured, then stops launching rather than overrun either limit.
  Work already in flight finishes.
* **It checkpoints.**  Each wave's rows are appended to the results volume and
  committed as the wave lands, so a run cut short still leaves every score it
  paid for.

Rates and the overhead factor match :mod:`biohack.nightly_testset`, the other
overnight job in this repo.  Final CSVs, SDFs and the report are assembled on
the laptop by :mod:`biohack.assemble_full16`, not here.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import modal

from biohack import dock
from biohack.modal_dock import IMAGE, RECEPTORS, RESULTS, _box, receptor_name

app = modal.App("biohack-docking-full16", image=IMAGE)

RECEPTOR_DIR = Path("/receptors")
RESULT_DIR = Path("/results")

# Modal list prices, USD per second: CPU per physical core, memory per GiB.
# Same constants as biohack.nightly_testset, which is the other overnight job
# costed against a cap in this repo.  (The $0.00000667 memory figure quoted in
# a lot of places is the Sandbox rate and does not apply to Functions.)
CPU_RATE, MEM_RATE = 0.0000131, 0.00000222
OVERHEAD = 1.35           # container start, image pull, map build, idle tails

# The affinity maps for these pockets come to a few MB, and RDKit and meeko
# account for most of the rest, so 4 GiB is already generous -- the calibration
# pass prints peak RSS so that stays a measured claim rather than a hope.
DOCK_CPU = 4
DOCK_MEMORY_MIB = 4096

VINA_SEED = 42            # the seed biohack.dock.VinaSession uses by default


def rate_per_second(cpu: int = DOCK_CPU, memory_mib: int = DOCK_MEMORY_MIB) -> float:
    """Cost of one container-second, overhead included."""
    return (cpu * CPU_RATE + (memory_mib / 1024) * MEM_RATE) * OVERHEAD


def single_model_pdbqt(pose_pdbqt: str) -> str:
    """Return one model's worth of a Vina pose, without the MODEL wrapper.

    ``Vina.poses()`` hands back a multi-model PDBQT, and
    ``set_ligand_from_string`` refuses one: "Unexpected multi-MODEL tag found
    in flex residue or ligand PDBQT file."  Rescoring therefore has to unwrap
    the first model itself.  Text with no MODEL tags is passed through intact.
    """
    lines: list[str] = []
    started = False
    for line in pose_pdbqt.splitlines():
        if line.startswith("MODEL"):
            if started:
                break
            started = True
            continue
        if line.startswith("ENDMDL"):
            break
        lines.append(line)
    return "\n".join(lines) + "\n"


def _chunks(items: list, size: int) -> list[list]:
    return [items[start:start + size] for start in range(0, len(items), size)]


def _balanced_chunks(ligands: list[dict], size: int) -> list[list[dict]]:
    """Split ligands into chunks of similar total predicted docking time.

    Docking time climbs steeply with torsion count, so chunking in list order
    puts all the slow molecules together: one chunk then runs for hours while
    the rest of the wave idles, and the wave is only done when it is.  Longest
    first into the lightest chunk evens the wave out instead.  Falls back to
    plain slicing when no prediction is available.
    """
    if not ligands or "predicted_seconds" not in ligands[0]:
        return _chunks(ligands, size)
    count = max(1, -(-len(ligands) // size))
    bins: list[list[dict]] = [[] for _ in range(count)]
    loads = [0.0] * count
    for ligand in sorted(ligands, key=lambda e: -e.get("predicted_seconds", 0.0)):
        lightest = min(range(count), key=lambda index: (loads[index], len(bins[index])))
        # Still honour the chunk size, so a slow chunk cannot also be a long one.
        if len(bins[lightest]) >= size:
            lightest = min(
                (index for index in range(count) if len(bins[index]) < size),
                key=lambda index: loads[index], default=lightest,
            )
        bins[lightest].append(ligand)
        loads[lightest] += ligand.get("predicted_seconds", 0.0)
    return [chunk for chunk in bins if chunk]


# --------------------------------------------------------------------------
# Workers
# --------------------------------------------------------------------------


@app.function(
    # Docking time climbs steeply with torsion count: the calibration spread
    # was 6s to 182s, and the worst molecules on the shortlist are predicted
    # far above that.  A generous timeout costs nothing (Modal bills time used)
    # and stops one floppy molecule killing a whole chunk.
    timeout=21600, cpu=DOCK_CPU, memory=DOCK_MEMORY_MIB, retries=1,
    volumes={"/receptors": RECEPTORS},
)
def dock_chunk16(
    box_spec: dict, name: str, ligands: list[dict],
    exhaustiveness: int, seed: int = VINA_SEED,
) -> dict:
    """Dock a handful of ligands into one pocket, reusing one set of maps.

    Returns timings as well as rows, so the caller can price the next wave from
    what this one actually cost rather than from a guess.  Both the pose SDF
    and the pose PDBQT are kept: the SDF is what a submission wants, and the
    PDBQT is what a later rescoring pass has to feed back into Vina.
    """
    import resource

    box = _box(box_spec)
    started = time.monotonic()
    RECEPTORS.reload()
    pdbqt = (RECEPTOR_DIR / name).read_text(encoding="utf-8")
    rows: list[dict] = []
    with dock.VinaSession(pdbqt, box, cpu=DOCK_CPU, seed=seed) as session:
        maps_done = time.monotonic()
        for ligand in ligands:
            each = time.monotonic()
            row = {
                "ligand_id": ligand["ligand_id"],
                "spectrum_id": ligand["spectrum_id"],
                "target_id": box.target_id,
                "score": None,
                "error": None,
                "pose_sdf": None,
                "pose_pdbqt": None,
                "exhaustiveness": exhaustiveness,
                "seed": seed,
                "source": "full16",
            }
            try:
                ligand_text = dock.ligand_pdbqt(ligand["smiles"])
            except Exception:  # noqa: BLE001 - record and carry on
                import traceback

                row["error"] = "ligand prep: " + traceback.format_exc(limit=6).strip()
                row["seconds"] = round(time.monotonic() - each, 1)
                rows.append(row)
                continue
            outcome = session.dock(
                ligand["ligand_id"], ligand_text, exhaustiveness=exhaustiveness, keep_pose=True,
            )
            row["score"] = outcome.score
            row["error"] = outcome.error
            if outcome.pose_pdbqt and outcome.score is not None:
                row["pose_pdbqt"] = outcome.pose_pdbqt
                try:
                    mol = dock.pose_to_mol(outcome.pose_pdbqt, ligand["smiles"])
                    row["pose_sdf"] = dock.mol_to_sdf_block(mol, {
                        "spectrum_id": ligand["spectrum_id"],
                        "ligand_id": ligand["ligand_id"],
                        "target_id": box.target_id,
                        "vina_score_kcal_per_mol": f"{outcome.score:.2f}",
                        "exhaustiveness": exhaustiveness,
                        "seed": seed,
                        "smiles": ligand["smiles"],
                    })
                except Exception as error:  # noqa: BLE001 - a score without a pose still counts
                    row["error"] = f"pose: {type(error).__name__}: {error}"[:300]
            row["seconds"] = round(time.monotonic() - each, 1)
            rows.append(row)
    return {
        "rows": rows,
        "chunk_seconds": round(time.monotonic() - started, 1),
        "map_seconds": round(maps_done - started, 1),
        # ru_maxrss is kilobytes on Linux, so this is one divide, not two.
        "peak_rss_mib": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 0),
        "target_id": box.target_id,
    }


@app.function(
    timeout=14400, cpu=DOCK_CPU, memory=DOCK_MEMORY_MIB, retries=1,
    volumes={"/receptors": RECEPTORS},
)
def rescore_chunk(box_spec: dict, name: str, poses: list[dict]) -> dict:
    """Score poses again with Vinardo, without moving them.

    Vinardo is a different scoring function over the same pose, so this is a
    genuine second opinion on ranking rather than a second docking run.  The
    pose is scored exactly as Vina left it: no re-minimisation, so any
    disagreement is the function's, not a different geometry's.

    Vinardo needs its own affinity maps, which is why this does not ride along
    with the docking pass -- building them per chunk there would have cost more
    than the whole rescoring does.
    """
    import numpy as np
    from vina import Vina

    box = _box(box_spec)
    started = time.monotonic()
    RECEPTORS.reload()
    pdbqt = (RECEPTOR_DIR / name).read_text(encoding="utf-8")

    import tempfile

    rows: list[dict] = []
    with tempfile.TemporaryDirectory() as work:
        receptor_path = Path(work) / "receptor.pdbqt"
        receptor_path.write_text(pdbqt, encoding="utf-8")
        vina = Vina(sf_name="vinardo", cpu=DOCK_CPU, seed=VINA_SEED, verbosity=0)
        vina.set_receptor(str(receptor_path))
        vina.compute_vina_maps(center=list(box.centre), box_size=list(box.size))
        maps_done = time.monotonic()
        for pose in poses:
            row = {
                "ligand_id": pose["ligand_id"],
                "spectrum_id": pose["spectrum_id"],
                "target_id": box.target_id,
                "vina_score": pose.get("score"),
                "vinardo_score": None,
                "error": None,
            }
            try:
                vina.set_ligand_from_string(single_model_pdbqt(pose["pose_pdbqt"]))
                row["vinardo_score"] = float(np.ravel(vina.score())[0])
            except Exception as error:  # noqa: BLE001 - one bad pose must not kill the chunk
                row["error"] = f"{type(error).__name__}: {error}"[:300]
            rows.append(row)
    return {
        "rows": rows,
        "chunk_seconds": round(time.monotonic() - started, 1),
        "map_seconds": round(maps_done - started, 1),
        "target_id": box.target_id,
    }


@app.function(timeout=3600, cpu=1, memory=4096, volumes={"/results": RESULTS})
def read_poses(
    label: str, target_id: int, fields: list[str], seed: int = VINA_SEED,
) -> list[dict]:
    """Stream stored poses for one target off the volume.

    Restricted to one seed, because the seed repeats leave several poses per
    molecule and consensus has to judge the pose the ranking actually used.
    Rescoring the best pose across seeds instead would compare a Vinardo score
    on one geometry against a Vina score on another.
    """
    RESULTS.reload()
    poses_dir = RESULT_DIR / label / "poses_raw"
    if not poses_dir.exists():
        return []
    best: dict[str, dict] = {}
    # Group on the target_id inside each row rather than on the file name, so
    # however the passes name their files, every pose for this pocket is seen.
    for path in sorted(poses_dir.glob("*.jsonl")):
        with path.open(encoding="utf-8") as stream:
            for line in stream:
                if not line.strip():
                    continue
                row = json.loads(line)
                if (row.get("score") is None
                        or int(row.get("target_id", -1)) != target_id
                        or int(row.get("seed", VINA_SEED)) != seed):
                    continue
                kept = best.get(row["ligand_id"])
                if kept is None or row["score"] < kept["score"]:
                    best[row["ligand_id"]] = row
    return [{field: row.get(field) for field in fields} for row in best.values()]


# --------------------------------------------------------------------------
# Checkpointing
# --------------------------------------------------------------------------


class Checkpoint:
    """Append-only score and pose store on the results volume."""

    def __init__(self, out_dir: Path) -> None:
        self.out_dir = out_dir
        self.poses_dir = out_dir / "poses_raw"
        out_dir.mkdir(parents=True, exist_ok=True)
        self.poses_dir.mkdir(parents=True, exist_ok=True)

    def add(self, rows: list[dict], stem: str = "rows") -> None:
        """Write scores to one file and poses to a file per target.

        Poses are bulkier than the scores by an order of magnitude and are only
        ever read for a handful of molecules, so they live apart; that keeps the
        score file small enough to pull down and re-read freely.
        """
        heavy = {"pose_sdf", "pose_pdbqt"}
        with (self.out_dir / f"{stem}.jsonl").open("a", encoding="utf-8") as stream:
            for row in rows:
                stream.write(json.dumps(
                    {key: value for key, value in row.items() if key not in heavy}) + "\n")
        by_target: dict[int, list[dict]] = {}
        for row in rows:
            if row.get("pose_sdf") or row.get("pose_pdbqt"):
                by_target.setdefault(row["target_id"], []).append(row)
        for target_id, posed in by_target.items():
            # The file name carries the pass, because two passes can be in
            # flight at once and appending both to one path on the volume
            # would lose whichever commit landed second.  Readers group by the
            # target_id inside each row, so the naming stays free to change.
            name = (f"target_{target_id}.jsonl" if stem == "shortlist"
                    else f"{stem}_target_{target_id}.jsonl")
            with (self.poses_dir / name).open("a", encoding="utf-8") as s:
                for row in posed:
                    s.write(json.dumps({
                        "ligand_id": row["ligand_id"],
                        "spectrum_id": row["spectrum_id"],
                        "target_id": row["target_id"],
                        "score": row["score"],
                        "seed": row.get("seed", VINA_SEED),
                        "pose_sdf": row.get("pose_sdf"),
                        "pose_pdbqt": row.get("pose_pdbqt"),
                    }) + "\n")

    def progress(self, payload: dict, stem: str = "progress") -> None:
        (self.out_dir / f"{stem}.json").write_text(
            json.dumps(payload, indent=2), encoding="utf-8")


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------


@app.function(
    timeout=86400, cpu=1, memory=4096,
    volumes={"/receptors": RECEPTORS, "/results": RESULTS},
)
def run_pass(job: dict) -> dict:
    """Run one pass in waves, stopping on its own deadline or budget.

    Runs on Modal rather than the laptop so a detached launch finishes even if
    the machine that started it sleeps.
    """
    started = time.monotonic()
    label, mode = job["label"], job["mode"]
    deadline, budget = job["deadline_epoch"], job["budget_usd"]
    box_specs = {int(key): value for key, value in job["box_specs"].items()}
    names = {int(key): value for key, value in job["names"].items()}
    rate = rate_per_second()
    checkpoint = Checkpoint(RESULT_DIR / label)
    stem = job["stem"]

    if mode == "rescore":
        jobs, unit = _rescore_jobs(job, box_specs, names), "poses"
        worker, per_unit = rescore_chunk, job["expected_seconds_per_docking"]
    else:
        jobs, unit = _dock_jobs(job, box_specs, names, checkpoint, stem), "dockings"
        worker, per_unit = dock_chunk16, job["expected_seconds_per_docking"]

    total = sum(len(spec[2]) for spec in jobs)
    print(f"{label}/{stem}: {total} {unit} in {len(jobs)} chunks; budget ${budget:.2f}, "
          f"deadline in {(deadline - time.time()) / 60:.0f} min", flush=True)

    spend, done, scored, failed = 0.0, 0, 0, 0
    stopped, wave_size = None, job["wave_chunks"]
    # How far the per-molecule time model is off, measured as the run goes.
    # Pricing a wave from the molecules actually in it matters most for the
    # floppy excluded set, where a single flat average is wrong by orders of
    # magnitude and one wave could pass the cap before the next check.
    factor, predicted_so_far, measured_so_far = 1.0, 0.0, 0.0

    for start in range(0, len(jobs), wave_size):
        wave = jobs[start:start + wave_size]
        wave_units = sum(len(spec[2]) for spec in wave)
        wave_predicted = sum(
            entry.get("predicted_seconds", 0.0)
            for spec in wave for entry in spec[2] if isinstance(entry, dict)
        )
        if wave_predicted > 0:
            projected = wave_predicted * factor * rate
        else:
            projected = wave_units * per_unit * rate
        left = (deadline - time.time()) / 60
        if left <= 0:
            stopped = "deadline reached before launching the next wave"
            break
        if spend + projected > budget:
            stopped = (f"next wave projected at ${projected:.2f} would pass the "
                       f"${budget:.2f} budget (spent ${spend:.2f})")
            break
        print(f"wave {start // wave_size + 1}: {len(wave)} chunks, {wave_units} {unit}, "
              f"projected ${projected:.2f}, spent ${spend:.2f}, {left:.0f} min left", flush=True)

        wave_rows, peak_rss = [], 0.0
        for result in worker.starmap(wave, order_outputs=False):
            wave_rows += result["rows"]
            spend += result["chunk_seconds"] * rate
            peak_rss = max(peak_rss, result.get("peak_rss_mib", 0.0))
            done += len(result["rows"])
            # Re-price from what the fleet is actually doing, so the next
            # go/no-go uses measured cost, not the estimate.  Rescoring is
            # ~1s a pose against ~50s a docking, so an estimate carried over
            # from a docking pass would stop the run before it began.
            if mode == "rescore":
                if result["rows"]:
                    measured = result["chunk_seconds"] / len(result["rows"])
                    per_unit = 0.7 * per_unit + 0.3 * measured
            else:
                timed = [row["seconds"] for row in result["rows"] if row["score"] is not None]
                if timed:
                    per_unit = 0.7 * per_unit + 0.3 * (sum(timed) / len(timed))
        if wave_predicted > 0:
            # Compare what the wave was predicted to cost with what it did,
            # and carry the ratio forward.  Measured beats modelled.
            predicted_so_far += wave_predicted
            measured_so_far += sum(
                row.get("seconds", 0.0) or 0.0 for row in wave_rows
            )
            if predicted_so_far > 0 and measured_so_far > 0:
                factor = measured_so_far / predicted_so_far
            print(f"  time model running {factor:.2f}x predicted", flush=True)
        key = "vinardo_score" if mode == "rescore" else "score"
        scored += sum(1 for row in wave_rows if row.get(key) is not None)
        failed += sum(1 for row in wave_rows if row.get(key) is None)
        checkpoint.add(wave_rows, stem=stem)
        payload = {
            "label": label, "stem": stem, "mode": mode,
            "done": done, "total": total, "scored": scored, "failed": failed,
            "spend_usd": round(spend, 2), "budget_usd": budget,
            "seconds_per_unit": round(per_unit, 1), "peak_rss_mib": peak_rss,
            "minutes": round((time.monotonic() - started) / 60, 1),
            "stopped": stopped, "finished": False,
        }
        checkpoint.progress(payload, stem=f"progress_{stem}")
        RESULTS.commit()
        print(f"  {done}/{total} {unit}, {failed} failed, ${spend:.2f} spent, "
              f"{per_unit:.0f}s each, peak RSS {peak_rss:.0f} MiB, "
              f"{(time.monotonic() - started) / 60:.1f} min", flush=True)

    summary = {
        "label": label, "stem": stem, "mode": mode,
        "done": done, "total": total, "scored": scored, "failed": failed,
        "spend_usd": round(spend, 2), "budget_usd": budget,
        "seconds_per_unit": round(per_unit, 1),
        "minutes": round((time.monotonic() - started) / 60, 1),
        "stopped": stopped, "finished": stopped is None,
    }
    checkpoint.progress(summary, stem=f"progress_{stem}")
    RESULTS.commit()
    print(json.dumps(summary, indent=2), flush=True)
    if stopped:
        print(f"STOPPED EARLY: {stopped}", flush=True)
    return summary


def _dock_jobs(job: dict, box_specs: dict, names: dict, checkpoint: Checkpoint, stem: str) -> list:
    """Chunk up the dockings, writing out any carried-over scores first."""
    reused = job.get("reused", [])
    if reused:
        checkpoint.add([dict(row, source="reused") for row in reused], stem=stem)
        print(f"carried over {len(reused)} existing exhaustiveness-"
              f"{job['exhaustiveness']} scores", flush=True)
    seeds = job.get("seeds") or [VINA_SEED]
    pairs = job.get("pairs")
    already = {(row["ligand_id"], row["target_id"]) for row in reused}
    cheapest_first = job.get("cheapest_first", False)
    jobs = []
    for seed in seeds:
        per_target: dict[int, list] = {}
        for target_id in sorted(box_specs):
            if pairs is None:
                wanted = [
                    entry for entry in job["candidates"]
                    if (entry["ligand_id"], target_id) not in already
                ]
            else:
                allowed = {pair["ligand_id"] for pair in pairs if pair["target_id"] == target_id}
                wanted = [e for e in job["candidates"] if e["ligand_id"] in allowed]
            if cheapest_first:
                # A budget-limited pass should buy as many molecules as it can,
                # so the cheap ones go first and the guard stops among the
                # expensive tail rather than part-way through target 1.
                wanted = sorted(wanted, key=lambda e: e.get("predicted_seconds", 0.0))
                chunks = _chunks(wanted, job["chunk_size"])
            else:
                chunks = _balanced_chunks(wanted, job["chunk_size"])
            per_target[target_id] = [
                (box_specs[target_id], names[target_id], chunk, job["exhaustiveness"], seed)
                for chunk in chunks
            ]
        if cheapest_first:
            # Interleave the targets so a wave holds comparable chunks from all
            # five.  Laying them out target by target would spend the whole
            # budget on target 1 and leave the others unscored, which answers
            # nothing: a molecule has to be compared against every pocket.
            for position in range(max(len(chunks) for chunks in per_target.values())):
                for target_id in sorted(per_target):
                    if position < len(per_target[target_id]):
                        jobs.append(per_target[target_id][position])
        else:
            for target_id in sorted(per_target):
                jobs += per_target[target_id]
    return jobs


def _rescore_jobs(job: dict, box_specs: dict, names: dict) -> list:
    jobs = []
    for target_id in sorted(box_specs):
        poses = read_poses.remote(
            job["from_label"], target_id,
            ["ligand_id", "spectrum_id", "score", "pose_pdbqt"],
        )
        poses = [pose for pose in poses if pose.get("pose_pdbqt")]
        print(f"target {target_id}: {len(poses)} stored poses to rescore", flush=True)
        jobs += [
            (box_specs[target_id], names[target_id], chunk)
            for chunk in _chunks(poses, job["chunk_size"])
        ]
    return jobs


# --------------------------------------------------------------------------
# Choosing what to dock
# --------------------------------------------------------------------------


# Fitted on the calibration pass: 20 dockings at exhaustiveness 16 spanning
# 14-39 heavy atoms and 2-11 rotatable bonds, averaged over the five pockets.
# ln(seconds) = 0.325 + 0.206 * rotatable_bonds + 0.062 * heavy_atoms
# It is only used to balance chunks and to project cost, never to decide a
# score, and it is an extrapolation well outside its range for the very
# floppy molecules the shortlist excluded.
COST_FIT = (0.325, 0.206, 0.062)


def predicted_seconds(smiles: str) -> float:
    import math

    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return 50.0
    intercept, per_bond, per_atom = COST_FIT
    return math.exp(
        intercept
        + per_bond * rdMolDescriptors.CalcNumRotatableBonds(mol)
        + per_atom * mol.GetNumHeavyAtoms()
    )


def _payload(candidate: dock.Candidate) -> dict:
    return {
        "ligand_id": candidate.ligand_id,
        "smiles": candidate.smiles,
        "spectrum_id": candidate.spectrum_id,
        "molecular_weight": candidate.molecular_weight,
        "predicted_seconds": round(predicted_seconds(candidate.smiles), 1),
    }


def excluded_candidates(
    structures: list[dock.Structure], reasons: tuple[str, ...] = ("over ", "lipid-like"),
) -> list[dock.Candidate]:
    """Rebuild the molecules the shortlist threw away for the given reasons.

    ``build_shortlist`` reports what it dropped as plain text, so the molecules
    have to be put back together here.  Canonicalising and de-duplicating the
    way the shortlist does means a molecule dropped for its size keeps the
    ligand id it would have had if it had been kept.
    """
    from hashlib import sha256

    from rdkit import Chem
    from rdkit.Chem import Descriptors

    dropped = dock.build_shortlist(structures).dropped
    wanted = sorted({
        (spectrum_id, smiles) for spectrum_id, smiles, reason in dropped
        if any(reason.startswith(prefix) for prefix in reasons)
    })
    by_canonical: dict[str, dock.Candidate] = {}
    for spectrum_id, smiles in wanted:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        mol = dock.largest_fragment(mol)
        try:
            Chem.SanitizeMol(mol)
        except Exception:  # noqa: BLE001 - RDKit raises several unrelated types
            continue
        canonical = Chem.MolToSmiles(mol)
        existing = by_canonical.get(canonical)
        if existing is not None:
            by_canonical[canonical] = dock.Candidate(
                existing.ligand_id, existing.smiles,
                tuple(sorted(dict.fromkeys(existing.spectrum_ids + (spectrum_id,)))),
                existing.molecular_weight,
            )
            continue
        by_canonical[canonical] = dock.Candidate(
            "LIG_" + sha256(smiles.encode("utf-8")).hexdigest(),
            canonical, (spectrum_id,), Descriptors.MolWt(mol),
        )
    return sorted(by_canonical.values(), key=lambda candidate: candidate.spectrum_id)


def existing_refined(path: str | Path, exhaustiveness: int = 16) -> list[dict]:
    """Read the exhaustiveness-16 scores the earlier two-stage run already paid for."""
    import csv

    path, rows = Path(path), []
    if not path.exists():
        return rows
    with path.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if not row.get("refined_score") or int(row["exhaustiveness"]) != exhaustiveness:
                continue
            rows.append({
                "ligand_id": row["ligand_id"], "spectrum_id": row["spectrum_id"],
                "target_id": int(row["target_id"]), "score": float(row["refined_score"]),
                "error": None, "exhaustiveness": exhaustiveness,
                "seed": VINA_SEED, "seconds": 0.0,
            })
    return rows


def _receptors(proteins: Path, boxes: dict[int, dock.Box]) -> tuple[dict, dict]:
    receptor_pdb, names = {}, {}
    for target_id, box in sorted(boxes.items()):
        text = (proteins / f"target_{target_id}.pdb").read_text(encoding="utf-8")
        prep = dock.clean_receptor_pdb(text, box)
        receptor_pdb[str(target_id)] = prep.pdb
        names[str(target_id)] = receptor_name(target_id, prep.pdb)
    return receptor_pdb, names


@app.local_entrypoint()
def main(
    structures: str = "submission_files/structures.csv",
    proteins: str = "data/proteins",
    prior_csv: str = "outputs/docking.csv",
    label: str = "full16",
    stem: str = "",
    mode: str = "shortlist",
    from_label: str = "full16",
    pairs_json: str = "",
    seeds: str = "",
    exhaustiveness: int = 16,
    chunk_size: int = 16,
    wave_chunks: int = 100,
    budget_usd: float = 34.0,
    stop: str = "07:30",
    expected_seconds_per_docking: float = 50.0,
    reuse: bool = True,
    limit: int = 0,
    cheapest_first: bool = False,
    calibrate: bool = False,
    spawn: bool = False,
) -> None:
    """Pick the molecules here, dock them on Modal."""
    import datetime as dt

    proteins_path = Path(proteins)
    boxes = dock.load_pockets(proteins_path / "pockets.csv")
    structure_rows = dock.load_structures(structures)
    _, names = _receptors(proteins_path, boxes)
    box_specs = {
        str(target_id): {
            "target_id": target_id, "centre": list(box.centre), "size": list(box.size),
        }
        for target_id, box in boxes.items()
    }

    hour, minute = (int(part) for part in stop.split(":"))
    now = dt.datetime.now()
    at = now.replace(hour=hour, minute=minute, second=0, microsecond=0)
    if at <= now:
        at += dt.timedelta(days=1)
    deadline_epoch = int(at.timestamp())

    pairs = json.loads(Path(pairs_json).read_text(encoding="utf-8")) if pairs_json else None
    seed_list = [int(part) for part in seeds.split(",") if part.strip()] or None

    candidates: list[dock.Candidate] = []
    if mode == "shortlist":
        candidates = list(dock.build_shortlist(structure_rows).kept)
    elif mode == "excluded":
        candidates = excluded_candidates(structure_rows)
    elif mode == "pairs":
        if pairs is None:
            raise SystemExit("--mode pairs needs --pairs-json")
        wanted = {pair["ligand_id"] for pair in pairs}
        pool = list(dock.build_shortlist(structure_rows).kept) + excluded_candidates(structure_rows)
        candidates = [c for c in pool if c.ligand_id in wanted]
        missing = wanted - {c.ligand_id for c in candidates}
        if missing:
            raise SystemExit(f"{len(missing)} ligand ids in {pairs_json} are not known molecules")
    elif mode != "rescore":
        raise SystemExit(f"unknown mode {mode!r}")
    if limit:
        candidates = candidates[:limit]

    if calibrate:
        _calibrate(candidates, box_specs, names, exhaustiveness)
        return

    reused = existing_refined(prior_csv, exhaustiveness) if reuse and mode == "shortlist" else []
    known = {candidate.ligand_id for candidate in candidates}
    reused = [row for row in reused if row["ligand_id"] in known]

    job = {
        "label": label, "stem": stem or mode, "mode": mode, "from_label": from_label,
        "candidates": [_payload(candidate) for candidate in candidates],
        "pairs": pairs, "seeds": seed_list,
        "box_specs": box_specs, "names": names, "reused": reused,
        # Cheapest first is the right order whenever a pass expects to be cut
        # off by its budget: it buys the most molecules before that happens.
        "cheapest_first": cheapest_first or mode == "excluded",
        "chunk_size": chunk_size, "wave_chunks": wave_chunks,
        "exhaustiveness": exhaustiveness, "budget_usd": budget_usd,
        "deadline_epoch": deadline_epoch,
        "expected_seconds_per_docking": expected_seconds_per_docking,
    }
    if mode == "rescore":
        planned = 0
    elif pairs is not None:
        # In pairs mode each entry names its own target, so the count is the
        # number of pairs, not molecules times every pocket.
        planned = len(pairs) * len(seed_list or [VINA_SEED])
    else:
        planned = len(candidates) * len(boxes) * len(seed_list or [VINA_SEED]) - len(reused)
    print(f"{mode}: {len(candidates)} molecules, reusing {len(reused)} scores, "
          f"about {planned} dockings; stop at {at:%H:%M}, budget ${budget_usd:.2f}")

    if spawn:
        handle = run_pass.spawn(job)
        Path("outputs/nightly").mkdir(parents=True, exist_ok=True)
        Path(f"outputs/nightly/{label}_{job['stem']}.call").write_text(
            handle.object_id + "\n", encoding="utf-8")
        print(f"SPAWNED {job['stem']}: {handle.object_id}")
        return
    print(json.dumps(run_pass.remote(job), indent=2))


def _calibrate(candidates, box_specs, names, exhaustiveness: int) -> None:
    """Dock a size-stratified handful into every pocket and price the passes.

    Docking time climbs with the number of rotatable bonds, so an average over
    a random handful would be luck.  This samples the heavy-atom distribution
    at fixed quantiles and reports the spread as well as the mean.
    """
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    ordered = sorted(candidates, key=lambda c: Chem.MolFromSmiles(c.smiles).GetNumHeavyAtoms())
    picks = [ordered[int(q * (len(ordered) - 1))] for q in (0.1, 0.4, 0.7, 0.95)]
    for candidate in picks:
        mol = Chem.MolFromSmiles(candidate.smiles)
        print(f"  sample: {mol.GetNumHeavyAtoms()} heavy atoms, "
              f"{rdMolDescriptors.CalcNumRotatableBonds(mol)} rotatable bonds")
    jobs = [
        (box_specs[str(target_id)], names[str(target_id)],
         [_payload(candidate) for candidate in picks], exhaustiveness, VINA_SEED)
        for target_id in sorted(int(key) for key in box_specs)
    ]
    results = list(dock_chunk16.starmap(jobs, order_outputs=False))
    times: list[float] = []
    for result in sorted(results, key=lambda r: r["target_id"]):
        each = [row["seconds"] for row in result["rows"] if row["score"] is not None]
        times += each
        print(f"target {result['target_id']}: maps {result['map_seconds']}s, "
              f"chunk {result['chunk_seconds']}s, peak RSS {result['peak_rss_mib']:.0f} MiB, "
              f"per docking {[round(value) for value in each]}")
    for row in (r for result in results for r in result["rows"] if r["score"] is None):
        reason = (row["error"] or "").strip().splitlines()[-1:]
        print(f"FAILED target {row['target_id']}: {reason}")
    if not times:
        raise SystemExit("calibration produced no scores")

    rate = rate_per_second()
    mean = sum(times) / len(times)
    maps = max(result["map_seconds"] for result in results)
    print(f"\nper docking: mean {mean:.0f}s, min {min(times):.0f}s, max {max(times):.0f}s "
          f"over {len(times)} dockings; map build up to {maps:.0f}s")
    print(f"peak RSS {max(r['peak_rss_mib'] for r in results):.0f} MiB "
          f"of {DOCK_MEMORY_MIB} MiB requested")
    print(f"container-second rate ${rate:.8f} (overhead x{OVERHEAD})")
    for count, what in (
        (7490, "shortlist re-dock at 16, 150 reused"),
        (1575, "excluded molecules (315 x 5) -- bigger and floppier, expect slower"),
        (1000, "seed repeats (top 100 x 5 targets x 2 extra seeds)"),
    ):
        seconds = count * mean + (count / 16) * maps
        print(f"  {what}: {count} dockings ~ ${seconds * rate:.2f} "
              f"({seconds / 3600:.1f} container-hours)")
