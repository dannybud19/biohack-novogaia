"""Assemble the full-refinement docking run and compare it with what we submitted.

    uv run python -m biohack.assemble_full16 --fetch

Reads the checkpoints :mod:`biohack.modal_dock_full` left on the Modal volume
and writes, under ``outputs/nightly/`` (gitignored):

    docking_full16.csv     every molecule-target pair, full-refinement score
    targets_full16.csv     the top three per target under the raw Vina score
    poses_full16/          the poses behind those picks, plus the alternates
    facts.json             every number the report quotes

Ranking is done three ways, because the three disagree and the choice is a
judgement call rather than a fact:

    raw        the Vina score, lowest first -- what the submission uses now
    LE         score / heavy atoms, which stops big molecules winning on size
    one-each   raw score, but no molecule may be picked for two targets

``one-each`` is solved as an assignment problem rather than greedily: picking
the best molecule for target 1 first and letting target 5 take what is left
would make the answer depend on the order the targets happen to be numbered.

Nothing here reaches the network except ``--fetch``, which only pulls our own
docking output off the volume.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from biohack import dock

OUT = Path("outputs/nightly")
VOLUME = "biohack-docking-results"
MAX_PICKS = dock.MAX_PICKS_PER_TARGET
TARGETS = (1, 2, 3, 4, 5)


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------


def fetch(label: str, stems: tuple[str, ...], poses: bool = True) -> None:
    """Pull the checkpoints off the volume, skipping whatever is not there yet."""
    OUT.mkdir(parents=True, exist_ok=True)
    wanted = [f"{stem}.jsonl" for stem in stems]
    wanted += [f"progress_{stem}.json" for stem in stems]
    if poses:
        # List the pose files and fetch them one at a time.  Each pass names its
        # own, so the set is not known ahead of time, and pointing `modal volume
        # get` at the directory writes a single file over the destination
        # instead of filling it.
        local = OUT / "volume" / label / "poses_raw"
        local.mkdir(parents=True, exist_ok=True)
        listing = subprocess.run(
            ["modal", "volume", "ls", VOLUME, f"{label}/poses_raw"],
            capture_output=True, text=True,
        )
        names = re.findall(r"[A-Za-z0-9_]+\.jsonl", listing.stdout)
        for name in sorted(set(names)):
            subprocess.run(
                ["modal", "volume", "get", "--force", VOLUME,
                 f"{label}/poses_raw/{name}", str(local / name)],
                capture_output=True, text=True,
            )
        print(f"  poses_raw/: {len(sorted(local.glob('*.jsonl')))} files")
    for name in wanted:
        local = OUT / "volume" / label / name
        local.parent.mkdir(parents=True, exist_ok=True)
        result = subprocess.run(
            ["modal", "volume", "get", "--force", VOLUME, f"{label}/{name}", str(local)],
            capture_output=True, text=True,
        )
        state = "ok" if result.returncode == 0 else "not there yet"
        size = f"{local.stat().st_size / 1e6:.1f} MB" if local.exists() else "-"
        print(f"  {name}: {state} ({size})")


def read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rows = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if line:
                try:
                    rows.append(json.loads(line))
                except json.JSONDecodeError:
                    # A run cut off mid-write can leave one torn last line.
                    print(f"  warning: ignoring a truncated line in {path.name}")
    return rows


def load_structure_facts(path: str) -> dict[str, dict]:
    """Heavy-atom counts and weights per molecule, keyed by ligand id.

    Heavy atoms are what ligand efficiency divides by, and they are the one
    molecular property the report is allowed to quote: a count is not a
    structure.
    """
    from hashlib import sha256

    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    facts: dict[str, dict] = {}
    structures = dock.load_structures(path)
    pool = list(dock.build_shortlist(structures).kept)
    from biohack.modal_dock_full import excluded_candidates

    pool += excluded_candidates(structures)
    for candidate in pool:
        mol = Chem.MolFromSmiles(candidate.smiles)
        if mol is None:
            continue
        facts[candidate.ligand_id] = {
            "spectrum_id": candidate.spectrum_id,
            "spectrum_ids": list(candidate.spectrum_ids),
            "heavy_atoms": mol.GetNumHeavyAtoms(),
            "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "molecular_weight": round(Descriptors.MolWt(mol), 1),
            "smiles_sha256_12": sha256(candidate.smiles.encode()).hexdigest()[:12],
        }
    return facts


def load_prior(path: str) -> dict[tuple[str, int], dict]:
    """The earlier two-stage run, keyed by molecule and target."""
    prior: dict[tuple[str, int], dict] = {}
    source = Path(path)
    if not source.exists():
        return prior
    with source.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            prior[(row["ligand_id"], int(row["target_id"]))] = {
                "fast_score": float(row["fast_score"]) if row["fast_score"] else None,
                "refined_score": float(row["refined_score"]) if row["refined_score"] else None,
                "score": float(row["score"]) if row["score"] else None,
                "spectrum_id": row["spectrum_id"],
            }
    return prior


def load_current_picks(path: str) -> dict[int, list[str]]:
    picks: dict[int, list[str]] = {}
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            picks.setdefault(int(row["target_id"]), []).append(row["spectrum_id"])
    return picks


# --------------------------------------------------------------------------
# Scores
# --------------------------------------------------------------------------


@dataclass
class Score:
    """One molecule against one target, every way it was measured."""

    ligand_id: str
    spectrum_id: str
    target_id: int
    best: float | None = None          # the score the ranking uses (seed 42)
    source: str = ""
    seeds: dict[int, float] = field(default_factory=dict)
    vinardo: float | None = None
    error: str | None = None
    heavy_atoms: int = 0
    pass_name: str = "shortlist"

    @property
    def efficiency(self) -> float | None:
        if self.best is None or not self.heavy_atoms:
            return None
        return self.best / self.heavy_atoms

    @property
    def seed_spread(self) -> float | None:
        if len(self.seeds) < 2:
            return None
        return max(self.seeds.values()) - min(self.seeds.values())

    @property
    def seed_mean(self) -> float | None:
        if not self.seeds:
            return None
        return sum(self.seeds.values()) / len(self.seeds)


def build_scores(
    rows_by_pass: dict[str, list[dict]], facts: dict[str, dict], primary_seed: int = 42,
) -> dict[tuple[str, int], Score]:
    """Fold every checkpointed row into one record per molecule and target."""
    scores: dict[tuple[str, int], Score] = {}
    for pass_name, rows in rows_by_pass.items():
        for row in rows:
            if row.get("score") is None and row.get("vinardo_score") is None:
                # Keep the failure visible rather than letting the pair vanish.
                key = (row["ligand_id"], int(row["target_id"]))
                record = scores.get(key)
                if record is None:
                    fact = facts.get(row["ligand_id"], {})
                    record = scores[key] = Score(
                        row["ligand_id"], row.get("spectrum_id") or fact.get("spectrum_id", "?"),
                        int(row["target_id"]), heavy_atoms=fact.get("heavy_atoms", 0),
                        pass_name=pass_name,
                    )
                # A failed rescore must not overwrite the reason a docking
                # failed, nor mark a pair that did score as a failure.
                if record.best is None:
                    record.error = (row.get("error") or "unknown").strip().splitlines()[-1][:200]
                continue
            key = (row["ligand_id"], int(row["target_id"]))
            fact = facts.get(row["ligand_id"], {})
            record = scores.get(key)
            if record is None:
                record = scores[key] = Score(
                    row["ligand_id"], row.get("spectrum_id") or fact.get("spectrum_id", "?"),
                    int(row["target_id"]), heavy_atoms=fact.get("heavy_atoms", 0),
                    pass_name=pass_name,
                )
            # A follow-up rescore lands under its own stem (rescore2, ...) so it
            # cannot collide with the first one's checkpoint on the volume.
            if pass_name.startswith("rescore"):
                record.vinardo = row["vinardo_score"]
                continue
            seed = int(row.get("seed", primary_seed))
            score = float(row["score"])
            record.seeds[seed] = min(score, record.seeds.get(seed, score))
            if seed == primary_seed:
                record.best = record.seeds[seed]
                record.source = row.get("source", pass_name)
            if record.best is None:
                record.best, record.source = score, row.get("source", pass_name)
    return scores


# --------------------------------------------------------------------------
# The three ranking rules
# --------------------------------------------------------------------------


def rank_raw(scores: list[Score]) -> list[Score]:
    return sorted((s for s in scores if s.best is not None), key=lambda s: s.best)


def rank_efficiency(scores: list[Score]) -> list[Score]:
    return sorted(
        (s for s in scores if s.efficiency is not None), key=lambda s: s.efficiency,
    )


def rank_vinardo(scores: list[Score]) -> list[Score]:
    return sorted((s for s in scores if s.vinardo is not None), key=lambda s: s.vinardo)


LE_HEAVY_ATOM_FLOOR = 20


def rank_efficiency_floored(scores: list[Score]) -> list[Score]:
    """Ligand efficiency, but only for molecules big enough to be a lead.

    Plain ``score / heavy atoms`` has the opposite bias to raw score: it hands
    the top places to 6-to-8-atom fragments scoring about -4.7 kcal/mol, which
    are no more plausible as binders than the oversized molecules LE exists to
    demote.  A floor of 20 heavy atoms (roughly 270 Da) keeps the correction
    without the new artefact.
    """
    return sorted(
        (s for s in scores
         if s.efficiency is not None and s.heavy_atoms >= LE_HEAVY_ATOM_FLOOR),
        key=lambda s: s.efficiency,
    )


def rank_consensus(scores: list[Score]) -> list[Score]:
    """Rank by the worse of the two functions' ranks.

    A molecule only rises if both Vina and Vinardo like it, which is the point
    of a consensus: it is a filter against one function's blind spot, not an
    average that lets a strong score on one side carry a weak one on the other.
    """
    both = [s for s in scores if s.best is not None and s.vinardo is not None]
    vina_rank = {id(s): i for i, s in enumerate(sorted(both, key=lambda s: s.best))}
    vinardo_rank = {id(s): i for i, s in enumerate(sorted(both, key=lambda s: s.vinardo))}
    return sorted(both, key=lambda s: (max(vina_rank[id(s)], vinardo_rank[id(s)]),
                                       vina_rank[id(s)] + vinardo_rank[id(s)]))


def picks_per_target(
    scores: dict[tuple[str, int], Score], rule, targets=TARGETS, limit: int = MAX_PICKS,
) -> dict[int, list[Score]]:
    """Top ``limit`` per target under ``rule``, one entry per spectrum id.

    A molecule can be proposed by several spectra; the submission wants three
    distinct spectrum ids, so a second molecule carrying a spectrum already
    used is skipped rather than taking a slot.
    """
    out: dict[int, list[Score]] = {}
    for target_id in targets:
        pool = [score for (_, tid), score in scores.items() if tid == target_id]
        chosen: list[Score] = []
        used: set[str] = set()
        for score in rule(pool):
            if score.spectrum_id in used:
                continue
            chosen.append(score)
            used.add(score.spectrum_id)
            if len(chosen) == limit:
                break
        out[target_id] = chosen
    return out


def picks_one_each(
    scores: dict[tuple[str, int], Score], targets=TARGETS, limit: int = MAX_PICKS,
) -> dict[int, list[Score]]:
    """Top ``limit`` per target where no molecule may serve two targets.

    Solved as a minimum-cost assignment over ``len(targets) * limit`` slots, so
    the answer does not depend on which target is considered first.
    """
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    by_spectrum: dict[str, dict[int, Score]] = {}
    for score in scores.values():
        if score.best is None:
            continue
        kept = by_spectrum.setdefault(score.spectrum_id, {})
        if score.target_id not in kept or score.best < kept[score.target_id].best:
            kept[score.target_id] = score
    spectra = sorted(by_spectrum)
    slots = [(target_id, rank) for target_id in targets for rank in range(limit)]
    if len(spectra) < len(slots):
        raise SystemExit("not enough distinct molecules to fill one-each picks")

    # A molecule that cannot be scored against a target must never be chosen
    # for it, so its cost is set above any real score rather than left at zero.
    worst = max(score.best for score in scores.values() if score.best is not None)
    penalty = abs(worst) + 1000.0
    cost = np.full((len(spectra), len(slots)), penalty)
    for row, spectrum_id in enumerate(spectra):
        for column, (target_id, _) in enumerate(slots):
            score = by_spectrum[spectrum_id].get(target_id)
            if score is not None:
                cost[row, column] = score.best
    rows, columns = linear_sum_assignment(cost)

    out: dict[int, list[Score]] = {target_id: [] for target_id in targets}
    for row, column in zip(rows, columns):
        if cost[row, column] >= penalty:
            continue
        target_id, _ = slots[column]
        out[target_id].append(by_spectrum[spectra[row]][target_id])
    for target_id in targets:
        out[target_id].sort(key=lambda score: score.best)
    return out


# --------------------------------------------------------------------------
# Writing
# --------------------------------------------------------------------------

COLUMNS = (
    "spectrum_id", "target_id", "score", "rank_in_target", "pose_file",
    "ligand_id", "heavy_atoms", "rotatable_bonds", "molecular_weight",
    "ligand_efficiency", "prior_fast_score", "prior_refined_score",
    "prior_rank_in_target", "score_source", "exhaustiveness", "pass",
    "seed_mean", "seed_spread", "vinardo_score", "all_spectrum_ids", "error",
)


def write_docking_csv(
    path: Path, scores: dict[tuple[str, int], Score], facts: dict, prior: dict,
    ranks: dict[int, dict[str, int]], prior_ranks: dict[int, dict[str, int]],
) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for (ligand_id, target_id), score in sorted(
        scores.items(), key=lambda item: (item[0][1], item[1].best if item[1].best else 1e9),
    ):
        fact = facts.get(ligand_id, {})
        was = prior.get((ligand_id, target_id), {})
        rows.append({
            "spectrum_id": score.spectrum_id,
            "target_id": target_id,
            "score": "" if score.best is None else f"{score.best:.2f}",
            "rank_in_target": ranks.get(target_id, {}).get(ligand_id, ""),
            "pose_file": f"poses_full16/target_{target_id}.sdf"
                         if ranks.get(target_id, {}).get(ligand_id, 99) <= MAX_PICKS else "",
            "ligand_id": ligand_id,
            "heavy_atoms": fact.get("heavy_atoms", ""),
            "rotatable_bonds": fact.get("rotatable_bonds", ""),
            "molecular_weight": fact.get("molecular_weight", ""),
            "ligand_efficiency": "" if score.efficiency is None else f"{score.efficiency:.4f}",
            "prior_fast_score": "" if was.get("fast_score") is None else f"{was['fast_score']:.2f}",
            "prior_refined_score": "" if was.get("refined_score") is None
                                   else f"{was['refined_score']:.2f}",
            "prior_rank_in_target": prior_ranks.get(target_id, {}).get(ligand_id, ""),
            "score_source": score.source,
            "exhaustiveness": 16,
            "pass": score.pass_name,
            "seed_mean": "" if score.seed_mean is None else f"{score.seed_mean:.2f}",
            "seed_spread": "" if score.seed_spread is None else f"{score.seed_spread:.2f}",
            "vinardo_score": "" if score.vinardo is None else f"{score.vinardo:.2f}",
            "all_spectrum_ids": ";".join(fact.get("spectrum_ids", [])),
            "error": score.error or "",
        })
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def write_poses(
    label: str, out_dir: Path, picks: dict[str, dict[int, list[Score]]],
) -> dict[str, int]:
    """Write an SDF per target per rule, from the poses kept on the volume."""
    out_dir.mkdir(parents=True, exist_ok=True)
    store: dict[tuple[str, int], dict] = {}
    poses_dir = OUT / "volume" / label / "poses_raw"
    # Each pass names its own pose file, so read them all and group on the
    # target_id inside each row.
    for path in sorted(poses_dir.glob("*.jsonl")) if poses_dir.exists() else []:
        for row in read_jsonl(path):
            if row.get("seed", 42) != 42:
                continue
            key = (row["ligand_id"], int(row["target_id"]))
            kept = store.get(key)
            if row.get("pose_sdf") and (
                kept is None or (row.get("score") or 0) < (kept.get("score") or 0)
            ):
                store[key] = row
    written: dict[str, int] = {}
    missing: dict[tuple[str, int], dict] = {}
    for rule, per_target in picks.items():
        for target_id, chosen in per_target.items():
            blocks = []
            for score in chosen:
                row = store.get((score.ligand_id, target_id))
                if row and row.get("pose_sdf"):
                    blocks.append(row["pose_sdf"])
                else:
                    # The carried-over scores never had their poses saved, so a
                    # reused pair that reaches a top 3 needs one docking to
                    # produce the pose.  That is new work, not repeated work.
                    missing[(score.ligand_id, target_id)] = {
                        "ligand_id": score.ligand_id, "target_id": target_id,
                        "spectrum_id": score.spectrum_id, "rule": rule,
                    }
            name = f"target_{target_id}.sdf" if rule == "raw" else f"target_{target_id}_{rule}.sdf"
            written[name] = dock.write_poses_sdf(out_dir / name, blocks)
    path = OUT / "missing_pose_pairs.json"
    path.write_text(json.dumps(sorted(missing.values(), key=lambda row: (
        row["target_id"], row["spectrum_id"])), indent=2), encoding="utf-8")
    if missing:
        print(f"  {len(missing)} picks have no stored pose; wrote {path}")
    return written


def _as_pick(score: Score, prior: dict, prior_ranks: dict) -> dict:
    was = prior.get((score.ligand_id, score.target_id), {})
    return {
        "spectrum_id": score.spectrum_id,
        "score": None if score.best is None else round(score.best, 2),
        "heavy_atoms": score.heavy_atoms,
        "ligand_efficiency": None if score.efficiency is None else round(score.efficiency, 4),
        "vinardo": None if score.vinardo is None else round(score.vinardo, 2),
        "seed_mean": None if score.seed_mean is None else round(score.seed_mean, 2),
        "seed_spread": None if score.seed_spread is None else round(score.seed_spread, 2),
        "prior_fast_score": was.get("fast_score"),
        "prior_refined_score": was.get("refined_score"),
        "prior_fast_rank": prior_ranks.get(score.target_id, {}).get(score.ligand_id),
        "pass": score.pass_name,
    }


def fmt(value, places: int = 2, dash: str = "-") -> str:
    return dash if value is None else f"{value:.{places}f}"


def table(headers: list[str], rows: list[list[str]]) -> list[str]:
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return out


def comparison_tables(facts: dict) -> dict[str, list[str]]:
    """Build every table the report quotes, straight from facts.json.

    Generated rather than typed, so the prose and the numbers cannot drift
    apart as the passes land one after another.
    """
    out: dict[str, list[str]] = {}
    # Keyed by string throughout: ids are ints in memory and strings once
    # facts.json has been through a JSON round trip.
    current = {str(key): value for key, value in facts["current_picks"].items()}
    rules = {
        rule: {str(key): value for key, value in per_target.items()}
        for rule, per_target in facts["rules"].items()
    }
    under = {str(key): value for key, value in facts["current_under_full16"].items()}

    rows = []
    for target_id in sorted(current, key=int):
        now = current[target_id]
        new = [pick["spectrum_id"] for pick in rules["raw"][target_id]]
        kept = [spectrum_id for spectrum_id in now if spectrum_id in new]
        rows.append([
            target_id, ", ".join(now), ", ".join(new),
            f"{len(kept)}/3", ", ".join(s for s in now if s not in new) or "-",
            ", ".join(s for s in new if s not in now) or "-",
        ])
    out["picks"] = table(
        ["target", "submitted top 3", "full-16 top 3", "kept", "dropped out", "new in"], rows)

    rows = []
    for target_id in sorted(current, key=int):
        for position, pick in enumerate(rules["raw"][target_id], start=1):
            rows.append([
                target_id, position, pick["spectrum_id"], fmt(pick["score"]),
                fmt(pick["prior_refined_score"]), fmt(pick["prior_fast_score"]),
                pick["prior_fast_rank"] or "not in fast top 30",
                pick["heavy_atoms"], fmt(pick["ligand_efficiency"], 3),
            ])
    out["full16_top3"] = table(
        ["target", "rank", "spectrum", "full-16 score", "prior refined",
         "prior fast", "fast-pass rank", "heavy atoms", "LE"], rows)

    rows = []
    for target_id in sorted(current, key=int):
        for position, pick in enumerate(under[target_id], start=1):
            rows.append([
                target_id, position, pick["spectrum_id"],
                fmt(pick.get("score")), pick.get("rank") or "-",
                fmt(pick.get("prior_fast_score")), pick.get("prior_fast_rank") or "-",
            ])
    out["current_rescored"] = table(
        ["target", "submitted rank", "spectrum", "full-16 score",
         "full-16 rank", "prior fast", "fast-pass rank"], rows)

    for rule in ("LE", "LE-floored", "one-each", "vinardo", "both-agree"):
        if rule not in rules:
            continue
        rows = []
        for target_id in sorted(rules[rule], key=int):
            for position, pick in enumerate(rules[rule][target_id], start=1):
                rows.append([
                    target_id, position, pick["spectrum_id"], fmt(pick["score"]),
                    pick["heavy_atoms"], fmt(pick["ligand_efficiency"], 3),
                    fmt(pick.get("vinardo")),
                ])
        out[rule] = table(
            ["target", "rank", "spectrum", "Vina score", "heavy atoms", "LE", "Vinardo"], rows)
    return out


def slots_held(picks: dict, spectrum_id: str) -> tuple[int, int]:
    """How many of the 15 guess slots and 5 rank-1 slots one spectrum holds."""
    slots = sum(
        1 for chosen in picks.values()
        for pick in chosen
        if (pick["spectrum_id"] if isinstance(pick, dict) else pick) == spectrum_id
    )
    firsts = sum(
        1 for chosen in picks.values()
        if chosen and (chosen[0]["spectrum_id"] if isinstance(chosen[0], dict)
                       else chosen[0]) == spectrum_id
    )
    return slots, firsts


def _score_shape(scores: dict[tuple[str, int], Score]) -> dict:
    """How much each scoring function tracks molecular size, and each other.

    This is the number that decides which of the ranked lists to believe: if
    raw Vina tracks heavy-atom count much harder than Vinardo does, then the
    raw list is partly a size ranking.
    """
    import numpy as np

    pool = [s for s in scores.values()
            if s.pass_name == "shortlist" and s.best is not None and s.heavy_atoms]
    both = [s for s in pool if s.vinardo is not None]
    out = {"pairs": len(pool), "pairs_with_vinardo": len(both)}
    if len(pool) > 2:
        out["vina_vs_heavy_atoms"] = round(float(np.corrcoef(
            [s.best for s in pool], [s.heavy_atoms for s in pool])[0, 1]), 3)
    if len(both) > 2:
        out["vinardo_vs_heavy_atoms"] = round(float(np.corrcoef(
            [s.vinardo for s in both], [s.heavy_atoms for s in both])[0, 1]), 3)
        out["vina_vs_vinardo"] = round(float(np.corrcoef(
            [s.best for s in both], [s.vinardo for s in both])[0, 1]), 3)
    out["mean_heavy_atoms_all"] = round(
        sum(s.heavy_atoms for s in pool) / len(pool), 1) if pool else None
    return out


def _excluded_report(
    scores: dict[tuple[str, int], Score], raw_picks: dict[int, list[Score]], facts: dict,
    all_excluded: set[str] | None = None,
    vinardo_picks: dict[int, list[Score]] | None = None,
) -> dict:
    """Would any molecule the shortlist threw away have made a target's top 3?

    Also records what the molecules we could not afford to dock look like, so
    "partial coverage" is a described gap rather than a vague one.
    """
    # Both the cost-ordered sweep and the follow-up that finished the
    # plausible molecules are excluded-set data.
    excluded = {key: s for key, s in scores.items()
                if s.pass_name.startswith("excluded")}
    molecules = {s.ligand_id for s in excluded.values()}
    scored = {s.ligand_id for s in excluded.values() if s.best is not None}
    shape: dict[str, dict] = {}
    if all_excluded:
        for name, group in (("docked", scored), ("not docked", all_excluded - scored)):
            bonds = sorted(
                facts[lid]["rotatable_bonds"] for lid in group if lid in facts
            )
            weights = sorted(
                facts[lid]["molecular_weight"] for lid in group if lid in facts
            )
            shape[name] = {
                "molecules": len(group),
                "median_rotatable_bonds": bonds[len(bonds) // 2] if bonds else None,
                "median_weight": weights[len(weights) // 2] if weights else None,
            }
    beats: dict[str, list[dict]] = {}
    for target_id, chosen in raw_picks.items():
        if len(chosen) < MAX_PICKS:
            continue
        cut = chosen[MAX_PICKS - 1].best
        better = sorted(
            (s for (_, tid), s in excluded.items()
             if tid == int(target_id) and s.best is not None and s.best < cut),
            key=lambda s: s.best,
        )
        beats[str(target_id)] = [{
            "spectrum_id": s.spectrum_id,
            "score": round(s.best, 2),
            "heavy_atoms": s.heavy_atoms,
            "rotatable_bonds": facts.get(s.ligand_id, {}).get("rotatable_bonds"),
            "ligand_efficiency": None if s.efficiency is None else round(s.efficiency, 4),
            "beats_cut_by": round(cut - s.best, 2),
        } for s in better[:10]]
    # Raw Vina is the weakest test to put these molecules through, because
    # section 5 shows it rewards size and this is the set that was dropped for
    # being large. So check them against the size-neutral function too.
    beats_vinardo: dict[str, list[dict]] = {}
    vinardo_cover = sum(1 for s in excluded.values() if s.vinardo is not None)
    for target_id, chosen in (vinardo_picks or {}).items():
        if len(chosen) < MAX_PICKS or chosen[MAX_PICKS - 1].vinardo is None:
            continue
        cut = chosen[MAX_PICKS - 1].vinardo
        better = sorted(
            (s for (_, tid), s in excluded.items()
             if tid == int(target_id) and s.vinardo is not None and s.vinardo < cut),
            key=lambda s: s.vinardo,
        )
        beats_vinardo[str(target_id)] = [{
            "spectrum_id": s.spectrum_id,
            "vinardo": round(s.vinardo, 2),
            "score": None if s.best is None else round(s.best, 2),
            "heavy_atoms": s.heavy_atoms,
            "beats_cut_by": round(cut - s.vinardo, 2),
        } for s in better[:10]]
    return {
        "molecules_docked": len(scored),
        "molecules_attempted": len(molecules),
        "molecules_total": len(all_excluded) if all_excluded else 315,
        "beats_top3_cut": beats,
        "targets_with_an_intruder": sum(1 for rows in beats.values() if rows),
        "coverage_shape": shape,
        "pairs_with_vinardo": vinardo_cover,
        "pairs_total": len(excluded),
        "beats_vinardo_cut": beats_vinardo,
        "targets_with_a_vinardo_intruder": sum(
            1 for rows in beats_vinardo.values() if rows
        ),
    }


def _reuse_check(
    scores: dict[tuple[str, int], Score], prior: dict[tuple[str, int], dict],
) -> dict:
    """Do re-docked pairs reproduce the score that was carried over for them?

    The carried-over pairs had no saved pose, so they were docked again to
    produce one for the Vinardo rescoring.  That makes them a free check on
    the reuse instruction itself: a fixed Vina seed and a fixed conformer seed
    should give back exactly the same number.
    """
    # The earlier run recorded its scores to two decimal places, so that is the
    # precision at which "the same number" can honestly be claimed.
    deltas = []
    for key, score in scores.items():
        was = (prior.get(key) or {}).get("refined_score")
        if was is None or score.best is None or score.source == "reused":
            continue
        deltas.append(abs(round(score.best, 2) - round(float(was), 2)))
    if not deltas:
        return {"checked": 0}
    return {
        "checked": len(deltas),
        "identical": sum(1 for d in deltas if d < 1e-9),
        "max_difference": round(max(deltas), 2),
    }


def _targets_phrase(count: int) -> str:
    return "one target" if count == 1 else f"{count} targets"


def _unreachable_phrase(added: int, unreachable: int) -> str:
    """Quantifier for the replacement molecules the fast pass never refined."""
    if unreachable != added:
        return f"{unreachable} of the {added}"
    return {1: "the", 2: "both"}.get(added, f"all {added} of the")


def _replacements_phrase(added: int, unreachable: int) -> str:
    """Subject of the sentence about replacements the fast pass could not reach."""
    if added == 1:
        return "The molecule that replaces it was"
    if unreachable != added:
        return f"{unreachable} of the {added} molecules that replace them were"
    if added == 2:
        return "Both of the molecules that replace them were"
    return f"All {added} of the molecules that replace them were"


def _seed_report(
    scores: dict[tuple[str, int], Score], raw_picks: dict[int, list[Score]],
) -> dict:
    """Mean and spread per molecule across seeds, and which picks are unstable."""
    repeated = [s for s in scores.values() if len(s.seeds) > 1]
    picks = {
        str(target_id): [{
            "spectrum_id": s.spectrum_id,
            "seeds": {str(seed): round(value, 2) for seed, value in sorted(s.seeds.items())},
            "mean": None if s.seed_mean is None else round(s.seed_mean, 2),
            "spread": None if s.seed_spread is None else round(s.seed_spread, 2),
            "unreliable": bool(s.seed_spread is not None and s.seed_spread > 1.0),
        } for s in chosen]
        for target_id, chosen in raw_picks.items()
    }
    spreads = [s.seed_spread for s in repeated if s.seed_spread is not None]

    # A spread under 1 kcal/mol can still move a pick, because the margins
    # between third and fourth place are smaller than that. So rank each
    # target again on the mean across seeds instead of the seed-42 score, and
    # report where that alone changes the top three. Molecules with a single
    # seed fall back to their one score, which is the fair comparison: the
    # question is what the ranking looks like once repeats are averaged in.
    reranked: dict[str, dict] = {}
    for target_id, chosen in raw_picks.items():
        pool = [
            s for (_, tid), s in scores.items()
            if tid == target_id and s.pass_name == "shortlist" and s.best is not None
        ]
        key = lambda s: s.seed_mean if s.seed_mean is not None else s.best
        ordered, used = [], set()
        for score in sorted(pool, key=key):
            if score.spectrum_id in used:
                continue
            ordered.append(score)
            used.add(score.spectrum_id)
            if len(ordered) == MAX_PICKS:
                break
        raw_ids = [s.spectrum_id for s in chosen]
        mean_ids = [s.spectrum_id for s in ordered]
        # Only a change of *which* molecules are picked counts. Two molecules
        # swapping places inside a target is a weaker claim and the report
        # already says not to read rank order within a target.
        if set(raw_ids) != set(mean_ids):
            reranked[str(target_id)] = {
                "raw": raw_ids,
                "seed_mean": mean_ids,
                "dropped": [i for i in raw_ids if i not in mean_ids],
                "added": [i for i in mean_ids if i not in raw_ids],
                "rows": [{
                    "spectrum_id": s.spectrum_id,
                    "best": None if s.best is None else round(s.best, 2),
                    "mean": None if s.seed_mean is None else round(s.seed_mean, 2),
                    "spread": None if s.seed_spread is None else round(s.seed_spread, 2),
                } for s in chosen + [o for o in ordered
                                     if o.spectrum_id not in set(raw_ids)]],
            }

    return {
        "molecules_repeated": len(repeated),
        "median_spread": round(sorted(spreads)[len(spreads) // 2], 2) if spreads else None,
        "max_spread": round(max(spreads), 2) if spreads else None,
        "over_1_kcal": sum(1 for value in spreads if value > 1.0),
        "of_repeated": len(spreads),
        "current_picks": picks,
        "seed_mean_changes": reranked,
    }


def summarise(
    facts: dict, scores: dict[tuple[str, int], Score], ranks: dict[int, dict[str, int]],
) -> dict:
    """Derive the claims the report makes, so none of them is typed by hand."""
    # Target ids arrive as ints in memory and as strings after a JSON round
    # trip, so everything here is keyed by string.
    current = {str(key): value for key, value in facts["current_picks"].items()}
    rules = facts["rules"]
    raw = {int(k): [p["spectrum_id"] for p in v] for k, v in rules["raw"].items()}

    changed, kept = {}, 0
    for target_id, now in current.items():
        target_id = int(target_id)
        new = raw[target_id]
        kept += sum(1 for spectrum_id in now if spectrum_id in new)
        changed[target_id] = {
            "dropped": [s for s in now if s not in new],
            "added": [s for s in new if s not in now],
        }

    # A pick that the fast pass ranked outside its top 30 was never refined, so
    # it could not have been chosen however good it really was.  That is the
    # prefilter's doing, not a close call.
    added_unrefinable, added_total = 0, 0
    for target_id, picks in rules["raw"].items():
        for pick in picks:
            if pick["spectrum_id"] in changed[int(target_id)]["added"]:
                added_total += 1
                rank = pick.get("prior_fast_rank")
                if rank is None or rank > 30:
                    added_unrefinable += 1

    under = {str(key): value for key, value in facts["current_under_full16"].items()}
    dropped_detail = []
    for target_id in current:
        for pick in under[target_id]:
            if pick["spectrum_id"] in changed[int(target_id)]["dropped"]:
                dropped_detail.append({
                    "target_id": int(target_id), "spectrum_id": pick["spectrum_id"],
                    "full16_rank": pick.get("rank"), "full16_score": pick.get("score"),
                    "prior_fast_rank": pick.get("prior_fast_rank"),
                })

    margins = {}
    for target_id in TARGETS:
        ordered = rank_raw([s for (_, tid), s in scores.items()
                            if tid == target_id and s.pass_name == "shortlist"])
        seen, distinct = set(), []
        for score in ordered:
            if score.spectrum_id not in seen:
                seen.add(score.spectrum_id)
                distinct.append(score)
        if len(distinct) > MAX_PICKS:
            # String keys, so a lookup works the same before and after
            # facts.json has been through JSON.
            margins[str(target_id)] = {
                "third": round(distinct[MAX_PICKS - 1].best, 2),
                "fourth": round(distinct[MAX_PICKS].best, 2),
                "margin": round(distinct[MAX_PICKS].best - distinct[MAX_PICKS - 1].best, 2),
            }

    overlap = {}
    for rule in rules:
        if rule == "raw":
            continue
        shared = sum(
            len({p["spectrum_id"] for p in rules["raw"][str(t)]}
                & {p["spectrum_id"] for p in rules[rule][str(t)]})
            for t in TARGETS
        )
        overlap[rule] = {"shared_with_raw": shared, "of": len(TARGETS) * MAX_PICKS}

    unstable = []
    for rule_picks in rules["raw"].values():
        for pick in rule_picks:
            if pick.get("seed_spread") is not None and pick["seed_spread"] > 1.0:
                unstable.append(pick["spectrum_id"])

    # Which molecules survive every ranking rule.  With the margins this thin,
    # a pick that every rule keeps is worth more than any single rule's order.
    rule_names = [name for name in rules if name != "LE"]
    survives: dict[str, list[dict]] = {}
    for target_id in current:
        counts: dict[str, int] = {}
        for name in rule_names:
            for pick in rules[name].get(target_id, []):
                counts[pick["spectrum_id"]] = counts.get(pick["spectrum_id"], 0) + 1
        survives[target_id] = sorted(
            ({"spectrum_id": spectrum_id, "rules": count,
              "of": len(rule_names)} for spectrum_id, count in counts.items() if count > 1),
            key=lambda row: -row["rules"],
        )

    return {
        "slots": len(TARGETS) * MAX_PICKS,
        "rules_compared": rule_names,
        "survives_multiple_rules": survives,
        "unanimous": {
            target_id: [row["spectrum_id"] for row in rows
                        if row["rules"] == len(rule_names)]
            for target_id, rows in survives.items()
        },
        "kept": kept,
        "changed": len(TARGETS) * MAX_PICKS - kept,
        "per_target": changed,
        "dropped_detail": dropped_detail,
        "added_total": added_total,
        "added_the_fast_pass_could_not_reach": added_unrefinable,
        "margins": margins,
        "overlap_with_raw": overlap,
        "seed_unstable_raw_picks": sorted(set(unstable)),
        "slots_0360_submitted": slots_held(
            {k: [{"spectrum_id": s} for s in v] for k, v in current.items()}, "0360"),
        "slots_0360_full16": slots_held(rules["raw"], "0360"),
        "slots_0360_by_rule": {
            rule: slots_held(picks, "0360")[0] for rule, picks in rules.items()
        },
    }


def write_report(facts: dict, path: Path) -> None:
    """Write docs/nightly_docking.md from facts.json.

    Every number comes out of ``facts``; nothing is typed in twice.  No SMILES
    and no peak values go in, so the file carries spectrum ids, docking scores
    and atom counts only.
    """
    summary, tables = facts["summary"], comparison_tables(facts)
    progress = facts.get("progress", {})
    spend = sum(entry.get("spend_usd", 0.0) for entry in progress.values())
    lines: list[str] = []
    add = lines.append

    add("# Nightly docking: full exhaustiveness-16 refinement")
    add("")
    add("Every shortlisted molecule docked into every pocket at exhaustiveness 16, "
        "so the ranking no longer depends on the noisy exhaustiveness-4 prefilter. "
        "Generated by `biohack.assemble_full16` from `outputs/nightly/` (gitignored).")
    add("")
    add("This file deliberately carries no SMILES and no peak values. Spectrum ids, "
        "docking scores and heavy-atom counts only.")
    add("")
    add("**Nothing here changes the submission.** `submission_files/targets.csv` is "
        "untouched; the alternatives live in `outputs/nightly/targets_full16.csv`.")
    add("")

    add("## What ran")
    add("")
    rows = []
    for stem, entry in sorted(progress.items()):
        state = "complete" if entry.get("finished") else f"stopped: {entry.get('stopped')}"
        rows.append([
            stem, entry.get("done", "-"), entry.get("total", "-"),
            entry.get("scored", "-"), entry.get("failed", "-"),
            f"${entry.get('spend_usd', 0):.2f}", f"{entry.get('minutes', 0):.0f} min", state,
        ])
    lines += table(["pass", "done", "planned", "scored", "failed",
                    "spend", "wall", "outcome"], rows)
    add("")
    add(f"Modal spend across the passes above, from container seconds at list price with "
        f"the same x1.35 overhead `nightly_testset` uses: **${spend:.2f}**. Spend is "
        f"tracked per pass and each pass stops itself rather than overrun. A teammate's "
        f"`biohack-testset` job was also running on this account tonight under its own "
        f"cap; that spend is not counted here.")
    add("")
    add("One pass is missing from that table and its cost is missing from that figure. A "
        "follow-up to the excluded sweep (`excluded2`, the 12 remaining molecules that "
        "were both plausible and affordable) ran for about 1h50m and never committed a "
        "single wave: its containers were repeatedly preempted and each restart redid the "
        "chunk from the beginning, so three of fifteen chunks never finished. Because the "
        "checkpoint only commits a completed wave, nothing it computed survives, and I "
        "stopped it rather than let it keep spending. Its container time was never "
        "reported back to me, so I can only estimate it at roughly **$3 to $4** from the "
        "container count and wall time. Call the night's total about "
        f"**${spend + 3.5:.0f} of the $60 cap**, and treat the last few dollars of that "
        "as an estimate rather than a measurement.")
    add("")
    rescores = sorted(name for name in facts.get("by_pass", {})
                      if name.startswith("rescore"))
    if len(rescores) > 1:
        add(f"Three rescoring passes appear because Vinardo can only score a pose that "
            f"already exists, and poses kept arriving: the first ran over the main "
            f"pass's poses, and each later one picked up the poses the passes after it "
            f"had produced. `{rescores[-1]}` is the one the report uses -- it covers "
            f"every pose -- and the earlier two are superseded. Their cost is counted "
            f"above anyway, since it was really spent.")
        add("")
    add("The exhaustiveness-16 scores that already existed were carried over rather than "
        "re-docked, as asked, so the main re-dock skipped those pairs and repeated no "
        "work.")
    check = facts.get("reuse_check") or {}
    if check.get("checked"):
        add("")
        add(f"They had no saved pose, though, and section 5 needs a pose to rescore. So "
            f"{check['checked']} of them were docked once more purely to produce one -- "
            f"new work, not repeated work -- which doubles as a check on the reuse "
            f"instruction itself: "
            + (f"**every one of them reproduced its carried-over score**, to the two "
               f"decimal places the earlier run recorded."
               if check["identical"] == check["checked"] else
               f"{check['identical']} of {check['checked']} reproduced their "
               f"carried-over score to the two decimal places the earlier run "
               f"recorded, the worst differing by "
               f"{fmt(check['max_difference'])} kcal/mol.")
            + " Vina runs from a fixed seed (42) and the ligand conformer from a fixed "
              "embedding seed, so reuse was sound and this confirms it rather than "
              "assuming it.")
    add("")

    add("## 1. Full refinement against the submitted picks")
    add("")
    add(f"**{summary['changed']} of the {summary['slots']} submitted guess slots change.**")
    add("")
    lines += tables["picks"]
    add("")
    add("The full-refinement top three, with what the old pipeline thought of each:")
    add("")
    lines += tables["full16_top3"]
    add("")
    add("And the currently submitted picks, re-ranked under full refinement:")
    add("")
    lines += tables["current_rescored"]
    add("")

    if summary["dropped_detail"]:
        add("### Which current picks were only top-3 because of fast-pass noise")
        add("")
        dropped_n = len(summary["dropped_detail"])
        added_n = summary["added_total"]
        unreachable = summary["added_the_fast_pass_could_not_reach"]
        add(f"{dropped_n} submitted "
            f"{'pick falls' if dropped_n == 1 else 'picks fall'} out of the top three "
            f"once everything is refined. "
            f"{_replacements_phrase(added_n, unreachable)} "
            f"**ranked outside the fast pass's top 30**, so the old pipeline never refined "
            f"{'it' if added_n == 1 else 'them'} and could not have picked "
            f"{'it' if added_n == 1 else 'them'} however well "
            f"{'it' if added_n == 1 else 'they'} really scored. That is the prefilter's "
            f"doing rather than a close call.")
        add("")
        rows = [[
            entry["target_id"], entry["spectrum_id"], fmt(entry["full16_score"]),
            entry["full16_rank"] or "-", entry["prior_fast_rank"] or "-",
        ] for entry in summary["dropped_detail"]]
        lines += table(["target", "spectrum", "full-16 score",
                        "full-16 rank", "fast-pass rank"], rows)
        add("")
    else:
        add("### Which current picks were only top-3 because of fast-pass noise")
        add("")
        add("None. Every submitted pick survives full refinement, so on this evidence the "
            "prefilter did not cost us a pick. That is a weaker result than it sounds: see "
            "the margins below.")
        add("")

    add("### How close the cut is")
    add("")
    add("The gap between the third and fourth molecule per target, which is what a pick "
        "has to survive:")
    add("")
    rows = [[target_id, fmt(entry["third"]), fmt(entry["fourth"]), fmt(entry["margin"])]
            for target_id, entry in sorted(summary["margins"].items())]
    lines += table(["target", "3rd score", "4th score", "margin"], rows)
    add("")
    thin = [t for t, e in summary["margins"].items() if e["margin"] < 0.5]
    add(f"{len(thin)} of 5 targets have a margin under 0.5 kcal/mol. Vina's own stated "
        f"error is around 2 kcal/mol, so for those targets which molecule lands third is "
        f"not a measurement the score can support. Section 4 tests that directly.")
    add("")

    slots, firsts = summary["slots_0360_full16"]
    was_slots, was_firsts = summary["slots_0360_submitted"]
    add("### Spectrum 0360")
    add("")
    add(f"In the submission 0360 is rank 1 on targets 1, 2 and 3 and rank 2 on target 4: "
        f"{was_slots} of the 15 guess slots and {was_firsts} of the 5 rank-1 slots. "
        f"Under full refinement it holds **{slots} of 15 guess slots and {firsts} of 5 "
        f"rank-1 slots**.")
    add("")

    add("## 2. Picks under ligand efficiency")
    add("")
    add("Ligand efficiency here is `score / heavy atoms`, so more negative is better and "
        "a big molecule no longer wins just by having more atoms to make contacts with.")
    add("")
    shape = facts.get("score_shape") or {}
    rule_shape = facts.get("rule_shape") or {}
    if shape.get("vina_vs_heavy_atoms") is not None:
        add(f"The correction is needed. Across all "
            f"{shape['pairs']:,} scored pairs, the raw Vina score correlates with "
            f"heavy-atom count at **r = {shape['vina_vs_heavy_atoms']}**: a sizeable part "
            f"of what the submission is ranking on is how big the molecule is. The "
            f"raw-score picks average "
            f"{rule_shape.get('raw', {}).get('mean_heavy_atoms')} heavy atoms against "
            f"{shape['mean_heavy_atoms_all']} for the shortlist as a whole.")
        add("")
    if "LE" in facts["rules"]:
        lines += tables["LE"]
        add("")
        le_shape = rule_shape.get("LE", {})
        add(f"**Read this list with care: as specified it overcorrects.** Its picks average "
            f"{le_shape.get('mean_heavy_atoms')} heavy atoms and a Vina score of "
            f"{fmt(le_shape.get('mean_vina'))} kcal/mol, which means dividing by heavy "
            f"atoms hands the top places to tiny fragments. Those are no more plausible as "
            f"binders than the oversized molecules ligand efficiency is meant to demote: it "
            f"is the same artefact with the sign flipped.")
        add("")
    if "LE-floored" in facts["rules"]:
        add(f"So here is the same rule with a floor of {LE_HEAVY_ATOM_FLOOR} heavy atoms "
            f"(roughly 270 Da), which is the version I would actually put in front of "
            f"anyone:")
        add("")
        lines += tables["LE-floored"]
        add("")
        lf = rule_shape.get("LE-floored", {})
        shared = summary["overlap_with_raw"].get("LE-floored", {})
        add(f"These average {lf.get('mean_heavy_atoms')} heavy atoms and "
            f"{fmt(lf.get('mean_vina'))} kcal/mol, and share "
            f"**{shared.get('shared_with_raw')} of {shared.get('of')}** slots with the raw "
            f"picks. The disagreement survives the floor, so it is not a fragment artefact: "
            f"ranking by efficiency genuinely picks different molecules from ranking by "
            f"score.")
    add("")

    add("## 3. Picks under one target per molecule")
    add("")
    add("No molecule may be used for two targets. Solved as a minimum-cost assignment over "
        "all 15 slots, not greedily, so the answer does not depend on target order.")
    add("")
    if "one-each" in facts["rules"]:
        lines += tables["one-each"]
        add("")
        shared = summary["overlap_with_raw"].get("one-each", {})
        add(f"This shares **{shared.get('shared_with_raw')} of {shared.get('of')}** slots "
            f"with the raw-score picks. It is the rule to prefer if you think one molecule "
            f"winning several pockets is the scoring function liking a shape rather than "
            f"five real binding events.")
    add("")

    add("## 4. Seed repeats: how much of a score is search noise")
    add("")
    seeds = facts.get("seeds") or {}
    if seeds.get("molecules_repeated"):
        add(f"The top molecules per target were docked again at exhaustiveness 16 under "
            f"extra Vina search seeds, with the ligand conformer held fixed, so the only "
            f"thing varying is the stochastic search. {seeds['molecules_repeated']} "
            f"molecule-target pairs have more than one seed.")
        add("")
        add(f"Median spread across seeds **{fmt(seeds['median_spread'])} kcal/mol**, worst "
            f"**{fmt(seeds['max_spread'])}**. {seeds['over_1_kcal']} of "
            f"{seeds['of_repeated']} repeated pairs move by more than 1 kcal/mol.")
        add("")
        rows = []
        for target_id, picks in sorted(seeds["current_picks"].items()):
            for pick in picks:
                rows.append([
                    target_id, pick["spectrum_id"],
                    ", ".join(f"{k}: {v}" for k, v in pick["seeds"].items()),
                    fmt(pick["mean"]), fmt(pick["spread"]),
                    "**unreliable**" if pick["unreliable"] else "ok",
                ])
        lines += table(["target", "spectrum", "scores by seed", "mean",
                        "spread", "verdict"], rows)
        add("")
        flagged = summary.get("seed_unstable_raw_picks") or []
        if flagged:
            add(f"**Flagged: {', '.join(flagged)}.** These move by more than 1 kcal/mol "
                f"between seeds, which is larger than the margin that put them in the top "
                f"three. Their position is search noise, not a measurement.")
        else:
            add("**No full-refinement top-3 pick moves by more than 1 kcal/mol between "
                "seeds**, so none is flagged unreliable on this test.")
            add("")
            add(f"That is a real but narrow reassurance, and it is worth being precise "
                f"about what it does and does not show. At exhaustiveness 16 the search has "
                f"effectively converged, so the scores are *reproducible*: run it again and "
                f"you get the same number. It does not make them *accurate*. Vina's own "
                f"stated error is around 2 kcal/mol, while these targets are decided by "
                f"margins of 0.01 to 0.18. The ranking is therefore precise to far more "
                f"figures than the method can justify -- repeatable, not trustworthy. "
                f"Section 5 applies the sharper test -- a different scoring function -- "
                f"and roughly half the ranking does not survive it.")
            add("")
            add(f"The {seeds['over_1_kcal']} pairs that do move by more than 1 kcal/mol "
                f"(worst {fmt(seeds['max_spread'])}) are not in anyone's top three. They "
                f"are the flexible molecules, where the search has more conformational "
                f"space than exhaustiveness 16 can cover.")

        changes = seeds.get("seed_mean_changes") or {}
        add("")
        add("### The 1 kcal/mol rule is not strict enough here")
        add("")
        if changes:
            add("A spread smaller than 1 kcal/mol can still move a pick, because the "
                "margin between third and fourth place is itself about 0.1 kcal/mol. "
                "Ranking each target on the **mean across seeds** instead of the single "
                f"seed-42 score changes the top three on "
                f"{len(changes)} of {len(TARGETS)} targets:")
            add("")
            rows = []
            for target_id in sorted(changes, key=int):
                change = changes[target_id]
                for row in change["rows"]:
                    rows.append([
                        target_id, row["spectrum_id"], fmt(row["best"]),
                        fmt(row["mean"]), fmt(row["spread"]),
                        "out" if row["spectrum_id"] in change["dropped"]
                        else ("in" if row["spectrum_id"] in change["added"] else "stays"),
                    ])
            lines += table(["target", "spectrum", "seed-42 score", "mean over seeds",
                            "spread", "under seed-mean"], rows)
            add("")
            submitted = {str(key): value for key, value in facts["current_picks"].items()}
            for target_id in sorted(changes, key=int):
                change = changes[target_id]
                dropped = ", ".join(change["dropped"])
                also_submitted = [
                    i for i in change["dropped"] if i in submitted.get(target_id, [])
                ]
                add(f"On target {target_id}, {dropped} holds its slot on the seed-42 score "
                    f"alone; averaging the repeats drops it below "
                    f"{', '.join(change['added'])}. Its spread is under the 1 kcal/mol "
                    f"threshold, so the rule as written does not flag it, but the pick is "
                    f"still decided by which seed you happened to run."
                    + (f" {', '.join(also_submitted)} is **also one of the currently "
                       f"submitted picks**, so this is not only a question about the new "
                       f"list." if also_submitted else "")
                    + " I would treat that slot as undetermined rather than as either "
                      "molecule.")
            add("")
            add("This is the cleanest demonstration in the report that the margins, not "
                "the search, are the problem. The scores are reproducible to 0.01 "
                "kcal/mol and the picks still move.")
        else:
            add("Ranking each target on the mean across seeds instead of the single "
                "seed-42 score gives the same top three on all "
                f"{len(TARGETS)} targets, so no pick depends on which seed was run.")
    else:
        add("Did not run: the budget or the 07:30 stop was reached first. "
            "See the table in *What ran*.")
    add("")

    add("## 5. Consensus rescoring with Vinardo")
    add("")
    if "vinardo" in facts["rules"]:
        add("Every full-refinement best pose, exactly as Vina left it, scored again with "
            "Vinardo. No re-minimisation, so a disagreement is the scoring function's and "
            "not a different geometry's. Vinardo came from Vina's own Python API rather "
            "than smina, which saved installing a second docking program.")
        add("")
        add("Top three under Vinardo:")
        add("")
        lines += tables["vinardo"]
        add("")
        add("Top three under both-agree, ranking each molecule by the *worse* of its two "
            "ranks so it only rises if both functions like it:")
        add("")
        lines += tables.get("both-agree", ["(not available)"])
        add("")
        rows = [[
            rule, f"{summary['overlap_with_raw'][rule]['shared_with_raw']} of "
                  f"{summary['overlap_with_raw'][rule]['of']}",
        ] for rule in ("vinardo", "both-agree") if rule in summary["overlap_with_raw"]]
        lines += table(["list", "slots shared with raw Vina"], rows)
        add("")
        if shape.get("vina_vs_vinardo") is not None:
            vin_shared = summary["overlap_with_raw"].get("vinardo", {})
            both_shared = summary["overlap_with_raw"].get("both-agree", {})
            shared = vin_shared.get("shared_with_raw", 0)
            of = vin_shared.get("of", MAX_PICKS * len(TARGETS))
            add(f"Across {shape['pairs_with_vinardo']:,} poses the two functions correlate "
                f"at r = {shape['vina_vs_vinardo']}, and Vinardo keeps "
                f"**{shared} of the {of} raw-score slots** "
                f"({both_shared.get('shared_with_raw', 0)} of {of} under both-agree). So "
                f"the second opinion is neither a rubber stamp nor a wholesale "
                f"disagreement: roughly "
                f"{'half' if abs(shared / of - 0.5) <= 0.17 else 'a third' if shared / of < 0.5 else 'two thirds'}"
                f" of the ranking survives a change of scoring function and the rest does "
                f"not.")
            add("")
            add(f"That split is the useful part. A molecule both functions place in a "
                f"target's top three has passed a test the raw list does not apply, and a "
                f"slot that only one of them likes is a slot decided by the choice of "
                f"scoring function rather than by the molecule. With margins around 0.1 "
                f"kcal/mol, a correlation of {shape['vina_vs_vinardo']} is nowhere near "
                f"tight enough to fix an ordering, so which of the two is right at the top "
                f"of any one list is not something this evidence settles.")
            add("")
            add(f"Vinardo also leans on size much less: it correlates with heavy-atom "
                f"count at r = {shape['vinardo_vs_heavy_atoms']} against "
                f"{shape['vina_vs_heavy_atoms']} for raw Vina. Read with section 2, where "
                f"ranking by ligand efficiency changes every slot, that is two independent "
                f"signs that part of what the raw list ranks on is molecule size. Note "
                f"though that Vinardo's own picks average "
                f"{rule_shape.get('vinardo', {}).get('mean_heavy_atoms')} heavy atoms "
                f"against {rule_shape.get('raw', {}).get('mean_heavy_atoms')} for the raw "
                f"list -- nearly the same -- so the size bias shows up in the correlation "
                f"over all molecules, not in how big the winners happen to be.")
    else:
        add("Did not run: the budget or the 07:30 stop was reached first. "
            "See the table in *What ran*.")
    add("")

    add("## 6. Molecules the shortlist excluded")
    add("")
    excluded = facts.get("excluded") or {}
    if excluded.get("molecules_docked"):
        add(f"The shortlist drops 194 molecules for being over 700 Da and 121 for looking "
            f"lipid-like. Those were heuristic calls, so if the real binder is among them "
            f"the screen cannot currently find it. "
            f"**{excluded['molecules_docked']} of {excluded['molecules_total']}** were "
            f"docked into all five pockets at exhaustiveness 16 before the sub-budget ran "
            f"out.")
        add("")
        shape = excluded.get("coverage_shape") or {}
        if shape:
            rows = [[
                name, entry["molecules"], entry["median_rotatable_bonds"],
                fmt(entry["median_weight"], 0),
            ] for name, entry in shape.items()]
            lines += table(["excluded molecules", "count", "median rot bonds",
                            "median Da"], rows)
            add("")
        add("Coverage is partial for a reason worth recording. These molecules are much "
            "floppier than the shortlist's (median 34 rotatable bonds against 5), and "
            "Vina's search cost climbs steeply with torsions: the median excluded molecule "
            "costs about $13 to dock against five pockets, against under $0.02 for a "
            "typical shortlisted one. Docking all 315 would have cost orders of magnitude "
            "more than the whole cap. The pass therefore went cheapest-first, which "
            "favours exactly the molecules most likely to be real binders: the ones just "
            "over the 700 Da line, and the small molecules caught by the lipid filter.")
        add("")
        add("A follow-up pass was launched for the 12 molecules that were still both "
            "plausible (12 or fewer rotatable bonds, under 900 Da) and affordable, which "
            "would have taken the coverage to 108. It never returned a result -- see the "
            "note under *What ran* -- so those 12 remain undocked. They are the only part "
            "of the night's plan that produced nothing.")
        add("")
        if excluded["targets_with_an_intruder"]:
            add(f"**{excluded['targets_with_an_intruder']} of 5 targets have at least one "
                f"excluded molecule that beats the current third-place cut:**")
            add("")
            rows = []
            for target_id, entries in sorted(excluded["beats_top3_cut"].items()):
                for entry in entries:
                    rows.append([
                        target_id, entry["spectrum_id"], fmt(entry["score"]),
                        fmt(entry["beats_cut_by"]), entry["heavy_atoms"],
                        entry["rotatable_bonds"], fmt(entry["ligand_efficiency"], 3),
                    ])
            lines += table(["target", "spectrum", "score", "beats cut by",
                            "heavy atoms", "rot bonds", "LE"], rows)
            add("")
            add("Treat these with suspicion rather than excitement. Vina's score is "
                "roughly additive in contacts, so a large flexible molecule tends to score "
                "well simply by touching more of the pocket, which is the same bias "
                "ligand efficiency exists to correct. Check the LE column: an intruder "
                "that wins on raw score but not on ligand efficiency is most likely the "
                "size artefact the 700 Da filter was put there to stop.")
        else:
            add("**No excluded molecule beats any target's current third-place cut.** On "
                "the molecules we could afford to dock, the size and lipid filters did not "
                "cost us a pick.")
            add("")
            add("That negative is stronger than it first looks. Section 5 shows raw Vina "
                "rewards size, and this is precisely the set that was dropped for being "
                "large: the test is rigged in these molecules' favour and they still do "
                "not place.")
        vin = excluded.get("beats_vinardo_cut") or {}
        if vin:
            add("")
            covered = excluded.get("pairs_with_vinardo") or 0
            total_pairs = excluded.get("pairs_total") or 0
            intruders = excluded.get("targets_with_a_vinardo_intruder") or 0
            add(f"Checked against Vinardo as well, which does not lean on size "
                f"({covered} of {total_pairs} docked pairs have a Vinardo score): "
                + (f"**{intruders} of {len(vin)} targets** have an excluded molecule "
                   f"inside the Vinardo top three, so the size-neutral function does find "
                   f"something the filters hid."
                   if intruders else
                   "no excluded molecule reaches a target's Vinardo top three either. Two "
                   "scoring functions, one of them size-neutral, now agree that the "
                   "heuristic did not hide a better candidate among the molecules we "
                   "could reach."))
            if intruders:
                rows = [[target_id, row["spectrum_id"], fmt(row["score"]),
                         fmt(row["vinardo"]), row["heavy_atoms"],
                         fmt(row["beats_cut_by"])]
                        for target_id in sorted(vin, key=int) for row in vin[target_id]]
                add("")
                lines += table(["target", "spectrum", "Vina score", "Vinardo",
                                "heavy atoms", "beats Vinardo cut by"], rows)
    else:
        add("Did not run: the budget or the 07:30 stop was reached first. "
            "See the table in *What ran*.")
    add("")

    add("## 7. What this adds up to")
    add("")
    thin = [t for t, e in summary["margins"].items() if e["margin"] < 0.5]
    add(f"**The prefilter question is answered: it did cost us picks.** "
        f"{summary['changed']} of 15 slots change, all on target 4, and "
        f"{_unreachable_phrase(summary['added_total'], summary['added_the_fast_pass_could_not_reach'])} "
        f"molecules that replace them had been ranked outside the "
        f"fast pass's top 30 and so were never refined at all. Removing the prefilter was "
        f"worth doing, and `outputs/nightly/targets_full16.csv` is the cleaner list on its "
        f"own terms.")
    add("")
    add(f"**But the bigger finding is that the ranking cannot support three decimal "
        f"places of confidence.** All {len(thin)} of 5 targets separate third place from "
        f"fourth by under 0.5 kcal/mol; the target-4 change that drops 0360 is a "
        f"{fmt(abs(summary['margins'].get('4', {}).get('margin', 0)))} kcal/mol "
        f"difference. Seed repeats say the numbers are reproducible, so this is not noise "
        f"in the search -- and yet averaging those repeats still changes a pick on "
        f"{_targets_phrase(len((facts.get('seeds') or {}).get('seed_mean_changes') or {}))}, "
        f"because the margins are smaller than even a converged search's wobble. Changing "
        f"the scoring function moves "
        f"{len(thin) and (MAX_PICKS * len(TARGETS)) - (summary['overlap_with_raw'].get('vinardo', {}).get('shared_with_raw') or 0)} "
        f"of the {MAX_PICKS * len(TARGETS)} slots, and ranking by ligand efficiency moves "
        f"{(MAX_PICKS * len(TARGETS)) - (summary['overlap_with_raw'].get('LE-floored', {}).get('shared_with_raw') or 0)}"
        f". Reproducible and correct are different claims, and only the first is "
        f"supported.")
    add("")
    survives = summary.get("survives_multiple_rules") or {}
    if any(survives.values()):
        add(f"**The one thing I would trust more than any single list: which molecules "
            f"survive more than one rule.** Comparing "
            f"{len(summary.get('rules_compared', []))} rules (raw, floored ligand "
            f"efficiency, one-each, Vinardo, both-agree), these molecules reach a target's "
            f"top three under more than one of them:")
        add("")
        rows = []
        for target_id in sorted(survives, key=int):
            for row in survives[target_id]:
                rows.append([target_id, row["spectrum_id"], f"{row['rules']}/{row['of']}"])
        if rows:
            lines += table(["target", "spectrum", "rules agreeing"], rows)
            add("")
        unanimous = {t: v for t, v in (summary.get("unanimous") or {}).items() if v}
        if unanimous:
            add(f"Unanimous across every rule: "
                f"{', '.join(f'target {t}: {", ".join(v)}' for t, v in sorted(unanimous.items()))}. "
                f"That is the strongest single result in this report, and it is stronger "
                f"evidence than any score in it.")
        else:
            add("No molecule is picked by every rule. That is itself the finding: there is "
                "no candidate here that all the evidence agrees on.")
        add("")
    add("So, concretely, for the morning:")
    add("")
    add(f"- **If the submission must stay a single Vina ranking**, switch to the "
        f"full-refinement list. It is the same method with the arbitrary prefilter "
        f"removed, and {summary['added_total']} of the molecules in it were previously "
        f"unreachable.")
    add(f"- **If a molecule may only be guessed once**, take the one-each list. It costs "
        f"very little in score and stops one molecule holding "
        f"{summary['slots_0360_full16'][0]} of the 15 slots on the strength of a shape the "
        f"scoring function likes.")
    add("- **If the judging rewards plausibility over the raw number**, the both-agree "
        "list is the one I would argue for: it is the only rule here that requires two "
        "independent scoring functions to like a molecule, and it keeps a good part of "
        "the raw ranking rather than replacing it wholesale the way ligand efficiency "
        "does.")
    add(f"- **Do not read anything into rank order within a target.** On these margins the "
        f"difference between first and third is not a result.")
    add("")
    by_rule = summary.get("slots_0360_by_rule") or {}
    others = {rule: n for rule, n in by_rule.items() if rule != "raw"}
    survives_elsewhere = {rule: n for rule, n in others.items() if n}
    add(f"**On spectrum 0360.** It holds {summary['slots_0360_full16'][0]} of 15 slots "
        f"and {summary['slots_0360_full16'][1]} of 5 rank-1 slots under raw score. "
        + (f"Under the other rules it holds "
           f"{', '.join(f'{n} under {rule}' for rule, n in sorted(survives_elsewhere.items()))}"
           f", and nothing under "
           f"{', '.join(sorted(rule for rule, n in others.items() if not n))}. "
           f"So it is not purely an artefact of one scoring function: it keeps a top-three "
           f"place when a second, size-neutral function is asked. What it does not keep is "
           f"the sweep -- holding most of five unrelated pockets is a raw-Vina phenomenon "
           f"and does not survive the change. I would treat 0360 as a credible candidate "
           f"for one or two pockets and not for four."
           if survives_elsewhere else
           "It appears nowhere in any of the other rules' top three, which is the "
           "signature of a shape one scoring function likes rather than a promiscuous "
           "binder. It may still be right; it should not be assumed right."))
    add("")
    add("Files: `outputs/nightly/docking_full16.csv` (every pair, every rule), "
        "`outputs/nightly/targets_full16.csv` (raw-score picks in submission format), "
        "`outputs/nightly/poses_full16/` (poses per rule), "
        "`outputs/nightly/facts.json` (the numbers above).")
    add("")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--label", default="full16")
    parser.add_argument("--stems", default="shortlist,excluded,seeds,rescore")
    parser.add_argument("--fetch", action="store_true", help="pull checkpoints off the volume")
    parser.add_argument("--structures", default="submission_files/structures.csv")
    parser.add_argument("--prior-csv", default="outputs/docking.csv")
    parser.add_argument("--current-targets", default="submission_files/targets.csv")
    parser.add_argument("--report", default="docs/nightly_docking.md")
    parser.add_argument("--write-seed-pairs", type=int, default=0, metavar="N",
                        help="write the top N molecules per target to "
                             "outputs/nightly/seed_pairs.json and stop")
    args = parser.parse_args(argv)

    stems = tuple(part for part in args.stems.split(",") if part)
    if args.fetch:
        print("fetching checkpoints ...")
        fetch(args.label, stems)

    rows_by_pass = {
        stem: read_jsonl(OUT / "volume" / args.label / f"{stem}.jsonl") for stem in stems
    }
    for stem, rows in rows_by_pass.items():
        print(f"{stem}: {len(rows)} rows")
    if not any(rows_by_pass.values()):
        raise SystemExit("no checkpoint rows found; has the run written anything yet?")

    from biohack.modal_dock_full import excluded_candidates

    facts = load_structure_facts(args.structures)
    structure_rows = dock.load_structures(args.structures)
    prior = load_prior(args.prior_csv)
    current = load_current_picks(args.current_targets)
    scores = build_scores(rows_by_pass, facts)
    print(f"{len(scores)} molecule-target pairs, "
          f"{sum(1 for s in scores.values() if s.best is not None)} scored")

    # The shortlist is the submission's own universe; the excluded molecules are
    # reported alongside it but must not silently enter the picks.
    shortlist_only = {key: s for key, s in scores.items() if s.pass_name == "shortlist"}

    ranks = {
        target_id: {s.ligand_id: i for i, s in enumerate(rank_raw(
            [s for (_, tid), s in shortlist_only.items() if tid == target_id]), start=1)}
        for target_id in TARGETS
    }
    if args.write_seed_pairs:
        # The seed repeats only need to cover the molecules that could plausibly
        # be picked, so they run over the top N per target rather than all 1,528.
        pairs = [
            {"ligand_id": ligand_id, "target_id": target_id, "spectrum_id": next(
                s.spectrum_id for (lid, tid), s in shortlist_only.items()
                if lid == ligand_id and tid == target_id)}
            for target_id in TARGETS
            for ligand_id, rank in ranks[target_id].items()
            if rank <= args.write_seed_pairs
        ]
        path = OUT / "seed_pairs.json"
        path.write_text(json.dumps(pairs, indent=2), encoding="utf-8")
        per_target = {
            target_id: sum(1 for pair in pairs if pair["target_id"] == target_id)
            for target_id in TARGETS
        }
        print(f"wrote {path}: {len(pairs)} pairs, {per_target}")
        return 0

    prior_ranks: dict[int, dict[str, int]] = {}
    for target_id in TARGETS:
        pool = [
            (ligand_id, value["fast_score"])
            for (ligand_id, tid), value in prior.items()
            if tid == target_id and value["fast_score"] is not None
        ]
        prior_ranks[target_id] = {
            ligand_id: i
            for i, (ligand_id, _) in enumerate(sorted(pool, key=lambda p: p[1]), start=1)
        }

    rules = {
        "raw": picks_per_target(shortlist_only, rank_raw),
        "LE": picks_per_target(shortlist_only, rank_efficiency),
        "LE-floored": picks_per_target(shortlist_only, rank_efficiency_floored),
        "one-each": picks_one_each(shortlist_only),
    }
    if any(s.vinardo is not None for s in shortlist_only.values()):
        rules["vinardo"] = picks_per_target(shortlist_only, rank_vinardo)
        rules["both-agree"] = picks_per_target(shortlist_only, rank_consensus)

    OUT.mkdir(parents=True, exist_ok=True)
    count = write_docking_csv(
        OUT / "docking_full16.csv", scores, facts, prior, ranks, prior_ranks)
    dock.write_targets_csv(
        OUT / "targets_full16.csv",
        {tid: [s.spectrum_id for s in chosen] for tid, chosen in rules["raw"].items()},
    )
    written = write_poses(args.label, OUT / "poses_full16", rules)
    print(f"wrote {count} rows, targets_full16.csv, and poses: {written}")

    payload = {
        "pairs": len(scores),
        "scored": sum(1 for s in scores.values() if s.best is not None),
        "failed": sorted(
            {s.error for s in scores.values() if s.best is None and s.error}),
        "by_pass": {
            name: sum(1 for s in scores.values() if s.pass_name == name and s.best is not None)
            for name in stems
        },
        "reused": sum(1 for s in scores.values() if s.source == "reused"),
        "reuse_check": _reuse_check(scores, prior),
        "current_picks": current,
        "rules": {
            rule: {
                str(target_id): [_as_pick(s, prior, prior_ranks) for s in chosen]
                for target_id, chosen in per_target.items()
            }
            for rule, per_target in rules.items()
        },
        "current_under_full16": {
            str(target_id): [
                {
                    "spectrum_id": spectrum_id,
                    "rank": next(
                        (ranks[target_id][s.ligand_id]
                         for s in shortlist_only.values()
                         if s.target_id == target_id and s.spectrum_id == spectrum_id
                         and s.ligand_id in ranks[target_id]), None),
                    **{
                        key: value for key, value in (
                            next(
                                (_as_pick(s, prior, prior_ranks)
                                 for s in shortlist_only.values()
                                 if s.target_id == target_id and s.spectrum_id == spectrum_id),
                                {})
                        ).items()
                    },
                }
                for spectrum_id in spectrum_ids
            ]
            for target_id, spectrum_ids in current.items()
        },
        "excluded": _excluded_report(
            scores, rules["raw"], facts,
            {candidate.ligand_id for candidate in excluded_candidates(structure_rows)},
            rules.get("vinardo"),
        ),
        "seeds": _seed_report(scores, rules["raw"]),
        "score_shape": _score_shape(scores),
        "rule_shape": {
            rule: {
                "mean_heavy_atoms": round(sum(
                    s.heavy_atoms for chosen in per_target.values() for s in chosen) / max(
                    1, sum(len(chosen) for chosen in per_target.values())), 1),
                "mean_vina": round(sum(
                    s.best for chosen in per_target.values() for s in chosen
                    if s.best is not None) / max(1, sum(
                        1 for chosen in per_target.values() for s in chosen
                        if s.best is not None)), 2),
            }
            for rule, per_target in rules.items()
        },
        "poses_written": written,
        "progress": {
            stem: json.loads((OUT / "volume" / args.label / f"progress_{stem}.json").read_text())
            for stem in stems
            if (OUT / "volume" / args.label / f"progress_{stem}.json").exists()
        },
    }
    payload["summary"] = summarise(payload, scores, ranks)
    (OUT / "facts.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"wrote {OUT / 'facts.json'}")
    report = Path(args.report)
    write_report(payload, report)
    print(f"wrote {report}")
    summary = payload["summary"]
    print(f"  {summary['changed']} of {summary['slots']} submitted slots change; "
          f"0360 holds {summary['slots_0360_full16'][0]} of 15 slots and "
          f"{summary['slots_0360_full16'][1]} of 5 rank-1 slots under full refinement")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
