"""Overnight labelled test set for Library 1, Library 2 and the merge threshold.

    uv run python -m biohack.nightly_testset --stop-building 06:30 --stop 07:30 --budget 25

Test spectra are library spectra degraded the way outputs/samples/library1_test was made
(calibrated against those 100 files): peaks under 2% dropped, the three tallest peaks keep
exact m/z (4 dp), the rest get N(0, 0.05) noise and are rounded to 2 dp, intensities rounded
to 2 dp, IONMODE always printed, PEPMASS (exact, 4 dp) kept on ~70%.

Every batch adds 2,000 Library 1 spectra and 2,000 Library 2 spectra, no molecule used twice
all night. Library 1 is searched three ways in one pass (see modal_testset.scan); Library 2
runs biohack.library2.run_csv in groups of 100 L2 + 100 L1 spectra, each group with its own
candidate list: the 100 true molecules, up to 3 same-mass decoys each (within 10 ppm), and
random others to about 8 candidates per true molecule, ids shuffled.

Everything it writes goes under outputs/nightly_testset/ (gitignored) except the report,
docs/nightly_testset.md, which holds counts and percentages only.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import math
import pickle
import random
import sys
import time
import traceback
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

import numpy as np

from biohack.library import LIBRARY_PATH, read_mgf

OUT = Path("outputs/nightly_testset")
PREP = Path("outputs/nightly_testset/prep.pkl")
REPORT = Path("docs/nightly_testset.md")
LIB_CACHE = Path("cache/library_fast.pkl")
REAL_CANDIDATES = Path("data/candidates/candidates.csv")
REAL_L1 = Path("outputs/ids_library1.csv")       # read only, for the mix estimate

SEED = 20261129
BATCH = 2000
GROUP = 100
DECOYS_PER_TRUE = 3
CANDIDATES_PER_TRUE = 8
PPM = 10.0
NOISE_SD = 0.05
KEEP_PEPMASS = 0.70
MIN_REL = 0.02
THRESHOLDS = (0.5, 0.6, 0.7, 0.8, 0.9)

# Modal list prices (USD per second): CPU per core, memory per GiB.
CPU_RATE, MEM_RATE = 0.0000131, 0.00000222
OVERHEAD = 1.10           # container start and image pull before the timed part
N_WORKERS = 2             # fat containers per batch (the workspace container cap is shared)
MAX_IN_FLIGHT = 3         # batches running at once, so one slow spectrum does not idle the rest
L2_GROUP_SECONDS = 15.0
SOLO_SECONDS = 120.0      # a search estimated longer than this gets its own 1-CPU container   # measured: ~9 s for 200 panels x 800 candidates


def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


# --------------------------------------------------------------------------- prep

def prepare() -> dict:
    """Map library.mgf onto the cache order, and index molecules and decoy masses."""
    if PREP.exists():
        return pickle.loads(PREP.read_bytes())
    from biohack import library2

    log("prep: reading library.mgf")
    raw = []
    for s in read_mgf(LIBRARY_PATH):        # the filter and order of match.load_library
        p = s.precursor_mz
        if p is None or len(s.mz) == 0 or s.intensity.max() <= 0:
            continue
        raw.append((p, s))
    raw.sort(key=lambda r: r[0])
    lib = pickle.loads(LIB_CACHE.read_bytes())
    if len(lib) != len(raw):
        raise SystemExit(f"cache has {len(lib)} spectra, mgf gives {len(raw)}")
    for (p, s), rec in zip(raw, lib):
        if p != rec[0] or len(s.mz) != len(rec[5]) or s.meta.get("INCHIKEY", "")[:14] != rec[3]:
            raise SystemExit("library cache order does not match library.mgf")
    log(f"prep: {len(lib)} spectra, cache order verified")

    spectra = []
    by_ik = defaultdict(list)
    for i, (p, s) in enumerate(raw):
        ik = s.meta.get("INCHIKEY", "")[:14]
        mode = s.meta.get("IONMODE", "").lower()
        spectra.append({"precursor": p, "ik": ik, "ionmode": mode,
                        "smiles": s.meta.get("SMILES", ""),
                        "mz": s.mz.astype(np.float64), "intensity": s.intensity.astype(np.float64)})
        if ik and mode in ("positive", "negative"):
            by_ik[ik].append(i)

    log(f"prep: parsing {len(by_ik)} library molecules + real candidates for decoys")
    pool = {}      # rdkit inchikey14 -> (smiles, exact mass, library inchikey14 or "")
    lib_parse = {}  # library inchikey14 -> rdkit-parsed Candidate fields
    for ik, idxs in by_ik.items():
        smiles = next((spectra[i]["smiles"] for i in idxs if spectra[i]["smiles"]), "")
        try:
            c = library2.parse_candidate("x", smiles)
        except ValueError:
            continue
        lib_parse[ik] = (smiles, c.exact_mass, c.inchikey14)
        pool.setdefault(c.inchikey14, (smiles, c.exact_mass, ik))
    with REAL_CANDIDATES.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            try:
                c = library2.parse_candidate(row["candidate_id"], row["smiles"])
            except ValueError:
                continue
            pool.setdefault(c.inchikey14, (row["smiles"], c.exact_mass, ""))
    pool_items = sorted(pool.items(), key=lambda kv: kv[1][1])
    prep = {
        "spectra": spectra, "by_ik": dict(by_ik), "lib_parse": lib_parse,
        "pool_keys": [k for k, _ in pool_items], "pool_smiles": [v[0] for _, v in pool_items],
        "pool_mass": [v[1] for _, v in pool_items], "pool_libik": [v[2] for _, v in pool_items],
    }
    PREP.parent.mkdir(parents=True, exist_ok=True)
    PREP.write_bytes(pickle.dumps(prep))
    log(f"prep: {len(lib_parse)} parseable library molecules, decoy pool {len(pool_items)}")
    return prep


# --------------------------------------------------------------------------- degrade

def degrade(spec: dict, rng: random.Random) -> tuple[list[list[float]], bool]:
    rel = spec["intensity"] / spec["intensity"].max()
    keep = rel >= MIN_REL
    mz, rel = spec["mz"][keep], rel[keep]
    top = set(np.argsort(-rel, kind="stable")[:3].tolist())
    peaks = []
    for j, (m, r) in enumerate(zip(mz, rel)):
        if j in top:
            m_out = round(float(m), 4)
        else:
            m_out = round(float(m) + rng.gauss(0.0, NOISE_SD), 2)
        peaks.append([m_out, round(float(r), 2)])
    peaks.sort(key=lambda p: p[0])
    return peaks, rng.random() < KEEP_PEPMASS


def make_image(sid: str, spec: dict, rng: random.Random) -> tuple[dict, bool]:
    peaks, keep_pm = degrade(spec, rng)
    header = {"IONMODE": spec["ionmode"]}
    if keep_pm:
        header["PEPMASS"] = round(float(spec["precursor"]), 4)
    panel = {"spectrum_id": sid, "peaks": peaks, "header": header,
             "plot_box_px": None, "peak_px": [], "notes": "synthetic test spectrum"}
    return {"image": f"{sid}.png", "panels": [panel]}, keep_pm


# --------------------------------------------------------------------------- batch build

class Sampler:
    """Random library spectra, one per molecule, never reusing a molecule all night."""

    def __init__(self, prep: dict, state: dict):
        self.prep = prep
        rng = random.Random(SEED)
        order = [i for idxs in prep["by_ik"].values() for i in idxs]
        order.sort()
        rng.shuffle(order)
        self.order = order
        self.pos = state.get("pos", 0)
        self.used = set(state.get("used", []))

    def take(self, n: int, need_parse: bool) -> list[int]:
        out = []
        spectra, lib_parse = self.prep["spectra"], self.prep["lib_parse"]
        while len(out) < n and self.pos < len(self.order):
            i = self.order[self.pos]
            self.pos += 1
            ik = spectra[i]["ik"]
            if ik in self.used or (need_parse and ik not in lib_parse):
                if ik not in self.used:      # skipped for L2 only; give it back to L1 later
                    self.order.append(i)
                continue
            self.used.add(ik)
            out.append(i)
        return out

    def state(self) -> dict:
        return {"pos": self.pos, "used": sorted(self.used), "order_len": len(self.order)}


def build_batch(b: int, prep: dict, sampler: Sampler) -> dict:
    rng = random.Random(SEED * 1000 + b)
    spectra = prep["spectra"]
    l1_idx = sampler.take(BATCH, need_parse=False)
    l2_idx = sampler.take(BATCH, need_parse=True)
    if len(l1_idx) < BATCH or len(l2_idx) < BATCH:
        raise RuntimeError("library exhausted")

    folder = OUT / f"batch_{b:02d}"
    truth, items, images = {}, [], {}
    for kind, idxs, letter in (("L1", l1_idx, "A"), ("L2", l2_idx, "B")):
        for n, i in enumerate(idxs, 1):
            sid = f"{letter}{b:02d}{n:04d}"
            image, keep_pm = make_image(sid, spectra[i], rng)
            images[sid] = image
            truth[sid] = {"set": kind, "source_index": i, "true_ik": spectra[i]["ik"],
                          "has_pepmass": keep_pm}
            panel = image["panels"][0]
            items.append({"spectrum_id": sid, "source_index": i, "true_ik": spectra[i]["ik"],
                          "precursor": panel["header"].get("PEPMASS"),
                          "ionmode": panel["header"]["IONMODE"],
                          "mz": [p[0] for p in panel["peaks"]],
                          "intensity": [p[1] for p in panel["peaks"]]})

    # Library 2 groups: 100 true L2 molecules + their decoys + random others, and 100 L1 spectra.
    masses, keys = prep["pool_mass"], prep["pool_keys"]
    test_rdkit = {prep["lib_parse"][spectra[i]["ik"]][2] for i in l2_idx}
    excluded_lib = sampler.used
    groups = []
    decoy_counts = []
    l1_sids = [f"A{b:02d}{n:04d}" for n in range(1, BATCH + 1)]
    l2_sids = [f"B{b:02d}{n:04d}" for n in range(1, BATCH + 1)]
    for g in range(BATCH // GROUP):
        chosen = {}        # rdkit ik -> smiles
        true_cid_key = {}
        for sid in l2_sids[g * GROUP:(g + 1) * GROUP]:
            i = truth[sid]["source_index"]
            smiles, mass, rk = prep["lib_parse"][spectra[i]["ik"]]
            chosen[rk] = smiles
            true_cid_key[sid] = rk
            lo = bisect_left(masses, mass * (1 - PPM / 1e6))
            hi = bisect_right(masses, mass * (1 + PPM / 1e6))
            options = [j for j in range(lo, hi)
                       if keys[j] not in test_rdkit and keys[j] not in chosen
                       and (not prep["pool_libik"][j] or prep["pool_libik"][j] not in excluded_lib)]
            picks = rng.sample(options, min(DECOYS_PER_TRUE, len(options)))
            decoy_counts.append(len(picks))
            for j in picks:
                chosen[keys[j]] = prep["pool_smiles"][j]
        target = GROUP * CANDIDATES_PER_TRUE
        while len(chosen) < target:
            j = rng.randrange(len(keys))
            if keys[j] in chosen or keys[j] in test_rdkit:
                continue
            if prep["pool_libik"][j] and prep["pool_libik"][j] in excluded_lib:
                continue
            chosen[keys[j]] = prep["pool_smiles"][j]
        order = list(chosen)
        rng.shuffle(order)
        cid = {k: f"C{b:02d}{g:02d}{n:04d}" for n, k in enumerate(order, 1)}
        for sid, rk in true_cid_key.items():
            truth[sid]["true_cid"] = cid[rk]
        group_sids = l2_sids[g * GROUP:(g + 1) * GROUP] + l1_sids[g * GROUP:(g + 1) * GROUP]
        groups.append({"group": f"{b:02d}{g:02d}",
                       "candidates": [(cid[k], chosen[k]) for k in order],
                       "images": [images[s] for s in group_sids]})

    folder.mkdir(parents=True, exist_ok=True)
    (folder / "truth.json").write_text(json.dumps(truth))
    with (folder / "groups.json").open("w") as stream:
        json.dump(groups, stream)
    return {"items": items, "groups": groups, "truth": truth, "decoys": decoy_counts}


def item_cost(item: dict) -> float:
    """Seconds, roughly: a no-precursor search scales with the query's peak count."""
    return 1.0 + 0.11 * len(item["mz"]) if item["precursor"] is None else 0.01


def chunk_items(items: list[dict], target: float = 30.0) -> list[list[dict]]:
    """Pack searches into chunks of about `target` seconds; heavy ones go alone."""
    chunks, current, load = [], [], 0.0
    for it in sorted(items, key=item_cost, reverse=True):
        c = item_cost(it)
        if current and load + c > target:
            chunks.append(current)
            current, load = [], 0.0
        current.append(it)
        load += c
    if current:
        chunks.append(current)
    return chunks


def plan_containers(built: dict, n_workers: int) -> list[tuple[str, list[dict]]]:
    """Very slow searches each get a small container; the rest are packed, longest first,
    into the least loaded fat container (LPT)."""
    tasks = [{"kind": "l2", "group": g, "cost": L2_GROUP_SECONDS} for g in built["groups"]]
    solo = []
    for chunk in chunk_items(built["items"]):
        cost = sum(map(item_cost, chunk))
        if cost > SOLO_SECONDS:
            solo.append(("solo", [{"kind": "l1", "items": chunk}]))
        else:
            tasks.append({"kind": "l1", "items": chunk, "cost": cost})
    tasks.sort(key=lambda t: -t["cost"])
    bins = [[0.0, []] for _ in range(n_workers)]
    for t in tasks:
        target = min(bins, key=lambda bin_: bin_[0])
        target[0] += t["cost"]
        target[1].append({k: v for k, v in t.items() if k != "cost"})
    return [("fat", tasks_) for _, tasks_ in bins if tasks_] + solo


def finish_batch(b: int, built: dict, outs: list[dict], seconds: float) -> dict:
    """Write one finished batch's search results and its meta.json (which marks it done)."""
    folder = OUT / f"batch_{b:02d}"
    l1_rows, l2_rows, cost = [], [], 0.0
    rejected, l2_seconds, walls = 0, [], []
    for out in outs:
        walls.append(round(out["wall"]))
        cost += out["wall"] * (out["cpu"] * CPU_RATE + out["mem_gib"] * MEM_RATE) * OVERHEAD
        for result in out["results"]:
            if result["kind"] == "l1":
                l1_rows += result["rows"]
            else:
                l2_rows += result["rows"]
                rejected += result["rejected"]
                l2_seconds.append(round(result["seconds"]))
    if len(l1_rows) != len(built["items"]) or len(l2_rows) != 2 * BATCH:
        raise RuntimeError(f"incomplete batch: {len(l1_rows)} L1 rows, {len(l2_rows)} L2 rows")
    write_rows(folder / "library1_search.csv", l1_rows)
    write_rows(folder / "library2_search.csv", l2_rows)
    meta = {"batch": b, "seconds": seconds, "cost_estimate": cost,
            "l1_rows": len(l1_rows), "l2_rows": len(l2_rows), "rejected_candidates": rejected,
            "l2_group_seconds": l2_seconds, "container_walls": walls,
            "decoys": built["decoys"], "finished": dt.datetime.now().isoformat()}
    (folder / "meta.json").write_text(json.dumps(meta))
    return meta


class InFlight:
    """One batch running on Modal: a few fat containers, each a list of tasks."""

    def __init__(self, b: int, built: dict, fns: dict):
        self.b, self.built, self.fns = b, built, fns
        self.plans = plan_containers(built, N_WORKERS)
        self.started = time.monotonic()
        self.attempts = [1] * len(self.plans)
        self.outs: list[dict | None] = [None] * len(self.plans)
        self.calls = [self._spawn(k) for k in range(len(self.plans))]

    def _spawn(self, k: int):
        kind, tasks = self.plans[k]
        return self.fns[kind].spawn(tasks)

    def poll(self) -> bool:
        for k, call in enumerate(self.calls):
            if self.outs[k] is not None:
                continue
            try:
                self.outs[k] = call.get(timeout=0)
            except TimeoutError:
                continue
            except Exception as error:   # a lost container: run its share again, once
                if self.attempts[k] >= 2:
                    raise
                log(f"batch {self.b}: container {k} failed ({error!r}); respawning")
                self.attempts[k] += 1
                self.calls[k] = self._spawn(k)
        return all(o is not None for o in self.outs)

    def respawn_all(self, fns: dict) -> None:
        self.fns = fns
        self.calls = [None if self.outs[k] is not None else self._spawn(k)
                      for k in range(len(self.plans))]

    def cancel(self) -> None:
        for k, call in enumerate(self.calls):
            if self.outs[k] is None and call is not None:
                try:
                    call.cancel()
                except Exception:
                    pass


def write_rows(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)


# --------------------------------------------------------------------------- measuring

def load_results() -> tuple[list[dict], list[dict]]:
    """One record per test spectrum from every finished batch."""
    records, metas = [], []
    for folder in sorted(OUT.glob("batch_*")):
        if not (folder / "meta.json").exists():
            continue
        metas.append(json.loads((folder / "meta.json").read_text()))
        decoys = metas[-1].get("decoys", [])
        truth = json.loads((folder / "truth.json").read_text())
        with (folder / "library1_search.csv").open(newline="") as s:
            l1 = {r["spectrum_id"]: r for r in csv.DictReader(s)}
        with (folder / "library2_search.csv").open(newline="") as s:
            l2 = {r["spectrum_id"]: r for r in csv.DictReader(s)}
        for sid, t in truth.items():
            r1, r2 = l1.get(sid), l2.get(sid, {})
            if r1 is None:
                continue
            rec = {"sid": sid, **t}
            for cond in ("full", "loso", "lmo"):
                rec[f"{cond}_ok"] = r1[f"{cond}_ik"] == t["true_ik"]
                rec[f"{cond}_score"] = float(r1[f"{cond}_score"]) if r1[f"{cond}_score"] else None
            rec["l2_called"] = bool(r2.get("candidate_id"))
            rec["l2_ok"] = bool(t.get("true_cid")) and r2.get("candidate_id") == t.get("true_cid")
            rec["n_window"] = r2.get("n_candidates_in_mass_window", "")
            if t["set"] == "L2" and len(decoys) >= int(sid[3:]):
                rec["n_decoys"] = decoys[int(sid[3:]) - 1]     # build order is B<bb>0001...
            records.append(rec)
    return records, metas


def merged_ok(rec: dict, threshold: float, l1_cond: str) -> bool:
    """biohack.__main__.choose_structure: Library 1 if confident, else Library 2, else guess."""
    score = rec[f"{l1_cond}_score"]
    if score is not None and score >= threshold:
        return rec[f"{l1_cond}_ok"]
    if rec["l2_called"]:
        return rec["l2_ok"]
    return rec[f"{l1_cond}_ok"] if score is not None else False


def l1_condition(rec: dict, honest: str) -> str:
    """Which Library 1 search a spectrum gets: L2 molecules never have a library spectrum."""
    return "lmo" if rec["set"] == "L2" else honest


def wilson(k: int, n: int) -> str:
    if n == 0:
        return "n/a"
    p, z = k / n, 1.96
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return f"{max(0.0, 100 * (centre - half)):.1f}–{min(100.0, 100 * (centre + half)):.1f}"


def pct(k: int, n: int) -> str:
    return f"{100 * k / n:.1f}%" if n else "n/a"


def cell(recs: list[dict], key) -> tuple[int, int]:
    return sum(1 for r in recs if key(r)), len(recs)


def real_mix_estimate(records: list[dict]) -> list[tuple[float, float, float, float]]:
    """Fraction of real spectra that look like Library 1 molecules, from the score calibration.

    At threshold t, P(real score >= t) = p * P(L1 test >= t) + (1 - p) * P(L2 test >= t).
    Uses the honest searches. Only counts are read from outputs/ids_library1.csv.
    """
    if not REAL_L1.exists():
        return []
    with REAL_L1.open(newline="") as s:
        scores = [float(r["score"]) for r in csv.DictReader(s) if r.get("score")]
    if not scores:
        return []
    out = []
    l1 = [r for r in records if r["set"] == "L1"]
    l2 = [r for r in records if r["set"] == "L2"]
    for t in THRESHOLDS:
        a = sum((r["loso_score"] or 0) >= t for r in l1) / max(1, len(l1))
        c = sum((r["lmo_score"] or 0) >= t for r in l2) / max(1, len(l2))
        obs = sum(s >= t for s in scores) / len(scores)
        p = (obs - c) / (a - c) if a > c else float("nan")
        out.append((t, obs, a, c, min(1.0, max(0.0, p))))
    return out


def write_report(status: str, final: bool = False) -> None:
    records, metas = load_results()
    if not records:
        return
    L1 = [r for r in records if r["set"] == "L1"]
    L2 = [r for r in records if r["set"] == "L2"]
    split = (("all", lambda r: True), ("PEPMASS printed", lambda r: r["has_pepmass"]),
             ("no PEPMASS", lambda r: not r["has_pepmass"]))
    cost = sum(m["cost_estimate"] for m in metas)
    decoys = [d for m in metas for d in m["decoys"]]
    lines = [
        "# Nightly labelled test set: Library 1, Library 2 and the merge threshold",
        "",
        f"**Status:** {status}  ",
        f"**Updated:** {dt.datetime.now():%Y-%m-%d %H:%M}  ",
        f"**Batches finished:** {len(metas)} ({len(L1):,} Library 1 + {len(L2):,} Library 2 "
        f"test spectra, every one a different molecule)  ",
        f"**Modal spend (estimate from container seconds at list price, x{OVERHEAD} overhead):** "
        f"${cost:.2f} of the $25 cap" + (f"  \n**Modal billing:** {SPEND_NOTE}" if SPEND_NOTE else ""),
        "",
        "Numbers only: no structures, SMILES or spectrum ids appear here. Built by "
        "`uv run python -m biohack.nightly_testset`; per-spectrum results are in "
        "`outputs/nightly_testset/` (gitignored).",
        "",
        "## How the spectra were made",
        "",
        "Random reference-library spectra (one per molecule, no molecule reused; over the 11 "
        "batches every usable molecule was used once, see *Batch by batch* for why that "
        "matters), degraded as "
        "`outputs/samples/library1_test` was. The recipe was re-measured on those 100 files "
        "(96 traced back to their source spectrum):",
        "",
        "- peaks under 2% of the base peak dropped;",
        "- the three tallest peaks keep exact m/z (4 dp), as if read from printed labels;",
        f"- every other peak gets Gaussian m/z noise, sd {NOISE_SD}, then is rounded to 2 dp; "
        "intensities rounded to 2 dp;",
        f"- IONMODE always printed; PEPMASS (exact, 4 dp) kept on {KEEP_PEPMASS:.0%}, "
        f"observed {pct(sum(r['has_pepmass'] for r in records), len(records))}.",
        "",
        "**Library 1 searches** use the pipeline's own `biohack.match.cosine`, with the same "
        "0.02 precursor window, 0.07 fragment tolerance, ion-mode rule and per-molecule ranking "
        "as `biohack.match.search`. Each test spectrum is searched once and scored three ways:",
        "",
        "| Search | What is removed from the library | Meaning |",
        "|---|---|---|",
        "| with leak | nothing | the old sample sets: the source spectrum itself is in the library |",
        "| leave-one-spectrum-out | the source spectrum only | the molecule can still be found "
        "through its other spectra, if it has any |",
        "| leave-molecule-out | every spectrum with the same inchikey14 | the molecule has no "
        "library spectrum at all |",
        "",
        "**Library 2** runs `biohack.library2.run_csv` unchanged (auto ranking: mass-only when "
        "PEPMASS is printed, fragment-only when not) in groups of 100 Library 2 + 100 Library 1 "
        f"spectra. Each group has its own candidate list of {GROUP * CANDIDATES_PER_TRUE}: the "
        f"100 true molecules, up to {DECOYS_PER_TRUE} same-mass decoys per true molecule (within "
        f"{PPM:.0f} ppm, drawn from other library molecules and the real candidate list), and "
        "random others; candidate ids are shuffled so mass ties are not broken in the truth's "
        "favour. Library 2 molecules are searched in Library 1 leave-molecule-out, because by "
        "definition they have no reference spectrum.",
        "",
        f"Same-mass decoys: {pct(sum(d > 0 for d in decoys), len(decoys))} of true molecules got "
        f"at least one, mean {np.mean(decoys) if decoys else 0:.2f} each.",
        "",
        "Intervals are Wilson 95%.",
        "",
        "## Library 1 accuracy (top-1 by inchikey14)",
        "",
        "| Search | Subset | n | Correct | 95% CI |",
        "|---|---|---:|---:|---|",
    ]
    for cond, label in (("full", "with leak"), ("loso", "leave-one-spectrum-out"),
                        ("lmo", "leave-molecule-out")):
        for name, f in split:
            k, n = cell([r for r in L1 if f(r)], lambda r: r[f"{cond}_ok"])
            lines.append(f"| {label} | {name} | {n:,} | {pct(k, n)} | {wilson(k, n)} |")
    multi = [r for r in L1 if findable(r)]
    k, n = cell(multi, lambda r: r["loso_ok"])
    kf, nf = cell([r for r in multi if r["has_pepmass"]], lambda r: r["loso_ok"])
    kn, nn = cell([r for r in multi if not r["has_pepmass"]], lambda r: r["loso_ok"])
    lines += [
        "",
        "Leave-molecule-out is 0% by construction: once every spectrum of the molecule is gone, "
        "the right inchikey14 cannot come back from a library search. It is still the right "
        "test for what Library 1 does when the answer is not there, which is what the "
        "threshold has to catch (next section). The honest *accuracy* figure is "
        "leave-one-spectrum-out.",
        "",
        "Leave-one-spectrum-out, only where the answer is still findable (another library "
        "spectrum of the same molecule, same ion mode, and inside the 0.02 precursor window "
        f"when PEPMASS is printed): {n:,} spectra, {pct(k, n)} correct ({wilson(k, n)}); "
        f"with PEPMASS {pct(kf, nf)} of {nf:,}, without {pct(kn, nn)} of {nn:,}. "
        f"The other {pct(len(L1) - len(multi), len(L1))} of Library 1 test spectra have no such "
        "second spectrum, so without the leak Library 1 cannot find them at all.",
        "",
        "### How often Library 1 is confidently wrong",
        "",
        "Share of spectra whose top Library 1 hit scores at or above the threshold, and how many "
        "of those hits are right.",
        "",
        "| Threshold | L1 set, honest: ≥ t | of which correct | L2 set (answer absent): ≥ t | "
        "L1 set, with leak: ≥ t | of which correct |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for t in THRESHOLDS:
        a = [r for r in L1 if (r["loso_score"] or 0) >= t]
        c = [r for r in L2 if (r["lmo_score"] or 0) >= t]
        e = [r for r in L1 if (r["full_score"] or 0) >= t]
        lines.append(f"| {t:.1f} | {pct(len(a), len(L1))} | {pct(sum(r['loso_ok'] for r in a), len(a))} "
                     f"| {pct(len(c), len(L2))} | {pct(len(e), len(L1))} "
                     f"| {pct(sum(r['full_ok'] for r in e), len(e))} |")
    lines += [
        "",
        "## Library 2 accuracy (top-1 candidate is the true molecule)",
        "",
        "| Subset | n | Correct | 95% CI | No call | Mean candidates in mass window |",
        "|---|---:|---:|---|---:|---:|",
    ]
    for name, f in split:
        sub = [r for r in L2 if f(r)]
        k, n = cell(sub, lambda r: r["l2_ok"])
        nc = sum(not r["l2_called"] for r in sub)
        win = [float(r["n_window"]) for r in sub if r["n_window"] not in ("", None)]
        lines.append(f"| {name} | {n:,} | {pct(k, n)} | {wilson(k, n)} | {pct(nc, n)} | "
                     + (f"{np.mean(win):.2f}" if win else "n/a (no mass filter)") + " |")
    lines += [
        "",
        "By number of same-mass decoys planted next to the true molecule:",
        "",
        "| Decoys | n | Correct with PEPMASS | Correct without PEPMASS |",
        "|---:|---:|---:|---:|",
    ]
    for d in range(DECOYS_PER_TRUE + 1):
        sub = [r for r in L2 if r.get("n_decoys") == d]
        kp, np_ = cell([r for r in sub if r["has_pepmass"]], lambda r: r["l2_ok"])
        kn, nn = cell([r for r in sub if not r["has_pepmass"]], lambda r: r["l2_ok"])
        lines.append(f"| {d} | {len(sub):,} | {pct(kp, np_)} | {pct(kn, nn)} |")
    lines += [
        "",
        "With PEPMASS the pipeline ranks by mass error alone, so a same-mass isomer decoy is a "
        "coin toss; without PEPMASS it ranks every candidate by predicted fragments.",
        "",
        "## Merged accuracy by threshold",
        "",
        "The merge rule from `biohack.__main__.choose_structure`: Library 1 if its score reaches "
        "the threshold, else the Library 2 call, else Library 1's best guess. The test "
        "population is the Library 1 set and the Library 2 set in equal numbers. Library 2 "
        "spectra always get the leave-molecule-out search. Library 1 spectra get the "
        "leave-one-spectrum-out search (honest) or the full library (with leak).",
        "",
        "| Threshold | Merged, honest | 95% CI | L1 part | L2 part | PEPMASS | no PEPMASS | "
        "Merged, with leak |",
        "|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    best_t, best_k = None, -1
    for t in THRESHOLDS:
        ok = [merged_ok(r, t, l1_condition(r, "loso")) for r in records]
        leak = [merged_ok(r, t, l1_condition(r, "full")) for r in records]
        k = sum(ok)
        if k > best_k:
            best_t, best_k = t, k
        part = lambda f: pct(sum(o for o, r in zip(ok, records) if f(r)), sum(1 for r in records if f(r)))
        lines.append(
            f"| {t:.1f} | {pct(k, len(records))} | {wilson(k, len(records))} | "
            f"{part(lambda r: r['set'] == 'L1')} | {part(lambda r: r['set'] == 'L2')} | "
            f"{part(lambda r: r['has_pepmass'])} | {part(lambda r: not r['has_pepmass'])} | "
            f"{pct(sum(leak), len(records))} |")
    leak_best = max(THRESHOLDS, key=lambda t: sum(merged_ok(r, t, l1_condition(r, "full"))
                                                 for r in records))
    mixes = real_mix_estimate(records)
    lines += ["", "### Sensitivity to the Library 1 : Library 2 mix", "",
              "The equal mix above is a choice. Merged honest accuracy if the real images were "
              "mostly one kind or the other:", "",
              "| Threshold | 25% L1 | 50% L1 | 75% L1 |", "|---:|---:|---:|---:|"]
    mix_best = {}
    for t in THRESHOLDS:
        a = np.mean([merged_ok(r, t, "loso") for r in L1])
        c = np.mean([merged_ok(r, t, "lmo") for r in L2])
        row = []
        for w in (0.25, 0.5, 0.75):
            v = w * a + (1 - w) * c
            row.append(f"{100 * v:.1f}%")
            if v > mix_best.get(w, (None, -1))[1]:
                mix_best[w] = (t, v)
        lines.append(f"| {t:.1f} | " + " | ".join(row) + " |")
    lines += ["", "Best threshold per mix: " + ", ".join(
        f"{int(w * 100)}% L1 → {mix_best[w][0]:.1f}" for w in (0.25, 0.5, 0.75)) + "."]
    if mixes:
        lines += ["", "Estimate of the real mix: the share of real spectra with a Library 1 score "
                  "at or above t, set against the test-set rates (counts from "
                  "`outputs/ids_library1.csv`, read only):", "",
                  "| t | real ≥ t | L1 test ≥ t | L2 test ≥ t | implied L1 share |",
                  "|---:|---:|---:|---:|---:|"]
        for t, obs, a, c, p in mixes:
            lines.append(f"| {t:.1f} | {100 * obs:.1f}% | {100 * a:.1f}% | {100 * c:.1f}% | "
                         f"{100 * p:.0f}% |")
        shares = [p for *_, p in mixes]
        lines += ["", "The implied share is not constant across thresholds "
                  f"({100 * max(shares):.0f}% at the low end, {100 * min(shares):.0f}% at 0.9): real "
                  "images do not score exactly like these test spectra; they have fewer very high "
                  "scores, as extraction noise on top of the recipe would cause. So this pins the "
                  f"mix only loosely: at every threshold it says at least {100 * min(shares):.0f}% "
                  "of real spectra behave like Library 1 molecules."]
    boot = bootstrap_thresholds(records) if final else None
    if boot:
        lines += ["", "### Is the best threshold really better? (paired bootstrap)", "",
                  "Spectra resampled with replacement 2,000 times, Library 1 and Library 2 sets "
                  "separately, all thresholds scored on the same resample (a tie goes to the lower threshold):", "",
                  "| Threshold | Mean merged, honest | 95% interval | Resamples where it is the best |",
                  "|---:|---:|---|---:|"]
        for t, mean, lo, hi, win in boot:
            lines.append(f"| {t:.1f} | {100 * mean:.1f}% | {100 * lo:.1f}–{100 * hi:.1f} | "
                         f"{100 * win:.0f}% |")
    if final:
        fine = [round(0.40 + 0.05 * k, 2) for k in range(12)]
        lines += ["", "### Finer grid (honest, equal mix)", "",
                  "| t | " + " | ".join(f"{t:.2f}" for t in fine) + " |",
                  "|---|" + "---:|" * len(fine),
                  "| merged | " + " | ".join(
                      pct(sum(merged_ok(r, t, l1_condition(r, "loso")) for r in records),
                          len(records)) for t in fine) + " |"]
        batches = sorted({r["sid"][1:3] for r in records})
        per = []
        for bb in batches:
            sub = [r for r in records if r["sid"][1:3] == bb]
            accs = [sum(merged_ok(r, t, l1_condition(r, "loso")) for r in sub) / len(sub)
                    for t in THRESHOLDS]
            per.append((bb, accs))
        lines += ["", "### Batch by batch (honest, equal mix)", "",
                  "**The batches are not interchangeable samples.** The sampler shuffled library "
                  "*spectra* and took the first unused molecule each time, so early batches are "
                  "close to drawing images spectrum by spectrum (molecules with many library "
                  "spectra come up first), and the last batches hold what was left: molecules "
                  "with one or two spectra, which leave-one-spectrum-out often cannot find. "
                  "That is why accuracy falls and the best threshold rises in batches 9–11. "
                  "Pooled, the 11 batches use every usable library molecule once, so the "
                  "pooled tables above weight every molecule equally; the next section "
                  "reweights them spectrum by spectrum.", "",
                  "| Batch | " + " | ".join(f"{t:.1f}" for t in THRESHOLDS) + " | best |",
                  "|---:|" + "---:|" * (len(THRESHOLDS) + 1)]
        for bb, accs in per:
            j = int(np.argmax(accs))
            lines.append(f"| {int(bb)} | " + " | ".join(f"{100 * a:.1f}%" for a in accs)
                         + f" | {THRESHOLDS[j]:.1f} |")
        wins = {t: sum(THRESHOLDS[int(np.argmax(a))] == t for _, a in per) for t in THRESHOLDS}
        lines += ["", "Batches won: " + ", ".join(f"{t:.1f}: {w}" for t, w in wins.items()) + "."]
    # Spectrum-by-spectrum weighting: a molecule with k library spectra is k times as likely
    # to be drawn as an image. Every molecule appears once in the pooled set, so weighting by k
    # turns the molecule-uniform pool into a spectrum-uniform one.
    def weight(r):
        return _SPECTRA_COUNT.get(r["true_ik"], 1)

    def wacc(recs, f):
        total = sum(weight(r) for r in recs)
        return sum(weight(r) * f(r) for r in recs) / total if total else float("nan")

    def acc_by(t, l1_cond, weighted, share_l1):
        f1 = lambda r: merged_ok(r, t, l1_cond)
        f2 = lambda r: merged_ok(r, t, "lmo")
        if weighted:
            a, c = wacc(L1, f1), wacc(L2, f2)
        else:
            a, c = np.mean([f1(r) for r in L1]), np.mean([f2(r) for r in L2])
        return share_l1 * a + (1 - share_l1) * c

    lines += ["", "## Spectrum by spectrum: the same results reweighted", "",
              "If the challenge drew its images spectrum by spectrum, molecules with many "
              "library spectra are over-represented, and those are exactly the ones Library 1 "
              "can still find without the leak. Each test spectrum below is weighted by the "
              "number of library spectra its molecule has "
              f"(mean {np.mean([weight(r) for r in records]):.1f} per molecule).", "",
              "| Measure | all | PEPMASS printed | no PEPMASS |", "|---|---:|---:|---:|"]
    for label, recs, f in (
            ("Library 1, with leak", L1, lambda r: r["full_ok"]),
            ("Library 1, leave-one-spectrum-out", L1, lambda r: r["loso_ok"]),
            ("Library 2", L2, lambda r: r["l2_ok"])):
        cells = [wacc([r for r in recs if g(r)], f) for _, g in split]
        lines.append(f"| {label} | " + " | ".join(f"{100 * v:.1f}%" for v in cells) + " |")
    lines += ["", "| Threshold | Merged, honest, weighted | 75% L1 | Merged, with leak, weighted |",
              "|---:|---:|---:|---:|"]
    for t in THRESHOLDS:
        lines.append(f"| {t:.1f} | {100 * acc_by(t, 'loso', True, 0.5):.1f}% | "
                     f"{100 * acc_by(t, 'loso', True, 0.75):.1f}% | "
                     f"{100 * acc_by(t, 'full', True, 0.5):.1f}% |")

    # Recommendation: the threshold with the smallest worst-case loss over the plausible scenarios.
    min_share = min((p for *_, p in mixes), default=0.0)
    shares = (0.5, 0.75) if min_share >= 0.5 else (0.25, 0.5, 0.75)
    scenarios = [(f"{'spectrum' if w else 'molecule'}-weighted, {int(s * 100)}% L1", w, s)
                 for w in (False, True) for s in shares]
    table = {name: [acc_by(t, "loso", w, s) for t in THRESHOLDS] for name, w, s in scenarios}
    regret = {t: max(max(v) - v[j] for v in table.values()) for j, t in enumerate(THRESHOLDS)}
    rec_t = min(THRESHOLDS, key=lambda t: (round(regret[t], 6), t))
    lines += ["", "## Recommendation", "",
              "Accuracy (honest) in each plausible scenario, and each threshold's worst shortfall "
              "from the best threshold for that scenario:", "",
              "| Scenario | " + " | ".join(f"{t:.1f}" for t in THRESHOLDS) + " |",
              "|---|" + "---:|" * len(THRESHOLDS)]
    for name, vals in table.items():
        lines.append(f"| {name} | " + " | ".join(f"{100 * v:.1f}%" for v in vals) + " |")
    lines.append("| **worst shortfall** | " + " | ".join(
        f"{100 * regret[t]:.1f} pts" for t in THRESHOLDS) + " |")
    lines += [
        "",
        f"**Recommended threshold: {rec_t:.1f}.** It has the smallest worst-case shortfall "
        f"({100 * regret[rec_t]:.1f} points) across the scenarios above"
        + (f" (the 25% Library 1 mix is left out because the real-score comparison puts "
           f"the real share at {100 * min_share:.0f}% or more)" if min_share >= 0.5 else "")
        + f". On the pooled equal mix the best single value is {best_t:.1f}; with the leak "
        f"it would be {leak_best:.1f}. Trust the honest figures: the leak puts the exact "
        "image spectrum in the library, which rewards trusting Library 1 more than it "
        "deserves when the answer is not there. "
        + " ".join(f"{t:.1f} would lose up to {100 * regret[t]:.1f} points."
                   for t in THRESHOLDS if abs(t - rec_t) < 0.15 and t != rec_t),
        "",
    ]
    honest_rec = sum(merged_ok(r, rec_t, l1_condition(r, "loso")) for r in records)
    leak_rec = sum(merged_ok(r, rec_t, l1_condition(r, "full")) for r in records)
    f_l1 = [r for r in L1 if findable(r)]
    summary = [
        "## Summary", "",
        f"- **Library 1 with the leak** (source spectrum left in the library): "
        f"{pct(*cell(L1, lambda r: r['full_ok']))} (PEPMASS printed "
        f"{pct(*cell([r for r in L1 if r['has_pepmass']], lambda r: r['full_ok']))}, none "
        f"{pct(*cell([r for r in L1 if not r['has_pepmass']], lambda r: r['full_ok']))}).",
        f"- **Library 1 without the leak**, every spectrum of the molecule removed by "
        "inchikey14 (as asked): 0% by construction, since the answer is then never in the "
        "library. Removing only the source spectrum: "
        f"{pct(*cell(L1, lambda r: r['loso_ok']))} (PEPMASS "
        f"{pct(*cell([r for r in L1 if r['has_pepmass']], lambda r: r['loso_ok']))}, none "
        f"{pct(*cell([r for r in L1 if not r['has_pepmass']], lambda r: r['loso_ok']))}); "
        f"{pct(*cell(f_l1, lambda r: r['loso_ok']))} where another matching spectrum of the "
        "molecule exists.",
        f"- **Library 2** (true molecule among ~8 candidates per true, with up to "
        f"{DECOYS_PER_TRUE} same-mass decoys): {pct(*cell(L2, lambda r: r['l2_ok']))} (PEPMASS "
        f"{pct(*cell([r for r in L2 if r['has_pepmass']], lambda r: r['l2_ok']))}, none "
        f"{pct(*cell([r for r in L2 if not r['has_pepmass']], lambda r: r['l2_ok']))}).",
        f"- **Merged at the recommended threshold {rec_t:.1f}:** {pct(honest_rec, len(records))} "
        f"honest, {pct(leak_rec, len(records))} with the leak (equal mix, every molecule "
        "weighted equally).",
        "",
    ]
    at = lines.index("## How the spectra were made")
    lines[at:at] = summary
    if not final:
        lines += ["_Interim result. The figures above are complete for the batches listed and "
                  "are rewritten after every batch._", ""]
    REPORT.write_text("\n".join(lines))


def bootstrap_thresholds(records: list[dict], n_boot: int = 2000):
    rng = np.random.default_rng(SEED)
    sets = []
    for kind in ("L1", "L2"):
        recs = [r for r in records if r["set"] == kind]
        if not recs:
            return None
        sets.append(np.array([[merged_ok(r, t, l1_condition(r, "loso")) for t in THRESHOLDS]
                              for r in recs], dtype=float))
    means = np.zeros((n_boot, len(THRESHOLDS)))
    for i in range(n_boot):
        parts = [m[rng.integers(0, len(m), len(m))].mean(axis=0) for m in sets]
        means[i] = np.mean(parts, axis=0)      # equal mix, as in the main table
    best = means.argmax(axis=1)
    return [(t, means[:, j].mean(), *np.percentile(means[:, j], [2.5, 97.5]),
             (best == j).mean()) for j, t in enumerate(THRESHOLDS)]


_SPECTRA_COUNT = {}
_PREP: dict = {}
SPEND_NOTE = ""


def findable(rec: dict) -> bool:
    """Could leave-one-spectrum-out still return this molecule? (Mirrors match.search's
    filters: same ion mode; precursor in [p - 0.02, p + 0.02) when PEPMASS is printed.)"""
    spectra = _PREP["spectra"]
    i = rec["source_index"]
    src = spectra[i]
    p = round(float(src["precursor"]), 4) if rec["has_pepmass"] else None
    for j in _PREP["by_ik"].get(rec["true_ik"], ()):
        if j == i or spectra[j]["ionmode"] != src["ionmode"]:
            continue
        if p is None or (p - 0.02 <= spectra[j]["precursor"] < p + 0.02):
            return True
    return False


# --------------------------------------------------------------------------- main

def at_today(hhmm: str) -> dt.datetime:
    h, m = map(int, hhmm.split(":"))
    now = dt.datetime.now()
    t = now.replace(hour=h, minute=m, second=0, microsecond=0)
    return t if t > now - dt.timedelta(hours=12) else t + dt.timedelta(days=1)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stop-building", default="06:30")
    ap.add_argument("--stop", default="07:30")
    ap.add_argument("--budget", type=float, default=25.0)
    ap.add_argument("--max-batches", type=int, default=999)
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--prep-only", action="store_true")
    ap.add_argument("--final", action="store_true", help="with --report-only: add the final measurements")
    ap.add_argument("--status", default="", help="with --report-only: status line text")
    ap.add_argument("--spend-note", default="", help="with --report-only: billed spend, as text")
    ap.add_argument("--smoke", action="store_true",
                    help="one batch of 40+40 in outputs/nightly_testset_smoke, report there too")
    args = ap.parse_args(argv)
    global OUT, REPORT, BATCH, GROUP
    if args.smoke:
        OUT, REPORT, BATCH, GROUP = (Path("outputs/nightly_testset_smoke"),
                                     Path("outputs/nightly_testset_smoke/report.md"), 40, 20)
        args.max_batches = 1
    stop_building, stop = at_today(args.stop_building), at_today(args.stop)

    prep = prepare()
    if args.prep_only:
        return 0
    _SPECTRA_COUNT.update({ik: len(v) for ik, v in prep["by_ik"].items()})
    _PREP.update(prep)
    if args.report_only:
        global SPEND_NOTE
        SPEND_NOTE = args.spend_note
        final = args.final or dt.datetime.now() >= stop_building
        write_report(args.status or ("final" if final else "interim"), final=final)
        return 0

    from biohack import modal_testset as mt
    mt.upload_library(LIB_CACHE)

    state_file = OUT / "sampler_state.json"
    state = json.loads(state_file.read_text()) if state_file.exists() else {}
    sampler = Sampler(prep, state)
    finished = [int(f.parent.name.split("_")[1]) for f in OUT.glob("batch_*/meta.json")]
    b = max(finished, default=0) + 1
    hard_stop = stop - dt.timedelta(minutes=20)    # leave time to measure and write up
    in_flight: dict[int, InFlight] = {}
    stop_reason = None
    batch_seconds: list[float] = []

    def spent() -> float:
        return sum(json.loads(f.read_text())["cost_estimate"] for f in OUT.glob("batch_*/meta.json"))

    def per_batch() -> float:
        n = len(list(OUT.glob("batch_*/meta.json")))
        return spent() / n if n else 1.0

    for session in range(1, 6):
        try:
            with mt.app.run():
                fns = {"fat": mt.fat_worker, "solo": mt.solo_worker}
                for job in in_flight.values():
                    job.respawn_all(fns)
                while True:
                    now = dt.datetime.now()
                    while (stop_reason is None and len(in_flight) < MAX_IN_FLIGHT
                           and b <= args.max_batches):
                        if now >= stop_building:
                            stop_reason = f"stop-building time {stop_building:%H:%M} reached"
                            break
                        if spent() + (len(in_flight) + 1.5) * per_batch() > args.budget * 0.9:
                            stop_reason = f"budget guard (estimated ${spent():.2f} spent)"
                            break
                        try:
                            built = build_batch(b, prep, sampler)
                        except RuntimeError as error:
                            stop_reason = f"{error}: every usable library molecule used once"
                            break
                        state_file.write_text(json.dumps(sampler.state()))
                        in_flight[b] = InFlight(b, built, fns)
                        log(f"batch {b}: launched on {len(in_flight[b].plans)} containers "
                            f"({sum(k == 'solo' for k, _ in in_flight[b].plans)} small) "
                            f"({len(in_flight)} in flight)")
                        b += 1
                    if stop_reason and not getattr(main, "_said", False):
                        log(f"no more batches: {stop_reason}")
                        main._said = True
                    if not in_flight:
                        break
                    if now >= hard_stop:
                        log(f"hard stop: abandoning batches {sorted(in_flight)}")
                        for job in in_flight.values():
                            job.cancel()
                        in_flight.clear()
                        break
                    for k in sorted(in_flight):
                        job = in_flight[k]
                        if job.poll():
                            seconds = time.monotonic() - job.started
                            meta = finish_batch(k, job.built, job.outs, seconds)
                            del in_flight[k]
                            batch_seconds.append(seconds)
                            log(f"batch {k}: done in {seconds:.0f}s, ~${meta['cost_estimate']:.2f} "
                                f"(total ~${spent():.2f})")
                            write_report(f"running; {len(list(OUT.glob('batch_*/meta.json')))} "
                                         f"batches finished, building continues until "
                                         f"{stop_building:%H:%M}")
                    time.sleep(10)
            break
        except KeyboardInterrupt:
            raise
        except Exception:
            log(f"Modal session {session} failed:\n{traceback.format_exc()}")
            if dt.datetime.now() >= hard_stop:
                break
            time.sleep(30)
    write_report(f"building stopped at {dt.datetime.now():%H:%M} ({stop_reason or 'session ended'}); "
                 "final measurements to follow", final=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
