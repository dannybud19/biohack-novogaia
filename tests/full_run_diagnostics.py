"""Run the extractor on every image and report aggregates only (not a pytest).

    uv run python tests/full_run_diagnostics.py            two runs + all checks
    uv run python tests/full_run_diagnostics.py --runs 1   skip the determinism check

Prints counts and spectrum ids, never m/z or intensity values. Everything it writes
goes under outputs/ (gitignored); it never touches outputs/extracted/ or
submission_files/spectra.mgf.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import string
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from biohack import extract as ex

SUBMISSION = Path("submission_files/spectra.mgf")
HEADER_KEYS = set(ex.HEADER_ORDER)
MASS = {"C": 12.0, "H": 1.0078250319, "N": 14.003074, "O": 15.9949146, "S": 31.972071,
        "P": 30.973762, "F": 18.998403, "Cl": 34.968853, "Br": 78.918338, "I": 126.904468,
        "Na": 22.989769, "K": 38.963706, "Si": 27.976927, "B": 11.009305, "Se": 79.916522}
ADDUCT_SHIFT = (1.007276, -1.007276, 22.989221, 38.963158, 18.033823, -0.000549,
                0.000549, -19.01839, -17.00329, 44.998201, 59.013851, 34.969402)


def timed_job(path: str):
    start = time.perf_counter()
    result = ex._job(path)
    return result, time.perf_counter() - start


def one_run(files: list[Path], out: Path, mgf: Path, workers: int):
    shutil.rmtree(out, ignore_errors=True)
    items, seconds = [], {}
    start = time.time()
    with ProcessPoolExecutor(workers) as pool:
        for result, took in pool.map(timed_job, map(str, files)):
            ex.write_json(result, out)
            items.append(result)
            seconds[Path(result.image).stem] = took
    wall = time.time() - start
    ex.write_mgf(ex.load_all(out), mgf)
    return items, seconds, wall


def ids(values, limit=25) -> str:
    values = sorted(set(values))
    more = f" ... (+{len(values) - limit})" if len(values) > limit else ""
    return f"{len(values)}" + (f": {', '.join(values[:limit])}{more}" if values else "")


def panel_report(items, files):
    print("\n## panels")
    stems = {f.stem for f in files}
    print("duplicate file stems:", ids(s for s, n in Counter(f.stem for f in files).items() if n > 1))
    print("images processed:", len(items), "of", len(stems))
    panels = [(Path(e.image).stem, p) for e in items for p in e.panels]
    print("panels:", len(panels))
    print("panels per image:", dict(sorted(Counter(len(e.panels) for e in items).items())))
    print("images with zero panels:",
          ids(Path(e.image).stem for e in items
              if not e.panels or all(p.notes == "no axes found" for p in e.panels)))
    print("exceptions:", ids(s for s, p in panels if p.notes.startswith("failed")))
    for label, note in (("panels without calibration", "no x calibration"),
                        ("weak calibration (two ticks)", "weak x calibration"),
                        ("calibration from peak labels", "x calibration from peak labels"),
                        ("calibration borrowed", "x calibration borrowed"),
                        ("no bars", "no bars found")):
        hits = [p.spectrum_id for _, p in panels if p.notes.startswith(note)]
        print(f"{label}: {ids(hits)}")
    print("empty panels:", ids(p.spectrum_id for _, p in panels if not p.peaks))
    counts = np.array([len(p.peaks) for _, p in panels])
    print("peaks per panel p5/p50/p95/max:",
          [int(v) for v in np.percentile(counts, [5, 50, 95, 100])])
    print("panels with <=2 peaks:", ids(p.spectrum_id for _, p in panels if len(p.peaks) <= 2))

    stacked = [e for e in items if len(e.panels) > 1]
    sequences = Counter("".join(p.spectrum_id[len(Path(e.image).stem):] for p in e.panels)
                        for e in stacked)
    print("stacked images:", len(stacked), "letter sequences:", dict(sorted(sequences.items())))
    bad = [Path(e.image).stem for e in stacked
           if [p.spectrum_id for p in e.panels]
           != [Path(e.image).stem + c for c in string.ascii_lowercase[:len(e.panels)]]]
    print("non-consecutive letter sequences:", ids(bad))


def geometry_report(items):
    """Checks that need no truth data: signatures of a wrong panel or a line read as a bar."""
    print("\n## sanity checks without truth")
    touching, left, right, uneven, slopes, same_mz = [], [], [], [], [], []
    for e in items:
        boxes, fits = [], []
        for p in e.panels:
            if p.plot_box_px is None or not p.peaks:
                continue
            x0, y0, x1, y1 = p.plot_box_px
            boxes.append((x0, x1, y1 - y0))
            px = np.array(p.peak_px, dtype=float)
            mz, inten = np.array(p.peaks).T
            if px[np.argmax(inten), 1] - y0 <= 3:
                touching.append(p.spectrum_id)
            if (px[:, 0] - x0).min() <= 4:
                left.append(p.spectrum_id)
            if (x1 - px[:, 0]).min() <= 4:
                right.append(p.spectrum_id)
            if len(np.unique(mz)) < len(mz):
                same_mz.append(p.spectrum_id)
            if len(mz) >= 3:
                # median of pairwise slopes: unaffected by a few label-snapped values
                i, j = np.triu_indices(len(mz), 1)
                far = np.abs(px[j, 0] - px[i, 0]) > 0.1 * (x1 - x0)
                if far.any():
                    s = np.median((mz[j] - mz[i])[far] / (px[j, 0] - px[i, 0])[far])
                    fits.append((p.spectrum_id, x0, x1, s))
        if len(boxes) > 1:
            b = np.array(boxes, dtype=float)
            if np.ptp(b[:, 0]) > 8 or np.ptp(b[:, 1]) > 8 or np.ptp(b[:, 2]) > 0.1 * b[:, 2].max():
                uneven.append(Path(e.image).stem)
        if len(fits) > 1:
            same_extent = [f for f in fits
                           if abs(f[1] - fits[0][1]) <= 8 and abs(f[2] - fits[0][2]) <= 8]
            s = np.array([f[3] for f in same_extent])
            if len(s) > 1 and np.ptp(s) > 0.03 * np.median(s):
                slopes.append(Path(e.image).stem)
    print("tallest bar reaches the top of the frame (frame/axis read as bar?):", ids(touching))
    print("a peak within 4 px of the left axis:", ids(left))
    print("a peak within 4 px of the right end:", ids(right))
    print("stacked images with unequal panel boxes:", ids(uneven))
    print("stacked images whose panels disagree on m/z per pixel by >3%:", ids(slopes))
    print("panels with two peaks at an identical m/z:", ids(same_mz))


def formula_mass(formula: str) -> float | None:
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula.rstrip("+-"))
    if not parts or any(el not in MASS for el, _ in parts):
        return None
    return sum(MASS[el] * int(n or 1) for el, n in parts)


def header_report(items):
    print("\n## header fields (panels)")
    panels = [p for e in items for p in e.panels]
    for key in ex.HEADER_ORDER:
        print(f"{key}: {sum(key in p.header for p in panels)}")
    print("panels with no header field at all:", sum(not p.header for p in panels))
    both = [p for p in panels if "FORMULA" in p.header and "PEPMASS" in p.header]
    agree, disagree, unknown = [], [], []
    for p in both:
        m = formula_mass(p.header["FORMULA"])
        if m is None:
            unknown.append(p.spectrum_id)
            continue
        pm = float(p.header["PEPMASS"])
        ok = any(abs(m + s - pm) <= 0.01 for s in ADDUCT_SHIFT)
        (agree if ok else disagree).append(p.spectrum_id)
    print(f"FORMULA vs PEPMASS (within 0.01 of a common ion): consistent {len(agree)}, "
          f"inconsistent {ids(disagree)}, unknown element {ids(unknown)}")
    print("FORMULA with an unknown element:",
          ids(p.spectrum_id for p in panels
              if "FORMULA" in p.header and formula_mass(p.header["FORMULA"]) is None))
    print("PEPMASS outside 50-2000:",
          ids(p.spectrum_id for p in panels
              if "PEPMASS" in p.header and not 50 <= float(p.header["PEPMASS"]) <= 2000))
    print("COLLISION_ENERGY outside 1-200:",
          ids(p.spectrum_id for p in panels
              if "COLLISION_ENERGY" in p.header
              and not 1 <= float(p.header["COLLISION_ENERGY"]) <= 200))
    print("ADDUCT not of the form [M...]+/-:",
          ids(p.spectrum_id for p in panels
              if "ADDUCT" in p.header
              and not re.fullmatch(r"\[\d?M([+-][A-Za-z0-9]+)*\]\d?[+-]", p.header["ADDUCT"])))
    print("ADDUCT sign contradicts IONMODE:",
          ids(p.spectrum_id for p in panels
              if p.header.get("ADDUCT", "")[-1:] in ("+", "-") and "IONMODE" in p.header
              and (p.header["ADDUCT"][-1] == "+") != (p.header["IONMODE"] == "positive")))


def mgf_report(mgf: Path, files):
    print("\n## MGF validity")
    stems = {f.stem for f in files}
    problems: dict[str, list[str]] = {k: [] for k in (
        "title not stem or stem+letter", "duplicate title", "unsorted m/z",
        "intensity outside (0,1]", "max intensity not 1", "non-finite value",
        "block without peaks", "unknown header key", "malformed line")}
    seen, title, mz, inten, blocks = set(), None, [], [], 0
    for line in mgf.read_text().splitlines():
        if not line:
            continue
        if line == "BEGIN IONS":
            title, mz, inten = None, [], []
        elif line.startswith("TITLE="):
            title = line[6:]
        elif line == "END IONS":
            blocks += 1
            if not (title in stems or (title and title[:-1] in stems and title[-1] in "abcde")):
                problems["title not stem or stem+letter"].append(str(title))
            if title in seen:
                problems["duplicate title"].append(title)
            seen.add(title)
            if not mz:
                problems["block without peaks"].append(title)
                continue
            if mz != sorted(mz):
                problems["unsorted m/z"].append(title)
            if not all(0 < i <= 1 for i in inten):
                problems["intensity outside (0,1]"].append(title)
            if max(inten) != 1.0:
                problems["max intensity not 1"].append(title)
            if not np.isfinite(mz + inten).all():
                problems["non-finite value"].append(title)
        elif "=" in line:
            if line.split("=")[0] not in HEADER_KEYS:
                problems["unknown header key"].append(str(title))
        elif re.fullmatch(r"\d+\.\d{4} \d\.\d{4}", line):
            a, b = line.split()
            mz.append(float(a))
            inten.append(float(b))
        else:
            problems["malformed line"].append(str(title))
    print("blocks:", blocks)
    for name, hit in problems.items():
        print(f"{name}: {ids(hit)}")
    with_block = {t if t in stems else t[:-1] for t in seen if t}
    print("images with no block at all:", ids(stems - with_block))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, default=ex.IMAGES)
    ap.add_argument("--out", type=Path, default=Path("outputs/tester_full"))
    ap.add_argument("--runs", type=int, default=2)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    args = ap.parse_args()
    files = sorted(f for f in args.dir.iterdir() if f.suffix.lower() in (".png", ".jpg", ".jpeg"))
    results = []
    for n in range(1, args.runs + 1):
        items, seconds, wall = one_run(files, args.out / f"run{n}", args.out / f"run{n}.mgf",
                                       args.workers)
        results.append(items)
        took = np.array(list(seconds.values()))
        slowest = sorted(seconds, key=seconds.get, reverse=True)[:5]
        print(f"run {n}: wall {wall:.0f} s with {args.workers} workers; per image (in worker) "
              f"p50 {np.median(took):.2f} s, p95 {np.percentile(took, 95):.2f} s, "
              f"max {took.max():.2f} s; slowest {', '.join(slowest)}")
    panel_report(results[0], files)
    geometry_report(results[0])
    header_report(results[0])
    mgf_report(args.out / "run1.mgf", files)
    if args.runs > 1:
        print("\n## determinism")
        print("run1.mgf == run2.mgf:",
              digest(args.out / "run1.mgf") == digest(args.out / "run2.mgf"))
        diff = [f.stem for f in (args.out / "run1").glob("*.json")
                if f.read_bytes() != (args.out / "run2" / f.name).read_bytes()]
        print("JSON files that differ:", ids(diff))
    if SUBMISSION.exists():
        print("run1.mgf == submission_files/spectra.mgf:",
              digest(args.out / "run1.mgf") == digest(SUBMISSION))


if __name__ == "__main__":
    main()
