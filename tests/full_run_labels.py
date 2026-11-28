"""Truth-free recall check: does every printed peak label end up as a peak? (not a pytest)

    uv run python tests/full_run_labels.py

Needs the JSON from tests/full_run_diagnostics.py. Prints counts and spectrum ids only.
"""
from __future__ import annotations

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from biohack import extract as ex
from full_run_diagnostics import ids

RUN = Path("outputs/tester_full/run1")


def looks_lost(ink, p, panel, labels) -> int:
    """Labels printed exactly where their value belongs, with no bar and no ink under them.

    Only meaningful on images that were not straightened (peak_px is then in ink pixels).
    """
    if len(panel["peaks"]) < 3:
        return 0
    mz = np.array([m for m, _ in panel["peaks"]])
    xs = np.array([x for x, _ in panel["peak_px"]], float)
    slope, offset = np.polyfit(xs, mz, 1)
    count = 0
    for value, cx in labels:
        x = (value - offset) / slope
        if np.min(np.abs(mz - value)) > 3 and p.x0 <= x <= p.x1 and abs(x - cx) <= 4:
            col = int(round(x))
            count += bool(np.min(np.abs(xs - x)) > 6
                          and not ink[p.base - 3:p.base, col - 6:col + 7].any())
    return count


def check(path: str) -> list[dict]:
    stem = Path(path).stem
    rgb, ink, inverse = ex.straighten(ex.load_rgb(Path(path)))
    panels = ex.find_panels(ink)
    saved = json.loads((RUN / f"{stem}.json").read_text())["panels"]
    right = max((p.x1 for p in panels), default=0)
    out = []
    for p, panel in zip(panels, saved):
        placed = ex.printed_labels(rgb, p)
        labels = {v for v, _ in placed}
        lost_here = 0 if inverse[0, 1] != 0 else looks_lost(ink, p, panel, placed)
        got = {round(m, 4) for m, _ in panel["peaks"]}
        lost = [v for v in labels if round(v, 4) not in got]
        missing = len(lost)
        gaps = [min((abs(m - v) for m in got), default=1e9) for v in lost]
        out.append({"id": panel["spectrum_id"], "labels": len(labels), "missing": missing,
                    "lost": lost_here,
                    "near": sum(g <= 0.5 for g in gaps), "mid": sum(0.5 < g <= 3 for g in gaps),
                    "far": sum(g > 3 for g in gaps),
                    "turned": bool(inverse[0, 1] != 0),
                    "short_axis": len(panels) > 1 and right - p.x1 > 8})
    return out


def main() -> None:
    files = sorted(str(f) for f in ex.IMAGES.iterdir()
                   if f.suffix.lower() in (".png", ".jpg", ".jpeg"))
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 4) - 2)) as pool:
        panels = [p for r in pool.map(check, files) for p in r]
    for name, group in (("straightened", [p for p in panels if p["turned"]]),
                        ("not straightened", [p for p in panels if not p["turned"]])):
        labels, missing = sum(p["labels"] for p in group), sum(p["missing"] for p in group)
        print(f"{name}: panels {len(group)}, printed labels {labels}, without a peak {missing} "
              f"({missing / max(1, labels):.1%})")
        print("  of those, nearest peak: within 0.5 m/z (peak found, label not applied)",
              sum(p["near"] for p in group), "| 0.5-3", sum(p["mid"] for p in group),
              "| over 3 (lost peak or misread label)", sum(p["far"] for p in group))
        for threshold in (1, 3):
            print(f"  panels with >={threshold} missing:",
                  ids(p["id"] for p in group if p["missing"] >= threshold))
        print("  panels where over half the labels are missing:",
              ids(p["id"] for p in group if p["labels"] >= 2 and p["missing"] > p["labels"] / 2))
    print("labels in the right place with nothing under them (possible lost peaks):",
          sum(p["lost"] for p in panels), "on panels",
          ids((p["id"] for p in panels if p["lost"]), limit=100))
    print("stacked panels whose x-axis is >8 px shorter than a sibling's:",
          ids(p["id"] for p in panels if p["short_axis"]))


if __name__ == "__main__":
    main()
