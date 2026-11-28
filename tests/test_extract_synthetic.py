"""End-to-end extraction on synthetic charts, one test per drawing style.

    uv run pytest -q tests/test_extract_synthetic.py       pass/fail per style
    uv run python tests/test_extract_synthetic.py          score table for the report
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

import numpy as np
import pytest

import synthetic
from biohack import extract as ex
from biohack.score_extraction import match
from synthetic import Style

SEEDS = (1, 2, 3)
TOL_MZ = 0.5                  # widened to 1.25 px when one pixel is coarser than that
MIN_RECALL = 0.95
MIN_PRECISION = 0.95
MAX_MEDIAN_DINT = 0.02

BASE = Style()
SLATE = "#708090"
AGILENT = "+ESI Product Ion (222.1111) CE 30"
AGILENT_FIELDS = {"IONMODE": "positive", "PEPMASS": "222.1111", "COLLISION_ENERGY": "30.0"}


def headed(*lines, fields, **changes) -> Style:
    return BASE.but(header=lines, fields=fields, **changes)


STYLES: dict[str, Style] = {
    # bar colour and width
    "black-2px": BASE,
    "black-1px": BASE.but(bar_px=1),
    "red-1px": BASE.but(color="red", bar_px=1),
    "green-3px": BASE.but(color="green", bar_px=3),
    "navy-2px": BASE.but(color="navy"),
    "slate-1px": BASE.but(color=SLATE, bar_px=1),
    "slate-2px": BASE.but(color=SLATE),
    "slate-0.8px": BASE.but(color=SLATE, bar_px=0.8),
    "slate-1px-jpeg70": BASE.but(color=SLATE, bar_px=1, jpeg_quality=70),
    "lightslate-1px": BASE.but(color="#778899", bar_px=1),
    "slate-pale-2px": BASE.but(color="#8c9bab"),
    # frame and axes
    "open-axes": BASE.but(framed=False),
    "frame-5px": BASE.but(frame_px=5),
    "frame-8px": BASE.but(frame_px=8),
    "open-thick-6px": BASE.but(framed=False, frame_px=6),
    "counts-x10^3": BASE.but(yaxis="counts"),
    "inward-ticks": BASE.but(tick_dir="in"),
    "from-zero-framed": BASE.but(xmin=0),
    "from-zero-open": BASE.but(xmin=0, framed=False),
    "from-zero-counts-open": BASE.but(xmin=0, framed=False, yaxis="counts"),
    "from-zero-small": BASE.but(xmin=0, width=900, panel_height=400),
    "one-decimal-ticks": BASE.but(tick_format="{:.1f}"),
    "narrow-range": BASE.but(xmin=80, xmax=140, tick_step=10),
    "wide-range": BASE.but(xmin=100, xmax=1300, tick_step=200),
    # printed labels
    "labels-upright": BASE.but(labels="upright"),
    "labels-rotated": BASE.but(labels="rotated"),
    "labels-upright-leaders": BASE.but(labels="upright", leaders=True),
    "labels-rotated-leaders": BASE.but(labels="rotated", leaders=True, color="red"),
    "cluster-2-on-one-bar": BASE.but(cluster=2),
    "cluster-3-on-one-bar": BASE.but(cluster=3),
    "cluster-4-on-one-bar": BASE.but(cluster=4),
    "cluster-3-stacked-upright": BASE.but(cluster=3, cluster_upright=True),
    # header text
    "header-agilent": headed(AGILENT, fields=AGILENT_FIELDS),
    "header-agilent-inside": headed(AGILENT, fields=AGILENT_FIELDS, header_place="inside"),
    "header-agilent-small": headed(AGILENT, fields=AGILENT_FIELDS, width=900, panel_height=400),
    "header-bruker": headed("+MS2(301.1234), 30.0eV", fields={
        "IONMODE": "positive", "PEPMASS": "301.1234", "COLLISION_ENERGY": "30.0"}),
    "header-shimadzu": headed("MS2 255.0987 ES- CE25", fields={
        "IONMODE": "negative", "PEPMASS": "255.0987", "COLLISION_ENERGY": "25.0"}),
    "header-formula": headed("C12H15NO4", fields={"FORMULA": "C12H15NO4"}),
    "header-formula-2": headed("C11H14O", fields={"FORMULA": "C11H14O"}),
    "header-formula-cl": headed("C21H20ClNO4", fields={"FORMULA": "C21H20ClNO4"}),
    "header-adduct": headed("301.1236 [M+H]+", fields={
        "PEPMASS": "301.1236", "ADDUCT": "[M+H]+", "IONMODE": "positive"}),
    "header-adduct-neg": headed("137.0244 [M-H]-", fields={
        "PEPMASS": "137.0244", "ADDUCT": "[M-H]-", "IONMODE": "negative"}),
    "header-adduct-na": headed("[M+Na]+  NCE 35", fields={
        "ADDUCT": "[M+Na]+", "IONMODE": "positive", "COLLISION_ENERGY": "35.0"}),
    "header-instrument": headed("Orbitrap   positive", fields={
        "INSTRUMENT_TYPE": "orbitrap", "IONMODE": "positive"}),
    "header-lc-esi-qtof": headed("LC-ESI-QTOF   [M+H]+", fields={
        "INSTRUMENT_TYPE": "qtof", "ADDUCT": "[M+H]+", "IONMODE": "positive"}),
    "no-header-labels-only": BASE.but(labels="upright", n_labels=6),
    # stacked panels
    "stack-2": BASE.but(panels=2),
    "stack-3": BASE.but(panels=3, panel_height=500),
    "stack-4": BASE.but(panels=4, panel_height=420),
    "stack-5": BASE.but(panels=5, panel_height=380),
    "stack-5-short": BASE.but(panels=5, panel_height=250, n_peaks=8),
    "stack-5-ticks-each": BASE.but(panels=5, panel_height=380, ticks_every_panel=True),
    "stack-5-open": BASE.but(panels=5, panel_height=380, framed=False),
    "stack-3-from-zero": BASE.but(panels=3, panel_height=500, xmin=0),
    "stack-3-header": BASE.but(panels=3, panel_height=500, header=(AGILENT,),
                               fields=AGILENT_FIELDS),
    # file format and size
    "transparent-png": BASE.but(transparent=True),
    "jpeg-70": BASE.but(jpeg_quality=70, color="red"),
    "small-900": BASE.but(width=900, panel_height=400),
    "small-900-1px": BASE.but(width=900, panel_height=400, bar_px=1),
    "large-3000": BASE.but(width=3000, panel_height=1200, bar_px=3, frame_px=4),
    # density
    "dense-60": BASE.but(n_peaks=60, min_gap_px=5, bar_px=1, min_intensity=0.02),
    "dense-120": BASE.but(n_peaks=120, min_gap_px=3, bar_px=1, min_intensity=0.02),
    "touching-2px": BASE.but(n_peaks=80, min_gap_px=2.1, bar_px=2),
    "short-peaks": BASE.but(n_peaks=25, min_intensity=0.004),
}

# Rotation. Plain: drawn flat, rotated, then straightened by the extractor (two
# resamplings). "-ss": rendered large, rotated, shrunk (one resampling, like a rotated
# vector figure).
for _angle in (-3.0, -1.5, -0.5, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0):
    STYLES[f"rot{_angle:+.1f}-2px"] = BASE.but(rotate=_angle)
    STYLES[f"rot{_angle:+.1f}-1px"] = BASE.but(rotate=_angle, bar_px=1)
for _angle in (-1.5, 1.5, 3.0):
    STYLES[f"rot{_angle:+.1f}-1px-ss"] = BASE.but(rotate=_angle, bar_px=1, supersample=3)
    STYLES[f"rot{_angle:+.1f}-2px-ss"] = BASE.but(rotate=_angle, supersample=3)
# anti-aliased bars: rendered large and shrunk, no rotation (like a resized figure)
STYLES["resampled-black-1px"] = BASE.but(bar_px=1, supersample=3)
STYLES["resampled-red-1px"] = BASE.but(bar_px=1, supersample=3, color="red")
STYLES["resampled-slate-2px"] = BASE.but(supersample=3, color=SLATE)
STYLES["rot+1.5-stack-3"] = BASE.but(rotate=1.5, panels=3, panel_height=500)
STYLES["rot-1.0-labels"] = BASE.but(rotate=-1.0, labels="rotated", leaders=True)


@dataclass
class Score:
    found: int = 0
    true: int = 0
    predicted: int = 0
    dmz: list = field(default_factory=list)
    dint: list = field(default_factory=list)
    panel_errors: list = field(default_factory=list)
    header_errors: list = field(default_factory=list)
    px_in_mz: float = 0.0

    @property
    def recall(self):
        return self.found / max(1, self.true)

    @property
    def precision(self):
        return self.found / max(1, self.predicted)

    @property
    def median_dmz(self):
        return float(np.median(self.dmz)) if self.dmz else float("nan")

    @property
    def p95_dmz(self):
        return float(np.percentile(self.dmz, 95)) if self.dmz else float("nan")

    @property
    def median_dint(self):
        return float(np.median(self.dint)) if self.dint else float("nan")


def score_style(name: str) -> Score:
    st, total = STYLES[name], Score()
    total.px_in_mz = (st.xmax - st.xmin) / (0.9 * st.width)
    tol = max(TOL_MZ, 1.25 * total.px_in_mz)
    for seed in SEEDS:
        path, truth = synthetic.render(st, seed, f"{name}_{seed}")
        got = ex.extract(path)
        by_id = {p.spectrum_id: p for p in got.panels}
        if [p.spectrum_id for p in got.panels] != [t.spectrum_id for t in truth]:
            total.panel_errors.append(
                f"seed {seed}: ids {[p.spectrum_id for p in got.panels]}, want {len(truth)} panels")
        for t in truth:
            panel = by_id.get(t.spectrum_id)
            pred = np.array(panel.peaks if panel else [], dtype=float).reshape(-1, 2)
            pairs = match(pred, t.peaks, tol)
            total.found += len(pairs)
            total.true += len(t.peaks)
            total.predicted += len(pred)
            total.dmz += [abs(pred[i, 0] - t.peaks[j, 0]) for i, j in pairs]
            total.dint += [abs(pred[i, 1] - t.peaks[j, 1]) for i, j in pairs]
            header = panel.header if panel else {}
            if header != t.header:
                diff = [f"{k}: want {t.header.get(k)} got {header.get(k)}"
                        for k in sorted({*header, *t.header}) if header.get(k) != t.header.get(k)]
                total.header_errors.append(f"{t.spectrum_id}: {'; '.join(diff)}")
    return total


@pytest.fixture(scope="module")
def scores():
    cache: dict[str, Score] = {}

    def get(name: str) -> Score:
        if name not in cache:
            cache[name] = score_style(name)
        return cache[name]

    return get


@pytest.mark.parametrize("name", STYLES)
def test_panels(scores, name):
    assert scores(name).panel_errors == []


@pytest.mark.parametrize("name", STYLES)
def test_peaks(scores, name):
    s = scores(name)
    limit = max(0.1, 0.75 * s.px_in_mz)
    problems = []
    if s.recall < MIN_RECALL:
        problems.append(f"recall {s.recall:.0%}")
    if s.precision < MIN_PRECISION:
        problems.append(f"precision {s.precision:.0%}")
    if not s.median_dmz <= limit:
        problems.append(f"median |dmz| {s.median_dmz:.3f} > {limit:.3f}")
    if not s.median_dint <= MAX_MEDIAN_DINT:
        problems.append(f"median |dint| {s.median_dint:.3f}")
    assert not problems, ", ".join(problems)


@pytest.mark.parametrize("name", STYLES)
def test_header(scores, name):
    assert scores(name).header_errors == []


def main() -> None:
    with ProcessPoolExecutor() as pool:
        results = list(pool.map(score_style, STYLES))
    print("| style | recall | precision | med dmz | p95 dmz | med dint | panels | header |")
    print("|---|---|---|---|---|---|---|---|")
    for name, s in zip(STYLES, results):
        wrong = len(s.header_errors)
        print(f"| {name} | {s.recall:.0%} | {s.precision:.0%} | {s.median_dmz:.3f} "
              f"| {s.p95_dmz:.3f} | {s.median_dint:.3f} "
              f"| {'ok' if not s.panel_errors else f'{len(s.panel_errors)}/3 bad'} "
              f"| {'ok' if not wrong else f'{wrong} wrong'} |")
    print()
    for name, s in zip(STYLES, results):
        for line in s.panel_errors[:3] + s.header_errors[:3]:
            print(f"{name}: {line}")


if __name__ == "__main__":
    main()
