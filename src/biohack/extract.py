"""Step 1: read MS/MS spectrum images back into peak lists.

Classic computer vision + Tesseract OCR, run locally, no network:

    image -> straighten small rotations -> find each panel's axes
          -> read x tick labels -> fit pixel->m/z
          -> measure bars rising from the x-axis -> normalise to tallest bar
          -> snap bars to printed peak labels (and refit m/z from them)
          -> read header text

Run:  uv run python -m biohack.extract                 (all images)
      uv run python -m biohack.extract 0001 0578       (some images)
      uv run python -m biohack.extract --dir submission_files/example_submission_files/example_spectra

Needs the Tesseract binary (macOS: brew install tesseract).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import string
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import cv2
import numpy as np
import pytesseract
from PIL import Image

# We parallelise over images, so each Tesseract process gets one thread.
os.environ.setdefault("OMP_THREAD_LIMIT", "1")

# files and run safety
IMAGES = Path("data/spectra_images")
OUT = Path("outputs/extracted")
MGF = Path("submission_files/spectra.mgf")
IMAGE_SUFFIXES = (".png", ".jpg", ".jpeg")
MAX_FAILED_SHARE = 0.5      # more images than this without peaks means the run is broken

# which pixels are ink
DARK_GRAY = 140             # darker than this is ink
COLOUR_SATURATION = 90      # a pixel this saturated is also ink ...
COLOUR_GRAY = 200           # ... if darker than this (keeps half-tone red)

# straightening small rotations
MAX_SKEW_DEG = 4.0          # largest rotation we try to undo
SKEW_COARSE_DEG = 0.1       # search step, then refined with the fine step
SKEW_FINE_DEG = 0.01
SKEW_SAMPLE = 200_000       # ink pixels used to estimate the angle
SKEW_IGNORE_DEG = 0.03      # smaller rotations are left alone
TURNED_INK_LEVEL = 90       # 0..255 level at which a rotated mask pixel stays ink

# finding axes
Y_AXIS_REGION = 0.45        # y-axes start within this share of the width from the left
Y_AXIS_MIN_HEIGHT = 0.12    # share of image height
RUN_START_SLACK_PX = 4      # an x-axis may start this far right of the y-axis
OVERSHOOT_MIN_PX = 8        # how far a y-line may run past the x-axis (tick at origin),
OVERSHOOT_SHARE = 0.025     # in pixels or as a share of image height
BELOW_END_PX = 3            # rows below the y-line end also searched for the x-axis
X_AXIS_MIN_WIDTH = 0.25     # share of image width
AXIS_SMEAR_COVER = 0.6      # a row this full above the x-axis still belongs to it
MAX_AXIS_PX = 20            # thickest y-axis line
SAME_AXIS_PX = 6            # line ends or baselines this close are one x-axis
LONG_LINE_SHARE = 0.9       # y-axis candidates at least this share of the longest go first
Y_AXIS_TRIES = 12           # candidates tried per x-axis

# measuring bars
MIN_BAR_PX = 1              # bars shorter than this (pixels) are ignored
MIN_BAR_PX_TURNED = 2       # a straightened x-axis leaves 1 px steps that are not bars
LINE_WIDTH_RANGE_PX = (2, 8)    # clip for the typical bar width
SINGLE_BAR_SLACK_PX = 2     # runs this much wider than a line are still one bar
BAR_TOP_SHARE = 0.8         # columns this tall (share of the run) locate the bar centre
FRAME_INSET_PX = 3          # right end of the plot skipped even without a frame
FRAME_COVER = 0.8           # a column this full is the right-hand frame
FRAME_END_PX = 2            # rows ignored at each end when testing for the frame
WOBBLE_PX = 1               # how far a tilted hairline may stray from its column
SAME_LINE_SHARE = 0.75      # rows fainter than this share of a bar are something else

# OCR
NUM_CFG = "--psm 11 -c tessedit_char_whitelist=0123456789."
TEXT_CFG = "--psm 11"
NUMBER_SCALE = 1.5          # upscale before reading numbers; larger misreads big images
RETRY_SCALES = (1.0, 3.0)   # tried only when the first pass cannot calibrate
HEADER_SCALE = 2.0          # upscale before reading header text

# x calibration
TICK_RE = re.compile(r"^\d{1,4}(\.\d{1,2})?$")    # peak labels have more decimals
MAX_MZ = 4000               # no axis in a small-molecule spectrum goes further
NEGATIVE_MZ_SLACK = 0.05    # share of MAX_MZ the left edge may extrapolate below zero
MZ_OVERSHOOT = 1.1          # factor by which the right edge may pass MAX_MZ
MIN_SUPPORT = 3             # agreeing points needed to trust a fitted line
MIN_FIT_SPAN_PX = 10        # points closer than this cannot define a slope
FIT_TOL_PX = 3.0            # a point agrees with a line within this many pixels,
FIT_TOL_SHARE = 0.004       # or this share of image width if larger
TICK_DEPTH = 0.045          # tick labels sit within this fraction of image width below the axis
MIN_CROP_PX = 40            # smallest tick crop depth
SIDE_MARGIN_PX = 40         # tick crop extends past the axis ends
TICK_ROW_PX = 2             # rows below the axis where tick marks are looked for
MAX_TICK_PX = 8             # widest tick mark
TICK_REACH_PX = 15.0        # a label snaps to a tick this close,
TICK_REACH_SHARE = 0.008    # or this share of image width if larger
BORROW_EDGE_PX = 8          # panels with edges this close share an x-axis

# printed peak labels
LABEL_RE = re.compile(r"^\d{2,4}\.\d{2,5}$")
LABEL_HEADROOM_PX = 40      # labels may sit above the top of the y-axis
SAME_TEXT_PX = 8            # readings this close are the same piece of text
LABEL_TOL_PX = 6            # a label belongs to a bar within this many pixels,
LABEL_TOL_MZ = 1.0          # or this much m/z if larger
REFIT_MIN_SPREAD = 0.25     # labels must span this share of the bars to refit m/z
REFIT_MAX_SLOPE_CHANGE = 0.03
STACK_TOL_PX = 1.5          # labels this close to a bar's own value share that bar
STACKED_HEIGHT = 0.5        # the extra peaks' height as a share of the bar, which only bounds it

# molecular formulas
ELEMENTS = frozenset("C H N O S P F Cl Br I Na K Si B Se".split())
MAX_ATOMS_PER_CARBON = 2    # a count above 2 x carbons + 8 is a misread digit string
MAX_ATOMS_EXTRA = 8


# --------------------------------------------------------------------------- data

@dataclass
class Panel:
    spectrum_id: str
    peaks: list[tuple[float, float]] = field(default_factory=list)
    header: dict[str, str] = field(default_factory=dict)
    plot_box_px: tuple[int, int, int, int] | None = None   # x0, y0, x1, y1 (y1 = x-axis)
    peak_px: list[tuple[int, int]] = field(default_factory=list)
    notes: str = ""


@dataclass
class Extracted:
    image: str
    panels: list[Panel]


@dataclass
class Axes:
    """One plot's axes, in straightened-image pixels."""
    x0: int             # left edge of the y-axis line
    x_in: int           # first column right of the y-axis line
    x1: int             # right end of the x-axis
    y0: int             # top of the y-axis
    base: int           # top edge of the x-axis line
    base_bottom: int    # first row below the x-axis line


@dataclass
class Calibration:
    """m/z = slope * x_px + offset."""
    slope: float
    offset: float
    support: int        # number of points agreeing with the line

    def mz(self, x: float) -> float:
        return self.slope * x + self.offset


# --------------------------------------------------------------------------- pixels

def load_rgb(path: Path) -> np.ndarray:
    """RGB array with any transparency flattened onto white."""
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return np.array(Image.alpha_composite(bg, im).convert("RGB"))


def ink_mask(rgb: np.ndarray) -> np.ndarray:
    """Dark or strongly coloured pixels. Light-grey leader lines are excluded on purpose."""
    gray = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY)
    saturation = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)[..., 1]
    # the second test keeps anti-aliased coloured lines, e.g. a half-tone red
    return (gray < DARK_GRAY) | ((saturation > COLOUR_SATURATION) & (gray < COLOUR_GRAY))


def estimate_skew(ink: np.ndarray) -> float:
    """Rotation in degrees (clockwise positive) that makes horizontal lines sharpest.

    For each trial angle the ink pixels are sheared back and counted per row;
    long lines that fall into a single row give the largest sum of squares.
    """
    ys, xs = np.nonzero(ink)
    if len(ys) == 0:
        return 0.0
    step = max(1, len(ys) // SKEW_SAMPLE)
    ys, xs = ys[::step], xs[::step]

    def sharpness(deg: float) -> float:
        rows = np.rint(ys - xs * np.tan(np.radians(deg))).astype(np.int64)
        counts = np.bincount(rows - rows.min()).astype(float)
        return float((counts ** 2).sum())

    coarse = max(np.arange(-MAX_SKEW_DEG, MAX_SKEW_DEG + 1e-9, SKEW_COARSE_DEG), key=sharpness)
    fine = max(np.arange(coarse - SKEW_COARSE_DEG, coarse + SKEW_COARSE_DEG + 1e-9, SKEW_FINE_DEG),
               key=sharpness)
    return float(fine) if sharpness(fine) > sharpness(0.0) else 0.0


def straighten(rgb: np.ndarray):
    """Undo a small rotation. Returns (rgb, ink, matrix mapping straightened -> original)."""
    ink = ink_mask(rgb)
    angle = estimate_skew(ink)
    if abs(angle) < SKEW_IGNORE_DEG:
        return rgb, ink, np.float32([[1, 0, 0], [0, 1, 0]])
    H, W = ink.shape
    M = cv2.getRotationMatrix2D((W / 2, H / 2), angle, 1.0)
    turned = cv2.warpAffine(rgb, M, (W, H), flags=cv2.INTER_CUBIC, borderValue=(255, 255, 255))
    # Rotate the mask itself so that 1 px bars do not fade below the ink threshold.
    soft = cv2.warpAffine(ink.astype(np.uint8) * 255, M, (W, H), flags=cv2.INTER_LINEAR)
    return turned, soft >= TURNED_INK_LEVEL, cv2.invertAffineTransform(M)


def to_original(points, inverse: np.ndarray) -> list[tuple[int, int]]:
    """Map straightened-image points back onto the input image."""
    if not points:
        return []
    pts = np.asarray(points, dtype=float)
    out = pts @ inverse[:, :2].T + inverse[:, 2]
    return [(int(round(x)), int(round(y))) for x, y in out]


def runs(v: np.ndarray):
    """Start/end (inclusive) of each run of True in a 1-D bool array."""
    d = np.diff(np.concatenate([[0], v.astype(np.int8), [0]]))
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))


# --------------------------------------------------------------------------- axes

def _row_len(ink: np.ndarray, y: int, x: int) -> int:
    """Length of the horizontal ink run that starts at (or just right of) column x."""
    for a, b in runs(ink[y, x:]):
        if a <= RUN_START_SLACK_PX:
            return b - a
    return 0


def _vertical_segments(ink: np.ndarray) -> list[tuple[int, int, int]]:
    """Long vertical lines in the left part of the image, as (x, top, bottom)."""
    H, W = ink.shape
    return [(x, y0, y1)
            for x in range(int(W * Y_AXIS_REGION))
            for y0, y1 in runs(ink[:, x])
            if y1 - y0 >= Y_AXIS_MIN_HEIGHT * H]


def _axes_from_y_line(ink: np.ndarray, x: int, y0: int, y1: int) -> Axes | None:
    """Find the x-axis that starts at the foot of a candidate y-axis."""
    H, W = ink.shape
    best = None
    overshoot = max(OVERSHOOT_MIN_PX, int(OVERSHOOT_SHARE * H))
    for y in range(max(0, y1 - overshoot), min(H, y1 + BELOW_END_PX)):
        length = _row_len(ink, y, x)
        if length and (best is None or length > best[1]):
            best = (y, length)
    if best is None or best[1] < X_AXIS_MIN_WIDTH * W:
        return None
    base, x_right = best[0], x + best[1]
    # walk up to the top edge of a thick (or slightly smeared) axis line
    while base > 0 and ink[base - 1, x:x_right].mean() > AXIS_SMEAR_COVER:
        base -= 1
    mid = (y0 + y1) // 2
    width = 1
    while width < MAX_AXIS_PX and x + width < W and ink[mid, x + width]:
        width += 1
    return Axes(x0=x, x_in=x + width, x1=x_right, y0=y0, base=base, base_bottom=best[0] + 1)


def find_panels(ink: np.ndarray) -> list[Axes]:
    """Each panel = a long vertical line (y-axis) meeting a long horizontal line (x-axis)."""
    # group vertical lines by the row they end on, which is the x-axis
    groups: list[list[tuple[int, int, int]]] = []
    for s in sorted(_vertical_segments(ink), key=lambda s: s[2]):
        if groups and abs(groups[-1][-1][2] - s[2]) <= SAME_AXIS_PX:
            groups[-1].append(s)
        else:
            groups.append([s])
    panels: list[Axes] = []
    for group in groups:
        # the longest, leftmost line of a group is the y-axis; fall back to the others
        longest = max(s[2] - s[1] for s in group)
        order = sorted(group, key=lambda s: (s[2] - s[1] < LONG_LINE_SHARE * longest, s[0]))
        for seg in order[:Y_AXIS_TRIES]:
            if axes := _axes_from_y_line(ink, *seg):
                panels.append(axes)
                break
    # one panel per baseline (a tall bar can look like a second y-axis)
    keep: list[Axes] = []
    for p in sorted(panels, key=lambda p: p.base):
        if not keep or abs(keep[-1].base - p.base) > SAME_AXIS_PX:
            keep.append(p)
        elif p.x0 < keep[-1].x0:                # the leftmost candidate is the real y-axis
            keep[-1] = p
    return keep


# --------------------------------------------------------------------------- bars

def _split_run(heights: np.ndarray, min_gap: int) -> list[float]:
    """Bar centres (offsets) inside one run of touching ink columns."""
    plateaus = []                                   # (height, centre) of each local maximum
    start = 0
    for i in range(1, len(heights) + 1):
        if i < len(heights) and heights[i] == heights[start]:
            continue
        left = heights[start - 1] if start else 0
        right = heights[i] if i < len(heights) else 0
        if heights[start] > left and heights[start] > right:
            plateaus.append((int(heights[start]), (start + i - 1) / 2))
        start = i
    chosen: list[float] = []
    for _, centre in sorted(plateaus, key=lambda p: (-p[0], p[1])):
        if all(abs(centre - c) >= min_gap for c in chosen):
            chosen.append(centre)
    return sorted(chosen)


def _plot_right_edge(ink: np.ndarray, p: Axes) -> int:
    """First column of the right-hand frame line (any thickness), or just inside the x-axis end."""
    x = p.x1 - FRAME_INSET_PX
    while x > p.x_in and ink[p.y0 + FRAME_END_PX:p.base - FRAME_END_PX, x - 1].mean() > FRAME_COVER:
        x -= 1
    return x


def darkness(rgb: np.ndarray) -> np.ndarray:
    """How far each pixel is from white (0..255); full for black and for pure colours."""
    return 255 - rgb.min(axis=2).astype(np.int16)


def _row_darkness(dark: np.ndarray, first: int, last: int, rows) -> np.ndarray:
    """Total darkness per row over a bar's columns and WOBBLE_PX either side."""
    return dark[rows, first - WOBBLE_PX:last + WOBBLE_PX + 1].sum(axis=-1)


def _wobble_height(dark: np.ndarray, ink: np.ndarray, first: int, last: int, p: Axes,
                   raw: int, line_dark: float) -> int:
    """Height of an isolated bar that wanders into a neighbouring column.

    A tilted, anti-aliased hairline steps sideways as it rises, but each row
    keeps about the same total darkness. The bar goes on while rows hold ink and
    stay close to the darker of its own traced part (raw rows) and line_dark,
    the panel's typical bar; single-row gaps are bridged. A leader line is
    fainter, so it is not climbed; neither is anything wider, such as text.
    """
    rows = slice(max(0, p.y0), p.base)
    left, right = first - WOBBLE_PX, last + WOBBLE_PX
    total = _row_darkness(dark, first, last, rows)[::-1]            # index 0 sits on the axis
    own = np.median(total[min(MIN_BAR_PX_TURNED, raw - 1):raw])
    core = ink[rows, left:right + 1].any(axis=1)[::-1]
    core &= total >= SAME_LINE_SHARE * max(own, line_dark)
    on = core.copy()
    on[1:-1] |= core[:-2] & core[2:]
    spill = (ink[rows, left - 1] | ink[rows, right + 1])[::-1]
    spill[:MIN_BAR_PX_TURNED] = False           # leftovers of the axis line are not spill
    on &= ~spill
    return len(on) if on.all() else int(on.argmin())


def find_bars(ink: np.ndarray, p: Axes, min_px: int = MIN_BAR_PX,
              dark: np.ndarray | None = None) -> list[tuple[float, int]]:
    """Columns of ink rising continuously from the x-axis, as (x_px, height_px).

    With the darkness image, tilted hairlines are followed into the next column.
    """
    xa, xb = p.x_in + 1, _plot_right_edge(ink, p)
    sub = ink[max(0, p.y0):p.base, xa:xb][::-1]             # flipped: row 0 sits on the axis
    if sub.size == 0:
        return []
    heights = np.where(sub.all(0), sub.shape[0], sub.argmin(0))
    spans = runs(heights >= min_px)
    if not spans:
        return []
    line_w = int(np.clip(np.median([b - a + 1 for a, b in spans]), *LINE_WIDTH_RANGE_PX))
    single_w = line_w + SINGLE_BAR_SLACK_PX
    line_dark = 0.0
    if dark is not None:        # what one bar's row looks like, just above the axis
        row = p.base - 1 - MIN_BAR_PX_TURNED
        line_dark = float(np.median([_row_darkness(dark, xa + a, xa + b, row)
                                     for a, b in spans if b - a + 1 <= single_w] or [0]))
    bars = []
    for a, b in spans:
        seg = heights[a:b + 1]
        if b - a + 1 <= single_w:                            # a single bar
            centre = float(np.flatnonzero(seg >= BAR_TOP_SHARE * seg.max()).mean())
            height = int(seg[int(centre)])
            if dark is not None:
                height = max(height, _wobble_height(dark, ink, xa + a, xa + b, p, height,
                                                    line_dark))
            bars.append((float(xa + a + centre), height))
        else:                                                # touching bars
            bars += [(float(xa + a + c), int(seg[int(c)])) for c in _split_run(seg, line_w)]
    return bars


# --------------------------------------------------------------------------- OCR helpers

def ocr_words(rgb: np.ndarray, box, cfg: str, scale: float = 3.0, rotate=None):
    """OCR a crop; returns [(text, cx, cy, conf)] in full-image pixel coordinates."""
    x0, y0, x1, y1 = [int(v) for v in box]
    x0, y0 = max(0, x0), max(0, y0)
    crop = rgb[y0:y1, x0:x1]
    if crop.size == 0:
        return []
    ch, cw = crop.shape[:2]
    if rotate is not None:
        crop = cv2.rotate(crop, rotate)
    g = cv2.cvtColor(crop, cv2.COLOR_RGB2GRAY)
    g = cv2.resize(g, None, fx=scale, fy=scale, interpolation=cv2.INTER_CUBIC)
    d = pytesseract.image_to_data(g, config=cfg, output_type=pytesseract.Output.DICT)
    out = []
    for t, left, top, w, h, conf in zip(d["text"], d["left"], d["top"], d["width"],
                                        d["height"], d["conf"]):
        t = t.strip()
        if not t:
            continue
        cx, cy = (left + w / 2) / scale, (top + h / 2) / scale
        if rotate == cv2.ROTATE_90_CLOCKWISE:                # rotated (x', y') -> original
            cx, cy = cy, ch - 1 - cx
        elif rotate == cv2.ROTATE_90_COUNTERCLOCKWISE:
            cx, cy = cw - 1 - cy, cx
        out.append((t, x0 + cx, y0 + cy, float(conf)))
    return out


# --------------------------------------------------------------------------- calibration

def robust_line(points, tol_px: float) -> Calibration | None:
    """Fit m/z against pixel, ignoring misread points.

    Tries the line through every pair, keeps the one that most points agree with
    to within tol_px pixels (ties: smallest error), then refits on those points.
    """
    if len(points) < 2:
        return None
    xs, vs = np.array(points, dtype=float).T
    best, best_key = None, None
    for i in range(len(xs)):
        for j in range(len(xs)):
            dx, dv = xs[j] - xs[i], vs[j] - vs[i]
            if dx < MIN_FIT_SPAN_PX or dv <= 0:
                continue
            slope = dv / dx
            err_px = np.abs(vs - (vs[i] + slope * (xs - xs[i]))) / slope
            inliers = err_px <= tol_px
            key = (int(inliers.sum()), -float(err_px[inliers].sum()))
            if best_key is None or key > best_key:
                best, best_key = inliers, key
    if best is None:
        return None
    slope, offset = np.polyfit(xs[best], vs[best], 1)
    return Calibration(float(slope), float(offset), int(best.sum()))


def _tolerance_px(width: int) -> float:
    return max(FIT_TOL_PX, FIT_TOL_SHARE * width)


def plausible(cal: Calibration | None, p: Axes) -> bool:
    """Does the line give a sensible m/z range across the plot?"""
    return (cal is not None and cal.mz(p.x0) >= -NEGATIVE_MZ_SLACK * MAX_MZ
            and 0 < cal.mz(p.x1) <= MZ_OVERSHOOT * MAX_MZ)


def _tick_points(rgb: np.ndarray, box, ticks: list[float], reach: float, scale: float):
    """(pixel, value) for each tick label, centred on its tick mark when one is near."""
    points = []
    for text, cx, _, _ in ocr_words(rgb, box, NUM_CFG, scale=scale):
        text = text.strip(".")
        if TICK_RE.match(text) and float(text) <= MAX_MZ:
            near = [t for t in ticks if abs(t - cx) <= reach]
            points.append((min(near, key=lambda t: abs(t - cx)) if near else cx, float(text)))
    return points


def calibrate_x(rgb: np.ndarray, ink: np.ndarray, p: Axes,
                floor: int | None = None) -> Calibration | None:
    """Calibrate from the tick labels printed under the x-axis.

    floor is the first row that belongs to something else (the next panel).
    Further OCR scales are tried only while fewer than three labels agree.
    """
    H, W = ink.shape
    y0 = p.base_bottom + 1
    # tick text grows with image width; a shallower crop cuts the digits in half
    depth = max(MIN_CROP_PX, int(TICK_DEPTH * W))
    box = (p.x0 - SIDE_MARGIN_PX, y0, p.x1 + SIDE_MARGIN_PX, min(floor or H, y0 + depth))
    row = ink[min(H - 1, y0 + TICK_ROW_PX), :]
    ticks = [(a + b) / 2 for a, b in runs(row) if b - a <= MAX_TICK_PX]
    best = None
    for scale in (NUMBER_SCALE, *RETRY_SCALES):
        points = _tick_points(rgb, box, ticks, max(TICK_REACH_PX, TICK_REACH_SHARE * W), scale)
        cal = robust_line(points, _tolerance_px(W))
        if plausible(cal, p) and (best is None or cal.support > best.support):
            best = cal
        if best is not None and best.support >= MIN_SUPPORT:
            break
    return best


def borrow_calibration(k: int, panels: list[Axes], cals: list) -> Calibration | None:
    """Stacked panels share an x-axis: use a panel with the same left and right edges."""
    p = panels[k]
    same = [c for c, q in zip(cals, panels)
            if c is not None and c.support >= MIN_SUPPORT
            and abs(q.x0 - p.x0) <= BORROW_EDGE_PX and abs(q.x1 - p.x1) <= BORROW_EDGE_PX]
    return max(same, key=lambda c: c.support) if same else None


# --------------------------------------------------------------------------- printed peak labels

def printed_labels(rgb: np.ndarray, p: Axes) -> list[tuple[float, float]]:
    """Decimal numbers printed inside the plot, upright or rotated, as (value, centre x).

    A piece of text seen by both the upright and the rotated pass is kept once.
    """
    box = (p.x_in + 2, max(0, p.y0 - LABEL_HEADROOM_PX), p.x1, p.base - 1)
    words = ocr_words(rgb, box, NUM_CFG, scale=NUMBER_SCALE)
    words += ocr_words(rgb, box, NUM_CFG, scale=NUMBER_SCALE, rotate=cv2.ROTATE_90_CLOCKWISE)
    found: list[tuple[float, float, float]] = []
    for text, cx, cy, _ in words:
        text = text.strip(".")
        if LABEL_RE.match(text) and all(
                abs(cx - x) > SAME_TEXT_PX or abs(cy - y) > SAME_TEXT_PX for _, x, y in found):
            found.append((float(text), cx, cy))
    return [(value, cx) for value, cx, _ in found]


def match_labels(bars_x: list[float], values: list[float], cal: Calibration) -> dict[int, float]:
    """Pair each printed value with at most one bar, closest pairs first."""
    tol = max(LABEL_TOL_MZ, abs(cal.slope) * LABEL_TOL_PX)
    pairs = sorted((abs(cal.mz(x) - v), i, v)
                   for i, x in enumerate(bars_x) for v in set(values))
    matched: dict[int, float] = {}
    used: set[float] = set()
    for dist, i, v in pairs:
        if dist > tol:
            break
        if i not in matched and v not in used:
            matched[i] = v
            used.add(v)
    return matched


def hidden_peaks(bars_x: list[float], values: list[float], matched: dict[int, float],
                 cal: Calibration) -> list[tuple[int, float]]:
    """Printed values left over after matching: peaks drawn on top of another bar.

    Peaks about a pixel apart share one bar but are each labelled, so a leftover
    value within STACK_TOL_PX of a bar's own value belongs to that bar. Anything
    further away is not given a borrowed height. Returns (bar index, value).
    """
    tol = abs(cal.slope) * STACK_TOL_PX
    extra = []
    for v in sorted(set(values) - set(matched.values())):
        nearest = min(((abs(own - v), i) for i, own in matched.items()), default=None)
        if nearest and nearest[0] <= tol:
            extra.append((nearest[1], v))
    return extra


def refit_from_labels(bars_x: list[float], matched: dict[int, float], cal: Calibration,
                      width: int) -> Calibration:
    """Printed values are far more precise than tick positions, so refit on them if possible."""
    points = [(bars_x[i], v) for i, v in matched.items()]
    if len(points) < MIN_SUPPORT:
        return cal
    new = robust_line(points, _tolerance_px(width) / 2)
    if new is None or new.support < MIN_SUPPORT:
        return cal
    agreeing = [x for x, v in points if abs(new.mz(x) - v) <= abs(new.slope) * _tolerance_px(width)]
    wide = np.ptp(agreeing) >= REFIT_MIN_SPREAD * (max(bars_x) - min(bars_x))
    close = abs(new.slope / cal.slope - 1) < REFIT_MAX_SLOPE_CHANGE
    return new if wide and close else cal


# --------------------------------------------------------------------------- header

def _split_zero_as_oxygen(element: str, digits: str, limit: int):
    """[(element, count text)] for one element, reading a misread '0' as oxygen.

    A count cannot start with 0 or exceed limit; where it would, one of its zeros
    is really the letter O. Returns None when no reading is possible.
    """
    if not digits or (digits[0] != "0" and int(digits) <= limit):
        return [(element, digits)]
    if digits[0] == "0":
        tail = _split_zero_as_oxygen("O", digits[1:], limit)
        return None if tail is None else [(element, ""), *tail]
    for i in range(len(digits) - 1, 0, -1):         # prefer the longest first count
        left, right = digits[:i], digits[i + 1:]
        if digits[i] == "0" and int(left) <= limit and not right.startswith("0"):
            tail = _split_zero_as_oxygen("O", right, limit)
            if tail is not None:
                return [(element, left), *tail]
    return None


def fix_formula(tok: str) -> str | None:
    """Repair the usual OCR confusions in a molecular formula.

    Returns None rather than a formula no molecule could have.
    """
    tok = tok.replace("CI", "Cl").replace("Ci", "Cl")
    m = re.fullmatch(r"C([1-9]\d*)((?:[A-Z][a-z]?\d*)+)([+-]?)", tok)
    if not m:
        return None
    carbons, body, charge = int(m[1]), m[2], m[3]
    limit = MAX_ATOMS_PER_CARBON * carbons + MAX_ATOMS_EXTRA
    parts = []
    for element, digits in re.findall(r"([A-Z][a-z]?)(\d*)", body):
        split = _split_zero_as_oxygen(element, digits, limit)
        if split is None:
            return None
        parts += split
    counts = {element: int(digits or 1) for element, digits in parts}
    if len(counts) != len(parts) or "C" in counts or not counts.keys() <= ELEMENTS:
        return None
    if "H" not in counts:
        return None
    # valence limit: hydrogens and halogens fill at most the open bonds, plus one for an ion
    max_h = 2 * carbons + 2 + counts.get("N", 0) + counts.get("P", 0) + 1
    if sum(counts.get(e, 0) for e in ("H", "F", "Cl", "Br", "I")) > max_h:
        return None
    return f"C{m[1]}" + "".join(element + digits for element, digits in parts) + charge


def read_header(text: str) -> dict[str, str]:
    """Pick the printed metadata fields out of OCR text."""
    t = text.replace("}", "]").replace("{", "[")
    hdr: dict[str, str] = {}
    # OCR often reads the capital I of "ESI" and "Ion" as l, 1 or |
    if m := re.search(r"([+-])\s?ES[Il1|]|([+-])\s?MS2|ES([+-])|ES[Il1|]\s?([+-])", t):
        sign = next(g for g in m.groups() if g)
        hdr["IONMODE"] = "positive" if sign == "+" else "negative"
    elif re.search(r"\bpositive\b", t, re.I):
        hdr["IONMODE"] = "positive"
    elif re.search(r"\bnegative\b", t, re.I):
        hdr["IONMODE"] = "negative"
    for pat in (r"Product\s+[Il1|]on\s*\((\d+\.\d+)\)",r"MS2\s*\((\d+\.\d+)\)", r"MS2\s+(\d+\.\d+)",
                r"Precursor[^0-9]{0,12}(\d+\.\d+)", r"(\d+\.\d+)\s*\[M[^\]]{0,10}\]"):
        if m := re.search(pat, t, re.I):
            hdr["PEPMASS"] = m.group(1)
            break
    if m := re.search(r"\[M[^\]\s]{0,12}\]\s?[+-]?", t):
        add = m.group(0).replace(" ", "")
        hdr["ADDUCT"] = add
        hdr.setdefault("IONMODE", "negative" if add.endswith("-") else "positive")
    if m := re.search(r"\bN?CE\s?:?\s?(\d+(?:\.\d+)?)", t) or re.search(r"(\d+(?:\.\d+)?)\s?eV", t):
        hdr["COLLISION_ENERGY"] = str(float(m.group(1)))
    if m := re.search(r"Orbitrap|Q-?TOF|Ion\s?Trap", t, re.I):
        hdr["INSTRUMENT_TYPE"] = m.group(0).lower().replace("-", "").replace(" ", "")
    for tok in re.findall(r"\bC\d+H[0-9A-Za-z]+", t):
        if f := fix_formula(tok):
            hdr["FORMULA"] = f
            break
    return hdr


def header_text(rgb: np.ndarray, top: int, bottom: int) -> str:
    """All text between two rows, read upright and rotated."""
    box = (0, top, rgb.shape[1], bottom)
    words = ocr_words(rgb, box, TEXT_CFG, scale=HEADER_SCALE)
    words += ocr_words(rgb, box, TEXT_CFG, scale=HEADER_SCALE, rotate=cv2.ROTATE_90_CLOCKWISE)
    return " ".join(w for w, *_ in words)


# --------------------------------------------------------------------------- one image

def read_peaks(rgb: np.ndarray, p: Axes, cal: Calibration | None, panel: Panel,
               bars: list[tuple[float, int]]):
    """Fill panel.peaks; returns the matching bar-top pixels in the straightened image."""
    if not bars:
        panel.notes = "no bars found"
        return []
    xs = [x for x, _ in bars]
    labels = printed_labels(rgb, p)
    if cal is None or cal.support < MIN_SUPPORT:
        # last resort: a printed value usually sits directly above its bar
        from_labels = robust_line([(cx, v) for v, cx in labels], _tolerance_px(rgb.shape[1]))
        if from_labels and from_labels.support >= MIN_SUPPORT and plausible(from_labels, p):
            cal = from_labels
            panel.notes = "x calibration from peak labels"
    if cal is None:
        panel.notes = "no x calibration"
        return []
    if cal.support < MIN_SUPPORT:
        panel.notes = "weak x calibration: only two points agree"
    values = [v for v, _ in labels]
    cal = refit_from_labels(xs, match_labels(xs, values, cal), cal, rgb.shape[1])
    matched = match_labels(xs, values, cal)
    tallest = max(h for _, h in bars)           # never the axis maximum: axes overshoot
    # (m/z, bar index, share of that bar's height)
    found = [(matched.get(i, cal.mz(x)), i, 1.0) for i, x in enumerate(xs)]
    found += [(v, i, STACKED_HEIGHT) for i, v in hidden_peaks(xs, values, matched, cal)]
    rows = sorted((mz, share * bars[i][1] / tallest, xs[i], p.base - bars[i][1])
                  for mz, i, share in found)
    panel.peaks = [(round(float(mz), 4), round(float(inten), 4)) for mz, inten, _, _ in rows]
    return [(x, y) for _, _, x, y in rows]


def extract(path: Path) -> Extracted:
    """Read every panel of one image."""
    rgb, ink, inverse = straighten(load_rgb(path))
    turned = inverse[0, 1] != 0
    min_px = MIN_BAR_PX_TURNED if turned else MIN_BAR_PX
    found = find_panels(ink)
    if not found:
        return Extracted(path.name, [Panel(path.stem, notes="no axes found")])
    dark = darkness(rgb)
    floors = [q.y0 - 2 for q in found[1:]] + [ink.shape[0]]
    cals = [calibrate_x(rgb, ink, p, floor) for p, floor in zip(found, floors)]
    panels = []
    for k, p in enumerate(found):
        sid = path.stem if len(found) == 1 else path.stem + string.ascii_lowercase[k]
        panel = Panel(sid)
        cal = cals[k]
        if cal is None or cal.support < MIN_SUPPORT:
            if shared := borrow_calibration(k, found, cals):
                cal = shared
                panel.notes = "x calibration borrowed from another panel"
        tops = read_peaks(rgb, p, cal, panel, find_bars(ink, p, min_px, dark))
        corners = to_original([(p.x0, p.y0), (p.x1, p.base)], inverse)
        panel.plot_box_px = (*corners[0], *corners[1])
        panel.peak_px = to_original(tops, inverse)
        # header text: this panel's area (the first panel also gets everything above it)
        top = 0 if k == 0 else found[k - 1].base_bottom + 2
        panel.header = read_header(header_text(rgb, top, p.base))
        panels.append(panel)
    return Extracted(path.name, panels)


# --------------------------------------------------------------------------- outputs

def write_json(e: Extracted, out: Path = OUT) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{Path(e.image).stem}.json").write_text(json.dumps(asdict(e)))


def load_all(out: Path = OUT):
    for f in sorted(out.glob("*.json")):
        raw = json.loads(f.read_text())
        yield Extracted(raw["image"], [Panel(**p) for p in raw["panels"]])


HEADER_ORDER = ("PEPMASS", "CHARGE", "IONMODE", "ADDUCT", "COLLISION_ENERGY",
                "INSTRUMENT_TYPE", "FORMULA")


def write_mgf(items, path: Path = MGF) -> int:
    """Write one block per panel that has peaks or header fields."""
    blocks = []
    for e in items:
        for p in e.panels:
            if not p.peaks and not p.header:
                continue
            lines = ["BEGIN IONS", f"TITLE={p.spectrum_id}"]
            lines += [f"{k}={p.header[k]}" for k in HEADER_ORDER if p.header.get(k)]
            lines += [f"{mz:.4f} {i:.4f}" for mz, i in p.peaks]
            lines.append("END IONS")
            blocks.append("\n".join(lines))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n\n".join(blocks) + "\n")
    return len(blocks)


def summarise(items: list[Extracted]) -> str:
    """Aggregate diagnostics: counts only, never peak values."""
    calibrated = sum(any(p.peaks for p in e.panels) for e in items)
    panels = [p for e in items for p in e.panels]
    reasons = Counter(p.notes.split(":")[0] or "unexplained" for p in panels if not p.peaks)
    per_image = Counter(len(e.panels) for e in items)
    failed = [f"{Path(e.image).stem} ({'; '.join(sorted({p.notes for p in e.panels}))})"
              for e in items if not any(p.peaks for p in e.panels)]
    lines = [
        f"images with >=1 calibrated panel: {calibrated}/{len(items)} "
        f"({calibrated / max(1, len(items)):.1%})",
        f"panels: {len(panels)}, empty: {sum(not p.peaks for p in panels)} {dict(reasons)}",
        f"panels per image: {dict(sorted(per_image.items()))}",
        f"images with no peaks: {', '.join(failed) or 'none'}",
    ]
    return "\n".join(lines)


def _job(path: str) -> Extracted:
    try:
        return extract(Path(path))
    except Exception as exc:                          # never lose a whole run to one bad image
        return Extracted(Path(path).name, [Panel(Path(path).stem, notes=f"failed: {exc!r}")])


# --------------------------------------------------------------------------- guards

def choose_outputs(folder: Path, out: Path | None, mgf: Path | None) -> tuple[Path, Path]:
    """Where to write. Only a run on the real images may touch the real results.

    Example files share ids with real images, so another folder needs its own
    --out and --mgf, both outside the protected folders.
    """
    if folder.resolve() == IMAGES.resolve():
        return out or OUT, mgf or MGF
    if out is None or mgf is None:
        raise ValueError(f"--dir is not {IMAGES}: give both --out and --mgf")
    protected = [p.resolve() for p in (MGF.parent, OUT)]
    for path in (out.resolve(), mgf.resolve()):
        if any(path == p or p in path.parents for p in protected):
            raise ValueError(f"--dir is not {IMAGES}: refusing to write inside "
                             f"{MGF.parent}/ or {OUT}/")
    return out, mgf


def require_tesseract() -> None:
    """Fail early: without the binary every image would come out empty."""
    try:
        pytesseract.get_tesseract_version()
    except (pytesseract.TesseractNotFoundError, SystemExit) as exc:
        raise ValueError("Tesseract is not installed or not on PATH "
                         "(macOS: brew install tesseract)") from exc


def check_results(done: list[Extracted]) -> None:
    """Write nothing when most of the processed images gave no peaks.

    A run on a few images, or one that writes a smaller MGF than before, is fine.
    """
    if not done:
        raise ValueError("no images to process")
    failed = sum(not any(p.peaks for p in e.panels) for e in done)
    if failed > MAX_FAILED_SHARE * len(done):
        raise ValueError(f"{failed} of {len(done)} images gave no peaks "
                         f"(more than {MAX_FAILED_SHARE:.0%}); nothing was written")


# --------------------------------------------------------------------------- command line

def _parse_args(argv) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*", help="image ids, e.g. 0001 0578 (default: all)")
    ap.add_argument("--dir", type=Path, default=IMAGES, help="folder of images")
    ap.add_argument("--out", type=Path, help=f"folder for JSON files (default: {OUT})")
    ap.add_argument("--mgf", type=Path, help=f"MGF file to write (default: {MGF})")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    return ap.parse_args(argv)


def _extract_all(files: list[Path], workers: int) -> list[Extracted]:
    done = []
    with ProcessPoolExecutor(workers) as pool:
        for n, e in enumerate(pool.map(_job, map(str, files)), 1):
            done.append(e)
            if n % 100 == 0 or n == len(files):
                print(f"{n}/{len(files)} images", flush=True)
    return done


def _run(args: argparse.Namespace) -> None:
    out, mgf = choose_outputs(args.dir, args.out, args.mgf)
    require_tesseract()
    files = sorted(f for f in args.dir.iterdir() if f.suffix.lower() in IMAGE_SUFFIXES)
    if args.ids:
        files = [f for f in files if f.stem in set(args.ids)]
    start = time.time()
    done = _extract_all(files, args.workers)
    elapsed = time.time() - start
    print(summarise(done))
    print(f"{elapsed:.0f} s, {elapsed / max(1, len(files)):.2f} s per image (wall clock)")
    # a run on chosen ids updates those images and keeps the earlier results for the rest
    merged = {e.image: e for e in load_all(out)} if args.ids else {}
    merged.update({e.image: e for e in done})
    check_results(done)
    for e in done:
        write_json(e, out)
    count = write_mgf([merged[name] for name in sorted(merged)], mgf)
    print(f"wrote {count} spectra to {mgf}")


def main(argv=None) -> int:
    """Run the extractor; returns the process exit status."""
    try:
        _run(_parse_args(argv))
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
