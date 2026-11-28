"""Draw spectrum charts from random, made-up spectra, so every true value is known.

Nothing here reads the challenge data. `render(style, seed, name)` writes one image
and returns its truth: one `TruthPanel` per plot, top to bottom.
"""
from __future__ import annotations

import io
import string
from dataclasses import dataclass, field, replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402
from PIL import Image  # noqa: E402

OUT = Path("outputs/synthetic_tests")
DPI = 100
LEADER_GREY = "#c4c4c4"


@dataclass(frozen=True)
class Style:
    width: int = 1500
    panel_height: int = 650
    panels: int = 1
    color: str = "black"
    bar_px: float = 2
    framed: bool = True
    frame_px: float = 2
    yaxis: str = "percent"              # or "counts"
    xmin: float = 50
    xmax: float = 450
    tick_step: float = 50
    tick_format: str = "{:.0f}"
    tick_dir: str = "out"
    ticks_every_panel: bool = False
    n_peaks: int = 12
    min_gap_px: float = 14              # closest two bars, in image pixels
    min_intensity: float = 0.04
    labels: str | None = None           # None, "upright" or "rotated"
    n_labels: int = 4
    leaders: bool = False
    cluster: int = 0                    # this many labelled peaks drawn on one bar
    cluster_upright: bool = False       # their labels upright, one above another
    header: tuple[str, ...] = ()        # lines of header text on the top panel
    header_place: str = "above"         # or "inside"
    fields: dict = field(default_factory=dict)      # what a reader should report
    transparent: bool = False
    jpeg_quality: int | None = None
    rotate: float = 0.0                 # degrees, counter-clockwise
    supersample: int = 1                # >1: rotate a large render, then shrink (one resampling)

    def but(self, **changes) -> "Style":
        return replace(self, **changes)


@dataclass
class TruthPanel:
    spectrum_id: str
    peaks: np.ndarray                   # (m/z, relative intensity), sorted by m/z
    header: dict


def _random_peaks(rng, st: Style, plot_px: float) -> tuple[np.ndarray, np.ndarray]:
    """m/z and intensity of drawn bars, at least min_gap_px apart."""
    per_mz = plot_px / (st.xmax - st.xmin)
    lo = st.xmin + 0.10 * (st.xmax - st.xmin)       # leave room for the panel letter
    hi = st.xmax - 0.06 * (st.xmax - st.xmin)
    chosen: list[float] = []
    for _ in range(20_000):
        if len(chosen) == st.n_peaks:
            break
        candidate = rng.uniform(lo, hi)
        if all(abs(candidate - c) * per_mz >= st.min_gap_px for c in chosen):
            chosen.append(candidate)
    mz = np.sort(np.round(chosen, 4))
    inten = np.exp(rng.uniform(np.log(st.min_intensity), np.log(0.9), len(mz)))
    inten[rng.integers(len(mz))] = 1.0
    return mz, inten


def _labelled(st: Style, mz, inten, per_mz: float, fs: float) -> list[int]:
    """Indices of peaks to label, tallest first, far enough apart not to overlap."""
    room = (9 * 0.62 if st.labels == "upright" else 2.2) * fs
    chosen: list[int] = []
    for i in np.argsort(-inten):
        if len(chosen) == st.n_labels:
            break
        if all(abs(mz[i] - mz[j]) * per_mz > room for j in chosen):
            chosen.append(int(i))
    return chosen


def _draw(st: Style, seed: int, scale: int):
    rng = np.random.default_rng(seed)
    width, panel_h = st.width * scale, st.panel_height * scale
    fs = max(0.0155 * st.width, 15) * scale         # font size in pixels
    pt = 72 / DPI                                   # points per pixel
    top = int(fs * (1.8 * len(st.header) + 1.2))
    gap = int(fs * (3.0 if st.ticks_every_panel else 1.2))
    bottom = int(fs * 4.2)
    height = top + st.panels * panel_h + (st.panels - 1) * gap + bottom
    left, right = int(fs * 4.5), width - int(fs * 2.5)
    plot_w = right - left

    fig = plt.figure(figsize=(width / DPI, height / DPI), dpi=DPI)
    truth = []
    for k in range(st.panels):
        y_top = top + k * (panel_h + gap)
        ax = fig.add_axes([left / width, 1 - (y_top + panel_h) / height,
                           plot_w / width, panel_h / height])
        mz, inten = _random_peaks(rng, st, plot_w / scale)
        full = 4200.0 if st.yaxis == "counts" else 100.0
        per_mz = plot_w / (st.xmax - st.xmin)

        ax.vlines(mz, 0, inten * full, colors=st.color, linewidth=st.bar_px * scale * pt)
        ax.set_xlim(st.xmin, st.xmax)
        ax.set_ylim(0, 1.45 * full)

        ticks = np.arange(np.ceil(st.xmin / st.tick_step), np.floor(st.xmax / st.tick_step) + 1)
        ax.set_xticks(ticks * st.tick_step)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: st.tick_format.format(v)))
        show = st.ticks_every_panel or k == st.panels - 1
        ax.tick_params(axis="both", direction=st.tick_dir, width=st.frame_px * scale * pt,
                       length=0.5 * fs * pt, labelsize=fs * pt, pad=0.2 * fs * pt)
        ax.tick_params(axis="x", labelbottom=show)
        ax.set_yticks(np.array([0, 0.25, 0.5, 0.75, 1.0]) * full)
        if st.yaxis == "counts":
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1000:.1f}"))
            if k == 0:
                ax.text(0.004, 1.01, r"x10$^3$", transform=ax.transAxes, fontsize=fs * pt,
                        va="bottom", ha="left")
        for side, spine in ax.spines.items():
            spine.set_linewidth(st.frame_px * scale * pt)
            spine.set_visible(st.framed or side in ("left", "bottom"))
        if show:
            ax.set_xlabel("m/z", fontsize=fs * pt, labelpad=0.2 * fs * pt)

        extra: list[float] = []
        if st.cluster:                      # several peaks within a fraction of a pixel
            j = int(np.argmax(inten))
            extra = [round(float(mz[j]) + 0.021 * n, 4) for n in range(1, st.cluster)]
            for n, value in enumerate([float(mz[j])] + extra):
                if st.cluster_upright:
                    ax.text(value, 1.04 * full + n * 1.5 * fs / panel_h * 1.45 * full,
                            f"{value:.4f}", ha="center", va="bottom", fontsize=fs * pt)
                else:       # side by side, reading upwards, just above the shared bar
                    ax.text(value + (n - (st.cluster - 1) / 2) * 1.5 * fs / per_mz, 1.04 * full,
                            f"{value:.4f}", rotation=90, ha="center", va="bottom",
                            fontsize=fs * pt)
        elif st.labels:
            for i in _labelled(st, mz, inten, per_mz, fs):
                level = inten[i] + 0.04
                half = (4.5 * 0.62 if st.labels == "upright" else 0.8) * fs / per_mz
                level = max(level, inten[np.abs(mz - mz[i]) <= half + 2 / per_mz].max() + 0.04)
                if st.leaders:
                    level = max(level, inten[i] + 0.12)
                    ax.plot([mz[i], mz[i]], [(inten[i] + 0.012) * full, (level - 0.012) * full],
                            color=LEADER_GREY, linewidth=scale * pt, solid_capstyle="butt")
                ax.text(mz[i], level * full, f"{mz[i]:.4f}",
                        rotation=90 if st.labels == "rotated" else 0,
                        ha="center", va="bottom", fontsize=fs * pt)

        if st.panels > 1:
            ax.text(0.012, 0.80, string.ascii_lowercase[k], transform=ax.transAxes,
                    fontsize=1.4 * fs * pt, fontweight="bold")
        if k == 0:
            for n, text in enumerate(st.header):
                if st.header_place == "above":
                    fig.text(right / width, 1 - (0.6 + 1.8 * n) * fs / height, text,
                             ha="right", va="top", fontsize=fs * pt)
                else:
                    ax.text(0.993, 0.985 - 1.6 * n * fs / panel_h, text, transform=ax.transAxes,
                            ha="right", va="top", fontsize=fs * pt)

        all_mz = np.concatenate([mz, extra])
        all_int = np.concatenate([inten, np.ones(len(extra))])
        order = np.argsort(all_mz)
        truth.append((np.c_[all_mz[order], all_int[order]], dict(st.fields) if k == 0 else {}))

    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=DPI, transparent=st.transparent)
    plt.close(fig)
    buffer.seek(0)
    return Image.open(buffer).convert("RGBA"), truth


def render(st: Style, seed: int, name: str, folder: Path = OUT) -> tuple[Path, list[TruthPanel]]:
    scale = max(1, st.supersample)
    image, drawn = _draw(st, seed, scale)
    if st.rotate:
        fill = (0, 0, 0, 0) if st.transparent else (255, 255, 255, 255)
        image = image.rotate(st.rotate, resample=Image.BICUBIC, expand=True, fillcolor=fill)
    if scale > 1:
        image = image.resize((image.width // scale, image.height // scale), Image.LANCZOS)
    folder.mkdir(parents=True, exist_ok=True)
    if st.jpeg_quality is not None:
        path = folder / f"{name}.jpg"
        white = Image.new("RGBA", image.size, (255, 255, 255, 255))
        Image.alpha_composite(white, image).convert("RGB").save(path, quality=st.jpeg_quality)
    else:
        path = folder / f"{name}.png"
        image.save(path)
    truth = [TruthPanel(name if st.panels == 1 else name + string.ascii_lowercase[k], peaks, hdr)
             for k, (peaks, hdr) in enumerate(drawn)]
    return path, truth
