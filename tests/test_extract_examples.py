"""Golden test on the invented example images (safe to share).

Peaks are scored against the example MGF. Header expectations are what is actually
printed on each picture; the example MGF also lists fields that are not.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from PIL import Image

from biohack import extract as ex
from biohack.library import read_mgf
from biohack.score_extraction import match

EXAMPLES = Path(__file__).parent.parent / "submission_files/example_submission_files"
IMAGES = sorted((EXAMPLES / "example_spectra").glob("*.png"))
ROTATED = Path("outputs/synthetic_tests/rotated_examples")
MIN_RECALL = 0.85           # milestone 1 acceptance line (PLAN.md)
MIN_PRECISION = 0.85

PRINTED_HEADERS = {
    "0001": {"IONMODE": "positive", "PEPMASS": "195.0877", "COLLISION_ENERGY": "35.0",
             "FORMULA": "C8H10N4O2"},
    "0002": {},
    "0003": {"FORMULA": "C8H8O3"},
    "0004a": {},
    "0004b": {},
    "0004c": {"IONMODE": "negative", "PEPMASS": "137.0244", "ADDUCT": "[M-H]-",
              "COLLISION_ENERGY": "40.0"},
    "0005": {"IONMODE": "negative", "PEPMASS": "271.0612", "COLLISION_ENERGY": "30.0"},
    "0006": {"IONMODE": "positive", "PEPMASS": "295.1288"},
}


def run(paths) -> dict:
    return {p.spectrum_id: p for path in paths for p in ex.extract(path).panels}


def recall_precision(panels: dict) -> tuple[float, float]:
    found = true = predicted = 0
    for spectrum in read_mgf(EXAMPLES / "spectra.mgf"):
        truth = np.c_[spectrum.mz, spectrum.intensity]
        panel = panels.get(spectrum.meta["TITLE"])
        pred = np.array(panel.peaks if panel else [], dtype=float).reshape(-1, 2)
        found += len(match(pred, truth, 0.5))
        true += len(truth)
        predicted += len(pred)
    return found / true, found / max(1, predicted)


@pytest.fixture(scope="module")
def panels():
    return run(IMAGES)


def test_spectrum_ids(panels):
    assert sorted(panels) == sorted(PRINTED_HEADERS)


def test_peaks(panels):
    recall, precision = recall_precision(panels)
    assert recall >= MIN_RECALL, f"recall {recall:.1%}"
    assert precision >= MIN_PRECISION, f"precision {precision:.1%}"


@pytest.mark.parametrize("spectrum_id", PRINTED_HEADERS)
def test_printed_header(panels, spectrum_id):
    assert panels[spectrum_id].header == PRINTED_HEADERS[spectrum_id]


def rotate(path: Path, degrees: float) -> Path:
    image = Image.open(path).convert("RGBA")
    white = Image.new("RGBA", image.size, (255, 255, 255, 255))
    turned = Image.alpha_composite(white, image).rotate(
        degrees, resample=Image.BICUBIC, expand=True, fillcolor=(255, 255, 255, 255))
    out = ROTATED / f"{degrees:+.1f}" / path.name
    out.parent.mkdir(parents=True, exist_ok=True)
    turned.convert("RGB").save(out)
    return out


@pytest.mark.parametrize("degrees", [-1.5, -1.2, -0.5, 0.6, 1.0, 1.5, 2.0, 3.0])
def test_peaks_when_rotated(degrees):
    recall, precision = recall_precision(run([rotate(p, degrees) for p in IMAGES]))
    assert recall >= MIN_RECALL, f"recall {recall:.1%}, precision {precision:.1%}"
    assert precision >= MIN_PRECISION, f"precision {precision:.1%}"
