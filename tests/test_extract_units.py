"""Unit tests for the pure functions in biohack.extract. All inputs are made up."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from biohack import extract as ex


# ---------------------------------------------------------------- run detection

@pytest.mark.parametrize("bits, expected", [
    ("", []),
    ("0000", []),
    ("1111", [(0, 3)]),
    ("0110", [(1, 2)]),
    ("1001", [(0, 0), (3, 3)]),
    ("101101", [(0, 0), (2, 3), (5, 5)]),
])
def test_runs(bits, expected):
    got = ex.runs(np.array([c == "1" for c in bits], dtype=bool))
    assert [(int(a), int(b)) for a, b in got] == expected


# ---------------------------------------------------------------- robust line

def line(xs, slope=0.25, offset=40.0):
    return [(float(x), slope * x + offset) for x in xs]


def test_line_exact():
    cal = ex.robust_line(line(range(100, 1000, 100)), tol_px=3)
    assert cal.slope == pytest.approx(0.25)
    assert cal.offset == pytest.approx(40.0)
    assert cal.support == 9


def test_line_ignores_outliers():
    points = line(range(100, 1000, 100)) + [(150.0, 900.0), (450.0, 7.0), (820.0, 20.0)]
    cal = ex.robust_line(points, tol_px=3)
    assert (cal.slope, cal.offset) == pytest.approx((0.25, 40.0))
    assert cal.support == 9


def test_line_tolerates_pixel_jitter():
    rng = np.random.default_rng(0)
    points = [(x + rng.uniform(-1, 1), v) for x, v in line(range(100, 1500, 100))]
    cal = ex.robust_line(points, tol_px=3)
    assert cal.slope == pytest.approx(0.25, rel=0.005)
    assert cal.support == 14


@pytest.mark.parametrize("points", [
    [],
    [(10.0, 50.0)],
    [(10.0, 50.0), (10.0, 100.0)],          # same pixel
    [(10.0, 50.0), (15.0, 100.0)],          # closer than 10 px
    [(10.0, 50.0), (200.0, 50.0)],          # same value
])
def test_line_too_few_usable_points(points):
    assert ex.robust_line(points, tol_px=3) is None


def test_line_two_points():
    assert ex.robust_line(line([100, 500]), tol_px=3).support == 2


def test_line_reversed_axis_is_rejected():
    assert ex.robust_line([(100.0, 400.0), (200.0, 300.0), (300.0, 200.0)], tol_px=3) is None


def test_line_point_order_does_not_matter():
    points = line(range(100, 1000, 100))
    assert ex.robust_line(points[::-1], 3).slope == pytest.approx(ex.robust_line(points, 3).slope)


def test_plausible():
    axes = ex.Axes(x0=100, x_in=102, x1=1100, y0=10, base=500, base_bottom=502)
    assert ex.plausible(ex.Calibration(0.4, 0.0, 5), axes)
    assert not ex.plausible(None, axes)
    assert not ex.plausible(ex.Calibration(10.0, 0.0, 5), axes)     # past MAX_MZ
    assert not ex.plausible(ex.Calibration(0.4, -900.0, 5), axes)   # strongly negative


def test_borrow_calibration_needs_same_extent_and_support():
    a = ex.Axes(100, 102, 1100, 0, 300, 302)
    b = ex.Axes(101, 103, 1099, 320, 600, 602)
    narrow = ex.Axes(100, 102, 700, 620, 900, 902)
    good = ex.Calibration(0.4, 0.0, 6)
    weak = ex.Calibration(0.9, 0.0, 2)
    assert ex.borrow_calibration(0, [a, b], [None, good]) is good
    assert ex.borrow_calibration(0, [a, b], [None, weak]) is None
    assert ex.borrow_calibration(0, [a, narrow], [None, good]) is None


# ---------------------------------------------------------------- label matching

def test_match_labels_one_bar_each_closest_first():
    cal = ex.Calibration(0.25, 0.0, 5)                  # bar x=400 -> 100.0
    got = ex.match_labels([400.0, 404.0], [100.02, 101.01], cal)
    assert got == {0: 100.02, 1: 101.01}


def test_match_labels_ignores_far_values():
    assert ex.match_labels([400.0], [150.0], ex.Calibration(0.25, 0.0, 5)) == {}


@pytest.mark.parametrize("values", [
    [100.01, 100.03],
    [100.01, 100.03, 100.05],
    [100.01, 100.03, 100.05, 100.07],
])
def test_several_labels_over_one_bar_become_separate_peaks(values):
    cal = ex.Calibration(0.25, 0.0, 5)
    bars = [400.0, 800.0]
    matched = ex.match_labels(bars, values, cal)
    extra = ex.hidden_peaks(bars, values, matched, cal)
    assert sorted([*matched.values(), *(v for _, v in extra)]) == values
    assert all(i == 0 for i, _ in extra)


def test_refit_needs_a_wide_spread_of_labels():
    cal = ex.Calibration(0.25, 0.0, 5)
    clustered = {0: 100.3, 1: 100.55, 2: 100.8}
    assert ex.refit_from_labels([400.0, 401.0, 402.0, 2000.0], clustered, cal, 2400) is cal


def test_refit_uses_labels_when_spread():
    cal = ex.Calibration(0.25, 0.4, 5)                  # offset slightly wrong
    xs = [400.0, 1200.0, 2000.0]
    new = ex.refit_from_labels(xs, {0: 100.0, 1: 300.0, 2: 500.0}, cal, 2400)
    assert new.offset == pytest.approx(0.0, abs=1e-6)


# ---------------------------------------------------------------- bars on hand-drawn masks

def chart_mask(bars, frame=2, framed=True, size=(600, 1000)):
    """Boolean ink mask with a y-axis at x=100, an x-axis at row 500 and the given bars.

    bars: [(column, height, width)]. frame: line thickness in pixels.
    """
    ink = np.zeros(size, dtype=bool)
    top, base, left, right = 50, 500, 100, 900
    ink[base:base + frame, left:right + frame] = True
    ink[top:base + frame, left:left + frame] = True
    if framed:
        ink[top:top + frame, left:right + frame] = True
        ink[top:base + frame, right:right + frame] = True
    for x, h, w in bars:
        ink[base - h:base, x:x + w] = True
    return ink


BARS = [(200, 400, 2), (350, 120, 2), (500, 40, 2), (640, 3, 2), (820, 250, 2)]


def centres(bars):
    return [x + (w - 1) / 2 for x, _, w in bars]


@pytest.mark.parametrize("framed", [True, False], ids=["framed", "open"])
@pytest.mark.parametrize("frame", [1, 2, 3, 4, 6, 8, 12])
def test_frame_thickness(frame, framed):
    ink = chart_mask(BARS, frame=frame, framed=framed)
    panels = ex.find_panels(ink)
    assert len(panels) == 1
    bars = ex.find_bars(ink, panels[0])
    assert [x for x, _ in bars] == pytest.approx(centres(BARS), abs=1.0)
    assert [h for _, h in bars] == pytest.approx([h for _, h, _ in BARS], abs=1)


@pytest.mark.parametrize("width", [1, 2, 3])
def test_bar_widths(width):
    drawn = [(x, h, width) for x, h, _ in BARS]
    ink = chart_mask(drawn)
    bars = ex.find_bars(ink, ex.find_panels(ink)[0])
    assert [x for x, _ in bars] == pytest.approx(centres(drawn), abs=0.6)


TOUCHING = [(300, 200, 3), (303, 90, 3), (306, 150, 3)]     # two maxima, 6 px apart


@pytest.mark.parametrize("isolated", [
    [(200, 100, 3), (500, 100, 3), (600, 100, 3), (700, 300, 3)],
    [(700, 300, 3)],            # few bars: the touching run skews the line-width estimate
], ids=["many-isolated-bars", "one-isolated-bar"])
def test_touching_bars_are_split(isolated):
    ink = chart_mask(TOUCHING + isolated)
    found = [x for x, _ in ex.find_bars(ink, ex.find_panels(ink)[0])]
    for want in (301.0, 307.0):
        assert any(abs(x - want) <= 1 for x in found), found


def test_tick_at_origin_does_not_move_the_baseline():
    ink = chart_mask(BARS, framed=False)
    ink[500:515, 100:102] = True                        # x tick drawn at the left end
    (p,) = ex.find_panels(ink)
    assert abs(p.base - 500) <= 1


def test_five_panels():
    ink = np.zeros((2000, 1000), dtype=bool)
    for k in range(5):
        top, base = 30 + k * 390, 340 + k * 390
        ink[base:base + 2, 100:902] = True
        ink[top:base + 2, 100:102] = True
        ink[top:top + 2, 100:902] = True
        ink[top:base + 2, 900:902] = True
        ink[base - 200:base, 400:402] = True
    assert len(ex.find_panels(ink)) == 5


@pytest.mark.parametrize("height_fraction", [0.5, 0.97])
def test_tall_bar_is_not_a_second_panel(height_fraction):
    ink = chart_mask([(200, int(450 * height_fraction), 2), (600, 100, 2)], framed=False)
    assert len(ex.find_panels(ink)) == 1


# ---------------------------------------------------------------- header

@pytest.mark.parametrize("text, expected", [
    ("+ESI", "positive"),
    ("-ESI", "negative"),
    ("+MS2(301.1234)", "positive"),
    ("-MS2(301.1234)", "negative"),
    ("ES+", "positive"),
    ("MS2 255.0987 ES- CE25", "negative"),
    ("[M+H]+", "positive"),
    ("[M-H]-", "negative"),
    ("positive mode", "positive"),
    ("negative mode", "negative"),
])
def test_ionmode(text, expected):
    assert ex.read_header(text).get("IONMODE") == expected


@pytest.mark.parametrize("text, expected", [
    ("LC-ESI-QTOF positive", "positive"),
    ("LC-ESI-MS/MS [M+H]+", "positive"),
    ("nano-ESI [M+Na]+", "positive"),
    ("ESI(+)", "positive"),
    ("ESI (-)", "negative"),
])
def test_ionmode_not_fooled_by_hyphens_or_brackets(text, expected):
    assert ex.read_header(text).get("IONMODE") == expected


@pytest.mark.parametrize("text, expected", [
    ("+ESI Product Ion (137.0244)", "137.0244"),
    ("-ESI Product Ion (137.0244) CE 40", "137.0244"),
    ("+MS2(301.1234), 30.0eV", "301.1234"),
    ("MS2 255.0987 ES- CE25", "255.0987"),
    ("301.1236 [M+H]+", "301.1236"),
    ("Precursor ion: 195.0877", "195.0877"),
    ("MS_000.d: +MS2(295.1288), 2.00min #2395", "295.1288"),
])
def test_pepmass(text, expected):
    assert ex.read_header(text).get("PEPMASS") == expected


@pytest.mark.parametrize("text, expected", [
    ("+ESI Product Ion (195.0877[z=1] -> **)", "195.0877"),
    ("FTMS + p ESI Full ms2 195.0877@hcd35.00", "195.0877"),
    ("[M+H]+ 195.0877", "195.0877"),
    ("Precursor m/z 195.0877", "195.0877"),
])
def test_pepmass_other_common_vendor_forms(text, expected):
    """Not listed in PLAN.md; common instrument-software title formats."""
    assert ex.read_header(text).get("PEPMASS") == expected


@pytest.mark.parametrize("text, expected", [
    ("CE 40", "40.0"),
    ("CE25", "25.0"),
    ("CE: 30", "30.0"),
    ("35.0eV", "35.0"),
    ("+MS2(301.1234), 30.0eV", "30.0"),
    ("30.0 eV", "30.0"),
    ("NCE 35", "35.0"),
    ("+ESI Product Ion (222.1111) CE 30", "30.0"),
])
def test_collision_energy(text, expected):
    assert ex.read_header(text).get("COLLISION_ENERGY") == expected


@pytest.mark.parametrize("text, expected", [
    ("CE=40", "40.0"),
    ("Collision Energy 40", "40.0"),
    ("Collision energy: 40 V", "40.0"),
    ("CID@40.0", "40.0"),
    ("195.0877@hcd35.00", "35.0"),
])
def test_collision_energy_other_common_forms(text, expected):
    """Not listed in PLAN.md; common instrument-software title formats."""
    assert ex.read_header(text).get("COLLISION_ENERGY") == expected


@pytest.mark.parametrize("text, expected", [
    ("[M+H]+", "[M+H]+"),
    ("[M-H]-", "[M-H]-"),
    ("[M+Na]+", "[M+Na]+"),
    ("[M+NH4]+", "[M+NH4]+"),
    ("[M-H2O+H]+", "[M-H2O+H]+"),
    ("137.0244 [M-H]-", "[M-H]-"),
])
def test_adduct(text, expected):
    assert ex.read_header(text).get("ADDUCT") == expected


@pytest.mark.parametrize("text, expected", [
    ("[M+H}+", "[M+H]+"),
    ("{M+H]+", "[M+H]+"),
    ("[M + H]+", "[M+H]+"),
    ("[2M+H]+", "[2M+H]+"),
])
def test_adduct_noise(text, expected):
    assert ex.read_header(text).get("ADDUCT") == expected


def test_adduct_with_lost_sign_does_not_claim_positive():
    """OCR often drops a trailing minus; [M-H] must never be reported as positive."""
    assert ex.read_header("[M-H]").get("IONMODE") != "positive"


@pytest.mark.parametrize("text, expected", [
    ("C12H15NO4", "C12H15NO4"),
    ("C11H14O", "C11H14O"),
    ("C11H140", "C11H14O"),
    ("C8H1002", "C8H10O2"),
    ("C10H12CIN3", "C10H12ClN3"),
    ("C10H15N5010P2", "C10H15N5O10P2"),
    ("C6H12O6", "C6H12O6"),
    ("C20H320", "C20H32O"),
])
def test_formula(text, expected):
    assert ex.read_header(text).get("FORMULA") == expected


@pytest.mark.parametrize("text, expected", [
    ("C12H15N04", "C12H15NO4"),       # O read as 0 right after an element
    ("C12H17N04S", "C12H17NO4S"),
    ("C9H8CIN07", "C9H8ClNO7"),
    ("C21H2007", "C21H20O7"),
])
def test_formula_ocr_zero_for_oxygen(text, expected):
    assert ex.read_header(text).get("FORMULA") == expected


@pytest.mark.parametrize("text, expected", [
    ("Orbitrap", "orbitrap"),
    ("QTOF", "qtof"),
    ("Q-TOF", "qtof"),
    ("LC-ESI-QTOF", "qtof"),
    ("Ion Trap", "iontrap"),
])
def test_instrument_type(text, expected):
    """The expected spelling is the builder's own normalisation; PLAN.md does not fix one."""
    assert ex.read_header(text).get("INSTRUMENT_TYPE") == expected


@pytest.mark.parametrize("text", [
    "",
    "m/z",
    "Intens. x10 3",
    "Relative Intensity (%)",
    "Counts vs. Mass-to-Charge (m/z)",
    "100 200 300 400 500",
    "105.070 120.081 131.049",
    "a b c 15a 23a",
])
def test_absent_fields_are_not_invented(text):
    assert ex.read_header(text) == {}


def test_only_printed_fields_returned():
    assert ex.read_header("+ESI Product Ion (222.1111) CE 30") == {
        "IONMODE": "positive", "PEPMASS": "222.1111", "COLLISION_ENERGY": "30.0"}


# ---------------------------------------------------------------- peaks -> MGF / JSON

AXES = ex.Axes(x0=100, x_in=102, x1=900, y0=50, base=500, base_bottom=502)


def make_peaks(monkeypatch, bars, cal=ex.Calibration(0.5, 0.0, 5), labels=()):
    monkeypatch.setattr(ex, "printed_labels", lambda rgb, p: list(labels))
    panel = ex.Panel("syn")
    ex.read_peaks(np.zeros((600, 1000, 3), np.uint8), AXES, cal, panel, bars)
    return panel


def test_peaks_sorted_normalised_finite(monkeypatch):
    panel = make_peaks(monkeypatch, [(600.0, 50), (200.0, 400), (400.0, 3)])
    mz = [m for m, _ in panel.peaks]
    assert mz == sorted(mz)
    assert max(i for _, i in panel.peaks) == 1.0
    assert all(0 < i <= 1 and math.isfinite(m) and math.isfinite(i) for m, i in panel.peaks)


def test_no_bars_and_no_calibration_give_notes(monkeypatch):
    assert make_peaks(monkeypatch, []).notes == "no bars found"
    assert make_peaks(monkeypatch, [(200.0, 10)], cal=None).notes == "no x calibration"


def test_mgf_writer(tmp_path):
    panel = ex.Panel("syn", peaks=[(91.05, 0.02), (175.0756, 1.0)],
                     header={"FORMULA": "C6H12O6", "COLLISION_ENERGY": "40.0",
                             "IONMODE": "positive", "PEPMASS": "407.0034"})
    empty = ex.Panel("empty")
    n = ex.write_mgf([ex.Extracted("syn.png", [panel, empty])], tmp_path / "s.mgf")
    assert n == 1
    assert (tmp_path / "s.mgf").read_text().splitlines() == [
        "BEGIN IONS", "TITLE=syn", "PEPMASS=407.0034", "IONMODE=positive",
        "COLLISION_ENERGY=40.0", "FORMULA=C6H12O6", "91.0500 0.0200", "175.0756 1.0000",
        "END IONS"]


def test_mgf_readable_by_project_loader(tmp_path):
    from biohack.library import read_mgf
    panel = ex.Panel("syn", peaks=[(91.05, 0.02), (175.0756, 1.0)], header={"ADDUCT": "[M+H]+"})
    ex.write_mgf([ex.Extracted("syn.png", [panel])], tmp_path / "s.mgf")
    (s,) = read_mgf(tmp_path / "s.mgf")
    assert s.meta == {"TITLE": "syn", "ADDUCT": "[M+H]+"}
    assert list(s.mz) == [91.05, 175.0756]


def test_json_round_trip(tmp_path):
    panel = ex.Panel("syn", peaks=[(91.05, 1.0)], header={"IONMODE": "negative"},
                     plot_box_px=(1, 2, 3, 4), peak_px=[(5, 6)], notes="x")
    ex.write_json(ex.Extracted("syn.png", [panel]), tmp_path)
    raw = json.loads((tmp_path / "syn.json").read_text())
    assert set(raw) == {"image", "panels"}
    assert set(raw["panels"][0]) == {"spectrum_id", "peaks", "header", "plot_box_px",
                                     "peak_px", "notes"}
    (loaded,) = ex.load_all(tmp_path)
    got = loaded.panels[0]
    assert (loaded.image, got.spectrum_id, got.notes) == ("syn.png", "syn", "x")
    assert [tuple(p) for p in got.peaks] == panel.peaks
    assert tuple(got.plot_box_px) == panel.plot_box_px
    assert got.header == panel.header


# ---------------------------------------------------------------- command line

class _SerialPool:
    def __init__(self, *args, **kwargs):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, items):
        return map(fn, items)


def test_running_another_folder_leaves_the_submission_alone(tmp_path, monkeypatch):
    """The module docstring says to run --dir <examples> to try the examples.

    The example files are named 0001..0006, the same ids as real images, so with
    default --out/--mgf that command must not overwrite the real results.
    """
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(ex, "ProcessPoolExecutor", _SerialPool)
    monkeypatch.setattr(ex, "extract", lambda path: ex.Extracted(path.name, [ex.Panel(
        path.stem, peaks=[(111.0 if "other" in str(path) else 222.0, 1.0)])]))
    for folder in (ex.IMAGES, tmp_path / "other"):
        folder.mkdir(parents=True)
        (folder / "0001.png").touch()
    ex.main([])
    before = ex.MGF.read_text()
    ex.main(["--dir", str(tmp_path / "other")])
    assert ex.MGF.read_text() == before
