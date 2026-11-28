# Image extractor plan

Owner: Danny. Scored weight: **35%** directly, and every later stage depends on it.

## Goal

Turn every image in `data/spectra_images/` (1,545 images, png and jpg, every one a different size and style)
into the peaks and header metadata it shows, and write:

1. `outputs/extracted/<image_id>.json`, one per image (read by Milica and Gerald)
2. `submission_files/spectra.mgf`, one block per spectrum (scored)

One command must do both from a clean checkout:

```
uv run python -m biohack.extract
```

## Non-negotiable rules

| Rule | Meaning in practice |
|---|---|
| Our own extractor | The code reads the images. No image is ever sent to an LLM, vision API or online service, at run time or to "help" |
| No network at run time | No HTTP calls, no downloads, no web search inside the pipeline |
| No per-image answers | Never read values off a challenge image by eye and put them in code or outputs. No special cases keyed on a filename |
| Data stays private | Never commit `data/`, `outputs/`, `cache/`, or anything derived from them. Never paste a real challenge image or its values into docs, tests or commits. Use `submission_files/example_submission_files/` (invented) or synthetic images |
| Deterministic | Same input gives the same output every run. Seed anything random |
| Header honesty | Only write a header field if it is printed on that image |

System dependency: the Tesseract binary (`brew install tesseract` on macOS). Python deps are already in
`pyproject.toml`: opencv-python-headless, pytesseract, pillow, numpy. Add `pytest` as a dev dependency for tests.

## Output contract

```json
outputs/extracted/0578.json
{
  "image": "0578.png",
  "panels": [
    {
      "spectrum_id": "0578a",
      "peaks": [[91.05, 0.02], [175.0756, 1.0]],
      "header": {"PEPMASS": "407.0034", "IONMODE": "positive", "COLLISION_ENERGY": "40.0"},
      "plot_box_px": [120, 40, 1500, 700],
      "peak_px": [[395, 690], [1212, 118]],
      "notes": ""
    }
  ]
}
```

- `spectrum_id`: the file stem (`0578`). A stacked image gives `0578a`, `0578b`, `0578c`, from the top panel down.
- `peaks`: `(m/z, relative intensity)`, sorted by m/z, tallest peak exactly 1.0.
- `notes`: free text when something went wrong ("no x calibration", "failed: ...").

MGF block (see `submission_files/README.md`):

```
BEGIN IONS
TITLE=0578a
PEPMASS=407.0034
IONMODE=positive
COLLISION_ENERGY=40.0
91.0500 0.0200
175.0756 1.0000
END IONS
```

Header keys to use: `PEPMASS`, `CHARGE`, `IONMODE`, `ADDUCT`, `COLLISION_ENERGY`, `INSTRUMENT_TYPE`, `FORMULA`.

## Pipeline

```
image
  1. load            PIL -> RGBA -> composite on white -> RGB
  2. ink mask        dark OR saturated pixels (light-grey leader lines excluded)
  3. find panels     y-axis (long vertical) meets x-axis (long horizontal); several = stacked
  4. calibrate x     OCR tick numbers under the axis -> robust pixel->m/z line
  5. find bars       ink rising continuously from the x-axis -> (x_px, height_px)
  6. normalise       height / tallest bar
  7. snap to labels  printed peak numbers replace estimated m/z
  8. read header     OCR + regex, printed fields only
  -> JSON + MGF
```

## Step details and known gotchas

| Step | Approach | Gotchas already found |
|---|---|---|
| 1 Load | PIL, flatten alpha onto white | OpenCV turns transparent backgrounds black |
| 2 Ink | `gray < 140` OR (`sat > 90` and `val < 235`) | Bars come in black, red, green, navy. Leader lines (thin, light grey, from bar top up to a label) must not count as bar height |
| 3 Panels | Left 45% of width: vertical ink runs > 12% of height. Group by end row (= x-axis). Per group take longest, then leftmost. x-axis = longest horizontal run starting at that column near the end row | Framed (boxed) plots and open (two-spine) plots both exist. Thick axis lines: baseline = top edge. A tall bar can look like an axis: keep one panel per baseline |
| 4 Calibrate | Crop under the axis, upscale 3x, tesseract `--psm 11`, whitelist `0123456789.`. Snap label centres to tick marks. Robust fit: try pairs, keep the line with most inliers, refit on inliers | Stacked panels often print tick numbers only on the bottom panel, and OCR then reads numbers from the panel below. Require at least 3 agreeing ticks, else borrow the calibration of a panel with the same x extent |
| 5 Bars | Per column, count consecutive ink pixels upward from the baseline | Touching bars: split wide runs at local maxima. Keep 1 px bars (tiny peaks are scored). Inward-pointing tick marks can look like tiny bars |
| 6 Normalise | Divide by tallest bar | Never use the y-axis maximum (axes often extend past 100, or are in counts x10^n) |
| 7 Snap | OCR the plot area upright and rotated 90 degrees. Keep tokens matching `\d{2,4}\.\d{2,5}`. Assign each to the nearest bar by m/z within about 1 m/z | Rotated labels are common. Stacked labels over a cluster: assign by m/z, not x |
| 8 Header | OCR each panel's region (first panel also everything above it), then regex | `]` read as `}`; formula `O` read as `0` (C11H140 = C11H14O); `Cl` read as `CI` |

Header patterns seen:

| Field | Examples |
|---|---|
| IONMODE | `+ESI`, `-ESI`, `+MS2(...)`, `ES-`, sign of an adduct |
| PEPMASS | `Product Ion (137.0244)`, `MS2(301.1234)`, `MS2 255.0987`, `301.1236 [M+H]+` |
| COLLISION_ENERGY | `CE 40`, `CE25`, `35.0eV`, `NCE 35` |
| ADDUCT | `[M+H]+`, `[M-H]-`, `[M+Na]+` |
| FORMULA | `C12H15NO4` |
| INSTRUMENT_TYPE | `Orbitrap`, `QTOF` |

## Milestones

| By | Deliverable | Acceptance |
|---|---|---|
| 16:30 | Steps 1-6 + MGF writer | Example images: peak recall at least 85% within 0.5 m/z |
| 18:00 | Step 7 + full run on all 1,545 | At least 95% of images give at least one calibrated panel; failures listed with reasons |
| 19:00 | **Hand-off** | All 1,545 JSON files + valid `spectra.mgf`. Tell Milica and Gerald |
| 21:00 | Step 8 + stacked panels solid | Header regexes unit-tested; stacked images give lettered panels |
| After | Improve worst failure style | Measured on Audrey's synthetic set and the tester's synthetic set |
| Optional, after 19:00 | Modal fan-out (milestone 5, below) | Full 1,545 run in a few minutes; output identical in format to the local run |

## How we measure

- `uv run python -m biohack.score_extraction <pred.mgf> <truth.mgf>`: peak recall, precision, m/z error,
  intensity error, header fields. Truth = `submission_files/example_submission_files/spectra.mgf` (note: its header
  includes some fields not printed on the example images, so ignore header score there).
- Synthetic charts with known peaks (tester, and Audrey's library-styled set).
- Full-run diagnostics on the real images: aggregate counts only (panels per image, calibration failures,
  empty panels, runtime). Never record real peak values in any committed file.

## Files

| File | Owner |
|---|---|
| `src/biohack/extract.py` | builder. A reference v1 already exists (86% recall on examples); improve or rewrite it, keep the CLI and contract |
| `src/biohack/score_extraction.py` | builder |
| `tests/` | tester |
| `docs/extractor/REVIEW.md` | reviewer |
| `docs/extractor/TEST_REPORT.md` | tester |
| `docs/extractor/BUILD_LOG.md` | builder |

## The loop

```
builder (Sonnet) --> tester (Opus) --> reviewer (Opus)
     ^                                      |
     +------ fixes from TEST_REPORT + REVIEW +
```

Run the loop once per milestone. The builder is the only one who edits `src/`.

## Milestone 5 (optional, only after the 19:00 hand-off): Modal

Purpose: speed up development runs, not accuracy. Local stays the default and is what produces the submitted files.

- Add an optional `--modal` flag to `biohack.extract`. Without it, nothing about the local path changes.
- Modal image: `debian_slim` + `apt_install("tesseract-ocr")` + the same Python deps as `pyproject.toml`. Everything installed at build time; the function makes no network calls.
- Upload `data/spectra_images/` to a **private** Modal Volume. Never public.
- `extract()` mapped over the file list, one image per call; JSON results written back into `outputs/extracted/` exactly as the local run does.
- Tesseract on Modal (Linux) may read slightly differently from Tesseract on macOS. The final `submission_files/spectra.mgf` is always regenerated with the local command before submitting, because that is what the judges reproduce.
- README: Modal is optional; the local command needs no account.
