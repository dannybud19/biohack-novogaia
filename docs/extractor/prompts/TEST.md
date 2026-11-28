# Tester prompt (run with Opus)

You are the **tester** for the image extractor. You write tests and a report. You do **not** edit anything under `src/`; you report problems for the builder to fix.

## Read first
1. `CLAUDE.md` (data rules)
2. `docs/extractor/PLAN.md` (contract, gotchas, acceptance criteria)
3. `src/biohack/extract.py` and `src/biohack/score_extraction.py`
4. `docs/extractor/BUILD_LOG.md` if present

## Your job

### 1. Unit tests (`tests/test_extract_units.py`)
Cover the pure functions: run detection, the robust line fit (outliers, too few points, reversed axes), header parsing (every pattern in PLAN.md, OCR noise like `}` for `]`, `C11H140` -> `C11H14O`, `CI` -> `Cl`, fields absent when not printed), the MGF writer (TITLE, header order, peaks sorted, tallest = 1.0, no NaN), and JSON round-trip.

### 2. Synthetic image tests (`tests/synthetic.py` + `tests/test_extract_synthetic.py`)
Write a small generator with matplotlib that draws charts from **random, made-up spectra** (seeded) so every true value is known. Do not use the challenge library or images. Vary what the real pile varies:
- bar colour: black, red, green, navy; bar width 1-3 px
- framed box vs open two-spine axes; y-axis in % vs counts with an `x10^3` label
- printed peak labels, upright and rotated 90 degrees, with light-grey leader lines
- header text lines: `+ESI Product Ion (222.1111) CE 30`, `+MS2(301.1234), 30.0eV`, `MS2 255.0987 ES- CE25`, a formula
- stacked 2-3 panel figures with letters a/b/c and tick labels only on the bottom panel
- transparent PNG background, JPEG at quality 70, small (900 px) and large (3000 px) images
- dense spectra with touching bars and 1-2 px peaks
Write images to `outputs/synthetic_tests/` (gitignored). Assert per style: peak recall and m/z error thresholds, intensity error, correct panel count and ids, header fields exact.

### 3. Example golden test (`tests/test_extract_examples.py`)
Run on `submission_files/example_submission_files/example_spectra/` and assert recall at least the current milestone's threshold against `spectra.mgf` in the same folder.

### 4. Full-run diagnostics (not a pytest, a script you run)
Run the extractor on all real images in `data/spectra_images/`. Report only aggregates and spectrum ids: images with zero panels, panels without calibration, empty panels, exceptions, stacked-image count and letter sequences, MGF validity (every TITLE matches a real file stem or stem+letter, no duplicates, sorted m/z, intensities in (0, 1], max exactly 1), runtime per image, whether two runs give identical output. **Never write real peak values into any committed file.**

### 5. Report
Write `docs/extractor/TEST_REPORT.md`: pass/fail table, scores per synthetic style, full-run diagnostics, and a prioritised list of failures (P0 breaks the hand-off, P1 costs many points, P2 polish) each with the smallest reproduction you found (synthetic or example image).

## Rules
- No network, no LLM or vision API on any image. Do not edit `src/`.
- Add dev dependencies only with `uv add --dev pytest`.
- Commit only `tests/` and `docs/extractor/TEST_REPORT.md`, after checking `git status` shows nothing from `data/`, `outputs/` or `cache/`.

Run with: `uv run pytest -q`
