# Extractor review: milestones 1 and 2

Reviewer pass on commit `73a4860`. Counts and scores only; no real peak values. Example figures quoted
below come from `submission_files/example_submission_files/`, which is invented.

## Verdict

**Ready to hand off to Milica and Gerald once two small guards are in. Not yet ready to submit.**
The rules hold: no network, no per-image special cases, deterministic output, and nothing derived from
the data is committed. Both milestone acceptance lines are met, and I reproduced the example scores
exactly (recall 86%, precision 93%). The precision is actually better than it looks: on 0001 to 0005 the one
"extra" peak per spectrum is a bar that is drawn but left out of the example truth file (its README says
it lists fewer peaks than the images show).

Two things should change before anyone else runs the tool. First, a run on another folder overwrites the
real outputs. Second, a run with no Tesseract exits 0 after writing an empty `spectra.mgf`. Before
submission: the README has no reproduce commands and no Tesseract line, and the rule for several labels
on one bar fires far more widely than its docstring says.

## Findings

| P | Where | Problem | Fix |
|---|---|---|---|
| P1 | `extract.py:640-642`, `:658` | The MGF is rebuilt from **every** JSON in `--out`, and `--out`/`--mgf` keep their defaults when `--dir` changes. The example IDs `0001`–`0006` are also real image IDs, so `--dir …/example_spectra` overwrites six real JSON files and writes example peaks into `submission_files/spectra.mgf`. The tester's uncommitted `test_running_another_folder_leaves_the_submission_alone` fails on this. | When `--dir` is not the default, require explicit `--out` and `--mgf`, or default them to a folder named after the input. Optionally build the MGF from `done` and not from the glob. |
| P1 | `extract.py:629-633`, `main` | With no Tesseract on PATH, each image is caught as `failed: TesseractNotFoundError`, then `wrote 0 spectra` overwrites the submission MGF and the exit code is **0** (checked with Tesseract removed from PATH). This is what a judge without Tesseract would see. | At the start of `main`, call `pytesseract.get_tesseract_version()` and exit non-zero with "install Tesseract (brew install tesseract)". Also refuse to write the MGF when every image failed. |
| P1 | `README.md:103-105` | The reproduce section is still the template placeholder. Tesseract is never mentioned, although the system dependency is in the `extract.py` docstring and PLAN.md. Reproducibility is a quarter of the hand-judged 25%. | Add: `brew install tesseract` (Debian/Ubuntu: `apt install tesseract-ocr`); `uv sync`; `uv run python -m biohack.extract`; a one-line `--dir <folder> --out <dir> --mgf <file>` form for "a few spectra"; and say that images go in `data/spectra_images/`. Record the Tesseract version used (5.5.5 here), because OCR output can differ between versions. |
| P1 | `extract.py:428-441`, `:541` | **Several labels on one bar.** The docstring and BUILD_LOG say "peaks closer than a pixel", but the tolerance is `max(1.0, |slope|·6)`, i.e. **6 px**. Probe on every 10th real image (155 images, counts only): 65 such peaks in 37 images. 18 of them are about 1 m/z from the bar's own label (isotope spacing, 2–3 px apart, so these bars should have been resolved separately). 18% sit more than 1.5 px from the bar. Another 26 are within 0.02 m/z of the value already on that bar; these are either the same number read twice with one digit different, or genuinely close peaks; I could not tell which. Only about 17 of 65 clearly match the stated design. On the full MGF, equal-height groups like this touch 598 of 2000 spectra; 382 of those groups are at 20% intensity or more. | Give the stacked case its own tolerance of about 1.5 px (a named constant). A label left over beyond that should not borrow another bar's height: drop it, or search for a bar near its own printed x, which `printed_labels` returns and `read_peaks:536` throws away. Before setting a cutoff for re-reads, look at the 26 close pairs: the tester's synthetic test treats labels 0.02 m/z apart as genuine. |
| P1 | `extract.py:540-542` | **Full bar height for every stacked label** (asked about specifically). The image only bounds those peaks from above: the drawn top belongs to the tallest of them. Full height is right for one label and an overestimate for the rest. Under count-based scoring that costs a little intensity error. Under an intensity-weighted or cosine-style score, which is plausible for "peaks read off the images", a small peak raised to the bar's full height (often 0.2–1.0) does real damage to that spectrum. This matters less than the finding above: once the tolerance is fixed, the rule touches far fewer peaks. | Keep full height for the label closest to the bar's calibrated position. For the others, measure full height against half the bar height on the tester's synthetic stacked charts (true heights known) and keep whichever scores better. Write the choice and the number in BUILD_LOG. |
| P1 | `.git` index; `tools/pre-commit-hook.sh:3` | `submission_files/spectra.mgf` is tracked. The working copy now holds all 2000 real spectra, and the file has the **skip-worktree** flag set (`git ls-files -v` shows `S`), so `git status` and `git diff` show nothing. The pre-commit hook explicitly exempts `submission_files/`. Nothing has leaked: HEAD still has the template and `origin` is private. But the only thing stopping a commit is a flag nobody can see, and BUILD_LOG does not mention it. | Record the flag and why it is set in BUILD_LOG or the README. Make the hook block `submission_files/spectra.mgf` when it contains an uncommented `BEGIN IONS`, unless an explicit override is given. Do not remove the flag. |
| P2 | `extract.py:559` | Panel letters come from position only and are never checked against the letters printed on the image. One spurious or missed panel gives every later panel the wrong ID, and a wrong ID scores zero for the whole spectrum. The diagnostics script checks our own letter sequence, which is consecutive by construction. Note too that the full run found no two-panel images at all. | OCR the printed panel letter (it sits at a fixed corner of each panel) and flag disagreements in `notes` and the summary. Use it only as a check at first. |
| P2 | `extract.py:492`, `:496`, `:487-488` | Header regex gaps, all shown by the tester's failing tests: `[2M+H]+` (the pattern needs `[M`), `[M + H]+` (no spaces allowed), `CE=40`, `Collision Energy 40`, `[M+H]+ 195.0877` (mass after the adduct). `fix_formula` leaves `N09` → `NO9` unfixed. | Fix against the tests. Header is a small share of the 35%, but each fix is a one-line regex change. |
| P2 | `extract.py:498-499` | INSTRUMENT_TYPE is lower-cased and loses its hyphens (`Q-TOF` → `qtof`), so it is no longer the printed text. The full run found it in 0 panels, which nobody has checked yet. | Write the matched text as printed. Grep a sample of header OCR text (counts only) to see whether instrument names are printed and missed, or simply not printed. |
| P2 | `extract.py:507-512`, `:571-572` | Header text is read over the whole panel, including the plot interior, so a fragment formula printed over a peak can become FORMULA; the first match wins. Text below the bottom x-axis is never read. | Read the header from outside the plot box (above it, plus the strip under the last axis), or prefer the formula whose mass is close to PEPMASS. |
| P2 | `extract.py:629-633` | An exception anywhere in one image drops every panel of that image, even panels that were already read. | Catch per panel inside `extract` and record `failed:` in that panel's `notes`. |
| P2 | `extract.py` (see list) | Inline constants (asked about specifically). The worst are in `_vertical_segments`/`find_panels`/`_axes_from_y_line`: `0.45`, `0.12`, `6` (twice), `12`, `0.9`, `8`, `0.025`, `3`, `0.25`, `0.6`, `20`, and `_row_len`'s `4`. `find_bars`/`_plot_right_edge` have `2, 8` (line width clip), `0.8` (twice, different meanings), `3`, `2`. `calibrate_x` has `40` (twice), `2`, `8`, `15.0`, `0.008`; `printed_labels` has `40` and `8`; `refit_from_labels` has `0.25` and `0.03`; `ink_mask` has `140`, `90`, `200`. "At least 3 agreeing points" is written as `>= 3` seven times (`381, 390, 451, 525, 528, 534, 562`). `max(1.0, abs(cal.slope) * 6)` is duplicated at `414` and `435`. | Add `MIN_SUPPORT = 3` and a `_label_tol(cal)` helper. Move the axis and bar thresholds into named module constants with a one-line comment each, as was already done for `TICK_DEPTH`, `MAX_SKEW_DEG` and the rest. `0.8` in `_plot_right_edge` and `0.8` in `find_bars` need different names. |
| P2 | `extract.py:550` | `turned = inverse[0, 1] != 0` works out whether the image was rotated by inspecting the matrix. | Have `straighten` return the angle or a flag. |
| P2 | `extract.py:404`, `:540`, `:552` | `found` names three different things (label tuples, peak tuples, list of `Axes`). Single-letter names (`p`, `q`, `e`, `k`) are dense in `extract` and `borrow_calibration`. | Rename where it helps readers: `axes_list`, `peak_rows`. Small, but code quality is hand-marked. |
| P2 | `pyproject.toml`, `uv.lock` | The committed tree has no dev group. The uncommitted working copy adds `pytest` and `matplotlib`, and `uv lock --check` passes. | Commit those together with the tests. |
| P2 | `extract.py:507-512`, `:396-403` | Performance is fine (132 s for 1,545 images, 0.31 s per example image). Each panel still makes about 5–7 Tesseract calls, and the header pass re-reads the plot interior at full width, upright and rotated. | Only if time allows: reuse the label OCR words for the header, or crop the header region (see above). |

### Contract and gotchas, checked

| Item | Status |
|---|---|
| TITLE = file stem, a/b/c top-down, peaks sorted, tallest = 1.0 | Yes (`read_peaks:539-543`, `extract:559`). `peak_px` and `plot_box_px` are mapped back to the input image. |
| Transparency | Yes, `load_rgb` composites onto white. |
| Leader lines | Excluded by darkness only (`gray < 140`); a dark leader line has not been measured (BUILD_LOG weakness 7). |
| Stacked calibration | Yes: panels whose own tick read is weak borrow from a panel with the same x extent (453 panels). |
| Rotated labels | Yes, upright and 90° passes, de-duplicated within 8 px. |
| Thick axes and frames | Yes (`_axes_from_y_line` walks to the top edge; `_plot_right_edge`). |
| Counts axes | Yes, normalised by the tallest bar, never the axis maximum. |
| OCR misreads | Partly: `}`→`]`, `CI`→`Cl`, `0`→`O` in H counts; `N09`-style misses remain. |
| One bad image never kills the run | Yes (`_job`), with the per-panel caveat above. |
| Header only when printed | Yes, except that IONMODE is inferred from an adduct sign (PLAN allows this) and INSTRUMENT_TYPE is rewritten. |
| Deterministic | Yes: byte-identical MGF over two runs (BUILD_LOG). |

## Where points are most likely lost (most first)

1. **m/z of unlabelled peaks.** Ticks alone give a median label-to-bar error of 0.09 m/z, a 90th
   percentile of 0.36 and a 99th of 1.6 (BUILD_LOG). At a 0.5 tolerance a few percent of unlabelled peaks
   miss. At a tighter official tolerance most of them would, and the matchers downstream feel this too.
   This is the largest unknown.
2. **Small, closely spaced peaks.** On example 0006, all 15 misses are peaks of 1–3% intensity within
   about half an m/z of a neighbour, merged by `_split_run` or too short. Under a count-based score this
   is the main recall loss.
3. **Several labels on one bar.** About 1–2% of peaks across 30% of spectra, many at high intensity. Cheap
   to fix (see findings).
4. **Header.** A small share of the 35%: INSTRUMENT_TYPE never found, CHARGE never written, regex gaps.
5. **Panel lettering.** Rare if it happens, but it costs whole spectra and is invisible today.

TEST_REPORT.md does not exist yet. The tester's uncommitted suite: 112 passed, 19 failed.

## Top 3 next

1. **Protect the deliverable.** Check for Tesseract at start-up and exit non-zero; never write the default
   MGF or JSON from a non-default `--dir` or from a run where every image failed. Under an hour.
2. **Narrow the stacked-label rule, then measure its height.** A tolerance of about 1.5 px, no borrowed
   height beyond it, a look at the near-duplicate pairs, then full height against half height on the
   tester's synthetic stacked charts.
3. **README and constants for the hand-marked 25%.** Reproduce commands and the Tesseract line (with its
   version), `MIN_SUPPORT`, named thresholds in `find_panels`/`find_bars`, and a note in BUILD_LOG on the
   skip-worktree flag.
