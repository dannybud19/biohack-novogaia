# Build log

Counts and scores only. No real peak values.

## 2026-11-28: milestones 1 and 2

Status: **both acceptance lines met.** The reference v1 already met milestone 1 (86% recall).

### What changed since v1

| Area | Change |
|---|---|
| Skew | Many failures were slightly rotated figures. Estimate the angle, straighten, map pixel coordinates back to the input image |
| Ink mask | Anti-aliased coloured lines (half-tone red) are now ink, so tilted bars no longer break apart |
| Axes | A tick at the origin made the y-line overshoot the x-axis; the search window now scales with image height |
| Frame | A right-hand frame thicker than 3 px was read as a full-height bar, rescaling every other peak |
| Tick OCR | Crop depth follows image width and stops at the next panel; 1.5x upscale with retries; implausible ranges rejected |
| Fit | Tolerance tightened from about 30 px to `max(3 px, 0.4% of width)`; bar and tick positions are no longer truncated to integers |
| Labels | Fixed a crash on tokens with a trailing dot; refit m/z from printed values; keep several labels stacked on one bar as separate peaks |
| Speed | One Tesseract thread per process, workers = CPUs - 2 |
| Output | Aggregate diagnostics printed after each run; panels with neither peaks nor header are left out of the MGF |

### Score on the invented examples (0.5 m/z)

| id | found | extra | median m/z error | header |
|---|---|---|---|---|
| 0001 | 7/7 | 1 | 0.048 | 3/4 |
| 0002 | 5/5 | 1 | 0.022 | 0/4 |
| 0003 | 6/6 | 1 | 0.049 | 0/3 |
| 0004a | 5/5 | 1 | 0.059 | 0/4 |
| 0004b | 4/4 | 1 | 0.034 | 0/4 |
| 0004c | 3/3 | 1 | 0.006 | 4/4 |
| 0005 | 6/6 | 1 | 0.049 | 3/4 |
| 0006 | 54/69 | 0 | 0.145 | 2/4 |

Overall: recall 86%, precision 93%, median m/z error 0.078, median intensity error 0.001, header 12/31.

- On 0001 the one "extra" peak is a bar that is drawn but not in the truth file. Not tuned against.
- The header total includes truth fields that are not printed on the images (see PLAN.md).

### Same examples, rotated (local test, not committed)

| rotation (degrees) | recall | precision |
|---|---|---|
| -1.2 | 84% | 93% |
| -0.5 | 85% | 93% |
| 0 | 86% | 93% |
| 0.6 | 86% | 93% |
| 1.5 | 78% | 92% |

### Full run on the real images

| measure | v1 | now |
|---|---|---|
| images | 1545 | 1545 |
| images with at least one calibrated panel | 1420 (91.9%) | 1545 (100%) |
| images with zero panels | 69 | 0 |
| crashes | 43 | 0 |
| panels | 1827 | 2000 |
| empty panels | 85 | 0 |
| wall clock | 151 s | 132 s |

- Panels per image: 1397 with one, 41 with three, 55 with four, 52 with five.
- Calibration source: 453 panels borrowed from another panel, 5 from peak labels, the rest from their own ticks.
- Peaks per panel: 5th percentile 6, median 20, 95th 93, maximum 285.
- Header fields found (panels): IONMODE 610, PEPMASS 576, FORMULA 430, COLLISION_ENERGY 143, ADDUCT 77, INSTRUMENT_TYPE 0.
- Two runs on the same code gave a byte-identical MGF.

Checks that need no truth data:

- No spectrum has m/z below 5 or above 2500.
- No spectrum with a printed precursor has a peak above 5% intensity more than 60 m/z beyond it.
- Every fifth image: 96% of printed peak labels end up as a peak.
- Same sample, distance from a printed label to its bar using ticks only: median 0.09 m/z, 90th percentile 0.36, 99th 1.6. This is the best estimate of the error on **unlabelled** peaks.

### Known weaknesses

1. **No ground truth for real images.** "Calibrated" means a line was fitted and passed the checks above, not that it is correct.
2. **Header (step 8) not worked on yet.** Patterns are unchanged from v1 and untested; INSTRUMENT_TYPE is never found, which needs checking.
3. Peaks closer than about a pixel merge into one bar unless each has a printed label.
4. A stacked-label peak is given the shared bar's height, which is an upper bound for all but the tallest.
5. Recall falls at 1.5 degrees on 1 px bars. The test rotates a clean image and then straightens it, so it resamples twice.
6. On straightened images, bars 1 px high are dropped (they cannot be told apart from axis steps).
7. Leader lines are excluded by darkness alone; a dark leader line would inflate a bar. Not measured.
8. No unit tests yet.

### For the tester

- Synthetic charts with: rotation up to 4 degrees, thick frames, an x-axis starting at 0, one-decimal tick labels, stacked panels with ticks only under the bottom one, several labels over one bar.
- Header regexes.

### For the reviewer

- `README.md` does not yet mention the Tesseract dependency (`brew install tesseract`).
- Constants in `find_panels` and `find_bars` are still partly inline.
- `calibrate_x` was also edited outside the builder session on 2026-11-28 (a `_tick_points` helper; readings from different OCR scales are no longer pooled). The change was kept; it removed a source of false agreement.
- `submission_files/spectra.mgf` is tracked by git and now holds extracted data. It is deliberately not committed here.

## 2026-11-28: fixes from TEST_REPORT.md and REVIEW.md

### What changed

| Item | Change |
|---|---|
| P0 other folder | `--dir` other than the default needs `--out` and `--mgf`, and refuses paths inside `submission_files/` or `outputs/extracted/` |
| P0 broken run | Tesseract is checked first. Nothing is written (no JSON, no MGF) if over 10% of panels are empty, or if the MGF would drop to under half its spectra |
| P1 header | `Product lon` and `ES\|` accepted. Formula repair rewritten: a zero that cannot belong to a count is read as O; impossible formulas are dropped |
| P1 stacked labels | Tolerance 6 px (or 1 m/z) to 1.5 px from the bar's own printed value; values further away get no peak |
| P1 hairlines | An isolated bar may step into the next column while its rows stay as dark as the bar |
| P1 README | Reproduce commands, Tesseract 5.5.5, skip-worktree note |
| P1 constants | Thresholds named at the top of `extract.py`. Output byte-identical before and after (MGF and 1545 JSON) |

`main()` now returns an exit status, and a `--dir` run with one of the two outputs missing is refused.

### Before and after

| measure | before | after |
|---|---|---|
| tests passed / failed (428) | 389 / 39 | 400 / 28 |
| examples: recall / precision / header | 86% / 93% / 12 of 31 | 86% / 93% / 12 of 31 |
| real: images with a calibrated panel | 1545 | 1545 |
| real: panels / empty | 2000 / 0 | 2000 / 0 |
| real: peaks | 62225 | 62057 |
| real: PEPMASS fields | 576 | 605 (29 gained, 5 changed, 0 lost) |
| real: IONMODE fields | 610 | 611 |
| real: FORMULA fields | 430 | 429 (7 gained, 8 dropped, 21 changed) |
| real: formulas with an impossible atom count | 28 | 0 |
| real: spectra with a strong peak over 60 m/z past PEPMASS | 0 of 576 | 0 of 605 |
| real: spectra with identical peak lists | | 1834 of 2000 |
| wall clock | 132 s | 132 s |

The impossible-formula count uses the new validity rules. The 168 fewer peaks are stacked-label extras.

### Stacked labels: full or half height

| measure of intensity error on the extra peak | full | half |
|---|---|---|
| tester's cluster charts (mean, group of 36) | 0.000 | 0.333 |
| provided library, pairs within 0.05 m/z (mean) | 0.53 | 0.31 |
| provided library, pairs within 0.6 m/z (mean) | 0.61 | 0.33 |

**Kept: full height**, as the rule for this round was to decide on the tester's charts. **That test cannot decide
it:** those charts define every stacked peak as full height. The library rows (every fourth of the first 200,000
spectra, pairs among the six tallest peaks, aggregate ratios only; median second/first 0.35 to 0.51) favour half.
Owner to decide; it is the constant `STACKED_HEIGHT`.

### Hairline fix: a mistake caught before release

The first version bridged gaps and looked at neighbouring columns with no darkness test. It climbed grey leader
lines on straight images (130 bars grew by more than 5% of the plot height; one went from 102 to 813 px). The
synthetic tests did not show this. With the darkness test, 33 bars differ on the real images.

### Still failing (28 tests)

| group | tests | cause |
|---|---|---|
| rotated examples | 7 | recall 78.1% to 84.8% against an 85% line; identical before and after (TEST P2-3) |
| pale or anti-aliased slate bars | 4 | pixels fall below the ink threshold (TEST P2-5) |
| inward ticks | 1 | read as bars |
| header forms not in this round | 16 | LC-ESI sign, CE=40 style energies, spaced or dimer adducts, PEPMASS after an adduct |

`resampled-slate-2px` passed with the loose version of the hairline fix only because it ignored the ink mask.

### Known weaknesses added

1. Leader lines of mid grey (about 111 to 147) count as ink. Where one touches its bar with no gap, the column
   trace may already climb it. Not measured.
2. The two write guards apply to small runs too: one empty panel in fewer than ten stops the run, and a few
   images placed in the default folder beside a full `spectra.mgf` are refused. Use `--dir` with `--out`, `--mgf`.
3. Stacked labels within 0.02 m/z of the bar's value may be one label read twice (REVIEW). Unchanged.

### Note on `outputs/`

Around 17:01 the contents of `outputs/` were removed by something outside the builder's commands (cause unknown).
`outputs/extracted/` was regenerated. Other earlier files there were not.

## 2026-11-28: owner decisions on stacked height and guards

Replaces "Owner to decide" and known weakness 2 in the entry above.

| Decision | Change |
|---|---|
| Stacked labels | `STACKED_HEIGHT = 0.5` (was 1.0) |
| Guards | The 10% empty-panel limit and the smaller-MGF refusal are gone. A run stops only if Tesseract is missing or more than half of the processed images give no peaks. A run with no images still writes nothing. `--dir` other than the default still needs `--out` and `--mgf` |
| README | Describes the new behaviour |

### Results

| measure | result |
|---|---|
| tests | 400 passed, 28 failed (the same 28) |
| examples: recall / precision / header | 86% / 93% / 12 of 31 |
| real: images with a calibrated panel | 1545 of 1545 |
| real: panels / empty | 2000 / 0 |
| real: peaks | 62057, unchanged |
| real: intensities changed | 433 stacked-label peaks in 275 spectra, each to about half |
| real: m/z values or header fields changed | none |
| wall clock | 129 s |

The tester's cluster charts draw every stacked peak at full height, so their error on those extras is now larger
by construction. Their pass line is a median over all peaks and still passes.

### Rehearsal in a fresh clone, invented images only

| scenario | outcome |
|---|---|
| 1 image, then 6 images, in the default folder | succeeds |
| same, over an MGF holding 2000 spectra | succeeds, MGF replaced |
| 1 good and 1 blank image | succeeds |
| 1 good and 2 blank images | stops, MGF unchanged |
| other folder without `--out` and `--mgf` / with both | refused / succeeds |
| Tesseract not on PATH | stops with an install message |

### Consequence to check before submitting

Nothing now stops a small run from replacing a full `submission_files/spectra.mgf`. Before zipping the repository,
confirm it has 2000 blocks: `grep -c '^BEGIN IONS' submission_files/spectra.mgf`.

### Correction

The earlier files in `outputs/` have since reappeared with their original times. `outputs/extracted/` was checked
after that and matched the current code.
