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
