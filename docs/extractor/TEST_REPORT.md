# Extractor test report: milestones 1 and 2

Date: 2026-11-28. Code tested: `src/biohack/extract.py` at commit `73a4860`. Nothing under `src/` was changed.
Counts, scores and spectrum ids only. No real peak values.

## Verdict

The hand-off file is good: 1545/1545 images, 2000 spectra, valid MGF, byte-identical over two runs, and
the same bytes as the current `submission_files/spectra.mgf`. One command in the module docstring
would silently damage it (P0). The cheapest score gain found is a header regex fix (34 `PEPMASS` fields).

## How to run

```
uv run pytest -q                                   # 428 tests, about 3.5 min
uv run python tests/test_extract_synthetic.py      # score table per synthetic style
uv run python tests/full_run_diagnostics.py        # two full runs, validity, determinism
uv run python tests/full_run_survey.py             # how often failures occur on real images
uv run python tests/full_run_labels.py             # printed labels that became no peak
```

The last two need the output of `full_run_diagnostics.py`. All write only under `outputs/`.
`pytest` and `matplotlib` were added as dev dependencies; `pyproject.toml` and `uv.lock` are changed
but **not committed** with the tests, so commit them too or a clean checkout cannot run these.

## Pass / fail

| group | tests | pass | fail |
|---|---|---|---|
| unit: runs, line fit, matching, bars, frames, panels, MGF, JSON | 54 | 54 | 0 |
| unit: header parsing | 76 | 58 | 18 |
| unit: command-line safety | 1 | 0 | 1 |
| synthetic: panel count and ids (93 styles) | 93 | 93 | 0 |
| synthetic: peaks | 93 | 85 | 8 |
| synthetic: header fields exact | 93 | 88 | 5 |
| examples: ids, peaks, printed headers | 10 | 10 | 0 |
| examples: rotated copies | 8 | 1 | 7 |
| **total** | **428** | **389** | **39** |

Nine of the 18 header-parsing failures use title formats that PLAN.md does not list
(`*_other_common_*`, `ESI(+)`, `ESI (-)`); treat them as optional.

Synthetic pass line, per style over 3 seeds: recall and precision at least 95% within 0.5 m/z (or 1.25 px
where a pixel is coarser), median m/z error under max(0.1, 0.75 px), median intensity error at most 0.02.

## Focus areas

| area | result |
|---|---|
| Small rotations | Confirmed on the examples, but narrow: only `0006` loses peaks, all 3% tall or less (P2-3). A second, worse effect on anti-aliased 1 px bars (P2-2) |
| Thick frames | **Pass.** 1 to 12 px, framed and open, on hand-drawn masks; 5 to 8 px on rendered charts |
| Axes starting at 0 | **Pass** in all five variants |
| Stacked panels up to 5 | **Pass** on all 10 stacked styles. Real images: 148 stacks, all letters consecutive. One bad panel, `0239c` (P2-4) |
| Several labels over one bar | **Pass** for 2, 3 and 4 labels side by side, and 3 stacked upright |
| Slate bars | Fails when pale or anti-aliased. Small effect on real images (P2-5) |
| Header parsing | Two real losses (P1-1, P2-1). On the examples every printed field is exact; the 12/31 score comes from truth fields that are not printed |
| Instrument type | **Not a bug as far as OCR can see.** No instrument wording was read on any panel or footer of any image |

## Full-run diagnostics

| measure | value |
|---|---|
| images processed | 1545 |
| images with zero panels / exceptions / no MGF block | 0 / 0 / 0 |
| panels | 2000 (1397 images with 1, 41 with 3, 55 with 4, 52 with 5) |
| panels without calibration / weak / empty | 0 / 0 / 0 |
| calibration borrowed / from peak labels | 453 / 5 (`0227`, `0239a`, `0239b`, `0886`, `0902`) |
| letter sequences | `abc` 41, `abcd` 55, `abcde` 52; none out of order |
| peaks per panel p5 / p50 / p95 / max | 6 / 20 / 93 / 285 |
| panels with 2 peaks or fewer | `0239c`, `0782`, `0892`, `1185d`, `1498d` |
| MGF: bad or duplicate titles, unsorted, intensity outside (0,1], max not 1, non-finite, malformed | all 0 |
| two runs | identical MGF and identical JSON |
| runtime | 152 s wall, 16 workers; per image p50 0.95 s, p95 4.3 s, max 17 s (`1187`) |
| images straightened | 54 (62 panels) |
| header fields (panels) | PEPMASS 576, IONMODE 610, FORMULA 430, CE 143, ADDUCT 77, INSTRUMENT 0, CHARGE 0 |
| header field below the lowest x-axis (never read) | none on any image |
| printed labels with no peak | 468 of 12,197 (3.8%) |

Sanity checks with no truth data: no panel has its tallest bar touching the frame top, and no stack has
panels disagreeing on m/z per pixel by more than 3%. 11 panels have a peak within 4 px of the y-axis
(`0302 0366 0475 0526 0548 0616 0727 0818 1216 1267 1464`) and 2 within 4 px of the right end (`0009 1178`).
`0239` and `0925` show unequal panel boxes, consistent with their tilt mapped back to input coordinates.

## Failures, by priority

### P0: breaks the hand-off

**P0-1. Trying the examples overwrites real results.** The module docstring gives
`python -m biohack.extract --dir submission_files/example_submission_files/example_spectra`. With the default
`--out` and `--mgf` this writes invented data over `outputs/extracted/0001` to `0006` and rebuilds
`submission_files/spectra.mgf` from it. Example ids are the same as real image ids.

- Repro (safe, runs in a temp folder): `uv run pytest tests/test_extract_units.py -k another_folder`
- Where: `main()`, `extract.py:636-659`
- Suggestion: when `--dir` is not the default, require `--out` and `--mgf`, or default both under `outputs/<dir name>/`.
- Status: it has **not** happened; the current submission file matches a fresh run.

### P1: costs many points

**P1-1. Agilent titles lose `PEPMASS`: OCR reads `Product Ion` as `Product lon`.** The pattern at
`extract.py:487` needs `Ion`. Likewise `ESI` can read as `ES|`, which loses `IONMODE` (`extract.py:480`).

- Smallest repro: `read_header("+ES| Product lon (222.1111) CE 30")` returns only the collision energy.
- Synthetic: `header-agilent`, `-inside`, `-small`, `stack-3-header`.
- Real: applying `lon`→`Ion` and `ES|`→`ESI` before parsing recovers **34 PEPMASS and 1 IONMODE** (measured
  outside `src/`). 9 panels still have precursor wording and no PEPMASS:
  `0093 0243 0733c 0907 0925b 0986d 0995 1064b 1424b`.
- Suggestion: accept `[Il1|]on` and `ES[Il1|]`.

### P2: smaller or rarer losses

**P2-1. Formula `O` read as `0` right after an element is not repaired.** `fix_formula` (`extract.py:461`)
needs a digit between the element and the zero.

- Repro: `read_header("C12H15N04")` returns `...N04`.
- Real: 4 panels have an impossible leading-zero count: `0013 0287 0409 0613`.

**P2-2. Rotated, anti-aliased 1 px bars are cut short.** The skew estimate is right, but the straightened
bar wobbles between two columns and `find_bars` needs an unbroken run in one column. A 448 px bar
read as 7 px. If it was the tallest, every intensity in the panel is rescaled.

- Repro: synthetic `rot+3.0-1px-ss` (median intensity error 0.12; `±1.5` gives 0.17). Recall stays 100%,
  so a peak-count score does not show it.
- Not caused by resampling alone (`resampled-black-1px` passes) or seen on 2 px bars.
- Real: few. A one-column-wobble check flags `0457 1159 1204 1510` among straightened panels (not confirmed by eye).
- Suggestion: for isolated bars, measure each column joined with its neighbours.

**P2-3. Tiny bars are lost on straightened images.** Examples at `+1.5°`: 78% recall against 86% flat.

| rotation | -1.5 | -1.2 | -0.5 | 0 | 0.6 | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|---|---|---|---|---|
| recall | 83% | 84% | 85% | 86% | 86% | 85% | 78% | 79% | 85% |

- At 1.5° and 2.0° (the two broken down) all of the change is in `0006` (54/69 flat, 46/69 and 47/69).
  Every missed peak is 3% tall or less.
- `MIN_BAR_PX_TURNED = 1` recovers 3 to 4 peaks there with no extra false peaks on that image; check for noise
  on real straightened images before adopting.
- The flat baseline (86%) is only just above the 85% line, so the rotated tests fail on small drops.

**P2-4. `0239c` loses peaks.** Its x-axis is detected 18 px shorter than its siblings', so panels a and b
cannot borrow its (6-tick) calibration. It yields 1 peak although 3 labels are printed in it. Not reproduced
synthetically (`rot+1.5-stack-3` passes). Possibly a residual tilt or broken axis line; cause unconfirmed.

**P2-5. Pale or anti-aliased slate bars vanish.** `ink_mask` (`extract.py:104`) needs gray < 140, or
saturation > 90.

- Repro: `slate-pale-2px` (`#8c9bab`) and `slate-0.8px` find **no** peaks; `slate-1px-jpeg70` finds 28%.
  Solid `#708090` at 1 or 2 px passes.
- Real: 17 panels are mainly slate, and only 1 of them gains 2 or more bars with a looser mask. Counting
  bluish-grey as ink adds 2 or more bars on 16 panels (15 of them blue/navy), 90 bars in all:
  `0065 0208 0254 0334b 0406c 0572b 0607 0682 0844 0885 0972 1061b 1093 1138 1301 1374`.
  The tallest bar grows on `0572b 0572c 0903 1481`. Gained bars are not verified to be true peaks.

**P2-6. Possible lost peaks that need a person to look.** 90 labels on 69 panels sit exactly where their value
belongs but have no bar or ink under them (0.7% of labels). `tests/full_run_labels.py` lists the ids; the first
are `0058 0064 0095 0116 0157c 0161d 0162c 0179b`. Panels missing over half their labels:
`0081c 0971a 1310d 1327 1472c`. Cause unknown. Look by eye only; do not send these images to a model.

**P2-7. Some formulas do not fit their own panel.** 19 panels have FORMULA and PEPMASS that disagree
(`0103a 0194 0287 0446 0520 0575a 0613 0719 0824 0835d 0924 0925a 1061d 1153 1183a 1397c 1453a 1486 1510`).
Over all 430 formulas, 15 are too light and 12 too heavy for the precursor or heaviest peak under any common
adduct (one-off local check). Each of the 15 has a single formula token, so a fragment annotation being picked
ahead of the right one does not explain them. P2-1 explains a few; the rest are unexplained. Also `0377`
(unknown element) and `0489c` (malformed adduct).

### P3: polish (little or no effect seen on the real images)

| item | repro | real images |
|---|---|---|
| `LC-ESI-…` or `nano-ESI` read as **negative** | `read_header("LC-ESI-QTOF positive")`; synthetic `header-lc-esi-qtof` | 0 panels |
| `[M-H]` with the sign lost is reported **positive** | `read_header("[M-H]")` | not seen |
| `[2M+H]+` and `[M + H]+` give no adduct | unit tests | not seen |
| `CE=40`, `Collision Energy 40`, `CID@40`, `@hcd35` not read | unit tests | energy wording with no CE read on `0224 0341 0690` |
| Inward ticks read as bars (precision 65%) | synthetic `inward-ticks` | no evidence: equal short bars sit on tick positions on 19 panels against 16 in offset controls |
| `CHARGE` is never written | | no charge wording seen |

Not a code fault: `wide-range` (about 0.9 m/z per pixel) scores 61% at a strict 0.5 m/z tolerance because one
pixel is coarser than the tolerance allows. It passes at 1.25 px.

## Limits of this testing

- Synthetic charts use matplotlib's font and renderer. A pass does not prove the real style passes.
- No real image was opened or sent anywhere. "Real" figures come from local scripts that print counts and ids,
  and from heuristics that have not been checked by eye.
- Real-image header checks rest on the same OCR as the extractor: text it cannot read at all is invisible to them.
- The judges' matching tolerance is unknown.

## Repository note for the owner

`submission_files/spectra.mgf` holds extracted data, is tracked, and is hidden from `git status` by a local
skip-worktree flag. The pre-commit hook lets `submission_files/*.mgf` through. The flag does not travel with a
clone, so check what you commit there.

## Scores per synthetic style

m/z errors are in m/z; intensity error is relative to the tallest peak. 3 seeds per style.

| style | recall | precision | med dmz | p95 dmz | med dint | panels | header |
|---|---|---|---|---|---|---|---|
| black-2px | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| black-1px | 100% | 100% | 0.129 | 0.247 | 0.001 | ok | ok |
| red-1px | 100% | 100% | 0.129 | 0.247 | 0.001 | ok | ok |
| green-3px | 100% | 100% | 0.129 | 0.247 | 0.003 | ok | ok |
| navy-2px | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| slate-1px | 100% | 100% | 0.129 | 0.247 | 0.003 | ok | ok |
| slate-2px | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| slate-0.8px | 0% | 0% | nan | nan | nan | ok | ok |
| slate-1px-jpeg70 | 28% | 100% | 0.150 | 0.240 | 0.193 | ok | ok |
| lightslate-1px | 100% | 100% | 0.129 | 0.247 | 0.003 | ok | ok |
| slate-pale-2px | 0% | 0% | nan | nan | nan | ok | ok |
| open-axes | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| frame-5px | 100% | 100% | 0.146 | 0.285 | 0.003 | ok | ok |
| frame-8px | 100% | 100% | 0.120 | 0.261 | 0.007 | ok | ok |
| open-thick-6px | 100% | 100% | 0.114 | 0.266 | 0.005 | ok | ok |
| counts-x10^3 | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| inward-ticks | 100% | 65% | 0.153 | 0.294 | 0.001 | ok | ok |
| from-zero-framed | 100% | 100% | 0.090 | 0.164 | 0.001 | ok | ok |
| from-zero-open | 100% | 100% | 0.090 | 0.164 | 0.001 | ok | ok |
| from-zero-counts-open | 100% | 100% | 0.090 | 0.164 | 0.001 | ok | ok |
| from-zero-small | 100% | 100% | 0.100 | 0.301 | 0.003 | ok | ok |
| one-decimal-ticks | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| narrow-range | 100% | 100% | 0.012 | 0.021 | 0.001 | ok | ok |
| wide-range | 100% | 100% | 0.398 | 0.824 | 0.001 | ok | ok |
| labels-upright | 100% | 100% | 0.053 | 0.200 | 0.001 | ok | ok |
| labels-rotated | 100% | 100% | 0.044 | 0.200 | 0.001 | ok | ok |
| labels-upright-leaders | 100% | 100% | 0.053 | 0.200 | 0.001 | ok | ok |
| labels-rotated-leaders | 100% | 100% | 0.044 | 0.200 | 0.001 | ok | ok |
| cluster-2-on-one-bar | 100% | 100% | 0.052 | 0.160 | 0.001 | ok | ok |
| cluster-3-on-one-bar | 100% | 100% | 0.050 | 0.159 | 0.001 | ok | ok |
| cluster-4-on-one-bar | 100% | 100% | 0.049 | 0.158 | 0.001 | ok | ok |
| cluster-3-stacked-upright | 100% | 100% | 0.050 | 0.159 | 0.001 | ok | ok |
| header-agilent | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | 3 wrong |
| header-agilent-inside | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | 3 wrong |
| header-agilent-small | 100% | 100% | 0.118 | 0.319 | 0.003 | ok | 3 wrong |
| header-bruker | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-shimadzu | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-formula | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-formula-2 | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-formula-cl | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-adduct | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-adduct-neg | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-adduct-na | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-instrument | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| header-lc-esi-qtof | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | 3 wrong |
| no-header-labels-only | 100% | 100% | 0.032 | 0.152 | 0.001 | ok | ok |
| stack-2 | 100% | 100% | 0.064 | 0.161 | 0.001 | ok | ok |
| stack-3 | 100% | 100% | 0.067 | 0.162 | 0.002 | ok | ok |
| stack-4 | 100% | 100% | 0.069 | 0.160 | 0.003 | ok | ok |
| stack-5 | 100% | 100% | 0.072 | 0.167 | 0.003 | ok | ok |
| stack-5-short | 100% | 100% | 0.073 | 0.178 | 0.003 | ok | ok |
| stack-5-ticks-each | 100% | 100% | 0.072 | 0.167 | 0.003 | ok | ok |
| stack-5-open | 100% | 100% | 0.072 | 0.167 | 0.003 | ok | ok |
| stack-3-from-zero | 100% | 100% | 0.087 | 0.164 | 0.002 | ok | ok |
| stack-3-header | 100% | 100% | 0.067 | 0.162 | 0.002 | ok | 3 wrong |
| transparent-png | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| jpeg-70 | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| small-900 | 100% | 100% | 0.118 | 0.319 | 0.003 | ok | ok |
| small-900-1px | 100% | 100% | 0.142 | 0.344 | 0.003 | ok | ok |
| large-3000 | 100% | 100% | 0.075 | 0.130 | 0.002 | ok | ok |
| dense-60 | 100% | 100% | 0.127 | 0.245 | 0.002 | ok | ok |
| dense-120 | 100% | 100% | 0.124 | 0.249 | 0.002 | ok | ok |
| touching-2px | 98% | 100% | 0.071 | 0.164 | 0.002 | ok | ok |
| short-peaks | 100% | 100% | 0.076 | 0.175 | 0.002 | ok | ok |
| rot-3.0-2px | 100% | 100% | 0.068 | 0.180 | 0.001 | ok | ok |
| rot-3.0-1px | 100% | 100% | 0.123 | 0.232 | 0.003 | ok | ok |
| rot-1.5-2px | 100% | 100% | 0.073 | 0.154 | 0.002 | ok | ok |
| rot-1.5-1px | 100% | 100% | 0.148 | 0.267 | 0.002 | ok | ok |
| rot-0.5-2px | 100% | 100% | 0.089 | 0.185 | 0.001 | ok | ok |
| rot-0.5-1px | 100% | 100% | 0.164 | 0.310 | 0.002 | ok | ok |
| rot+0.5-2px | 100% | 100% | 0.081 | 0.178 | 0.001 | ok | ok |
| rot+0.5-1px | 100% | 100% | 0.109 | 0.241 | 0.002 | ok | ok |
| rot+1.0-2px | 100% | 100% | 0.066 | 0.160 | 0.001 | ok | ok |
| rot+1.0-1px | 100% | 100% | 0.129 | 0.247 | 0.002 | ok | ok |
| rot+1.5-2px | 100% | 100% | 0.065 | 0.158 | 0.001 | ok | ok |
| rot+1.5-1px | 100% | 100% | 0.133 | 0.246 | 0.002 | ok | ok |
| rot+2.0-2px | 100% | 100% | 0.070 | 0.144 | 0.001 | ok | ok |
| rot+2.0-1px | 100% | 100% | 0.145 | 0.263 | 0.001 | ok | ok |
| rot+3.0-2px | 100% | 100% | 0.081 | 0.146 | 0.002 | ok | ok |
| rot+3.0-1px | 100% | 100% | 0.156 | 0.265 | 0.003 | ok | ok |
| rot+4.0-2px | 100% | 100% | 0.071 | 0.177 | 0.001 | ok | ok |
| rot+4.0-1px | 100% | 100% | 0.116 | 0.229 | 0.001 | ok | ok |
| rot-1.5-1px-ss | 100% | 100% | 0.075 | 0.170 | 0.166 | ok | ok |
| rot-1.5-2px-ss | 100% | 100% | 0.096 | 0.194 | 0.002 | ok | ok |
| rot+1.5-1px-ss | 100% | 100% | 0.192 | 0.336 | 0.165 | ok | ok |
| rot+1.5-2px-ss | 100% | 100% | 0.048 | 0.155 | 0.001 | ok | ok |
| rot+3.0-1px-ss | 100% | 100% | 0.090 | 0.196 | 0.122 | ok | ok |
| rot+3.0-2px-ss | 100% | 100% | 0.046 | 0.121 | 0.001 | ok | ok |
| resampled-black-1px | 100% | 100% | 0.083 | 0.138 | 0.001 | ok | ok |
| resampled-red-1px | 100% | 100% | 0.043 | 0.107 | 0.001 | ok | ok |
| resampled-slate-2px | 100% | 100% | 0.041 | 0.105 | 0.033 | ok | ok |
| rot+1.5-stack-3 | 100% | 100% | 0.101 | 0.259 | 0.002 | ok | ok |
| rot-1.0-labels | 100% | 100% | 0.044 | 0.200 | 0.002 | ok | ok |
