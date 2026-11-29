# Nightly labelled test set: Library 1, Library 2 and the merge threshold

**Status:** final; building stopped at 04:44 because every usable library molecule had been used once (11 batches)  
**Updated:** 2026-11-29 04:52  
**Batches finished:** 11 (22,000 Library 1 + 22,000 Library 2 test spectra, every one a different molecule)  
**Modal spend (estimate from container seconds at list price, x1.1 overhead):** $4.75 of the $25 cap  
**Modal billing:** $6.19 for the `biohack-testset` app, the whole night including smoke tests and two aborted starts (`modal billing report` at 04:51). Other apps on the same workspace are not part of this job.

Numbers only: no structures, SMILES or spectrum ids appear here. Built by `uv run python -m biohack.nightly_testset`; per-spectrum results are in `outputs/nightly_testset/` (gitignored).

## Summary

- **Library 1 with the leak** (source spectrum left in the library): 95.7% (PEPMASS printed 97.6%, none 91.4%).
- **Library 1 without the leak**, every spectrum of the molecule removed by inchikey14 (as asked): 0% by construction, since the answer is then never in the library. Removing only the source spectrum: 50.1% (PEPMASS 54.9%, none 38.8%); 71.7% where another matching spectrum of the molecule exists.
- **Library 2** (true molecule among ~8 candidates per true, with up to 3 same-mass decoys): 51.7% (PEPMASS 70.5%, none 8.3%).
- **Merged at the recommended threshold 0.7:** 44.9% honest, 68.8% with the leak (equal mix, every molecule weighted equally).

## How the spectra were made

Random reference-library spectra (one per molecule, no molecule reused; over the 11 batches every usable molecule was used once, see *Batch by batch* for why that matters), degraded as `outputs/samples/library1_test` was. The recipe was re-measured on those 100 files (96 traced back to their source spectrum):

- peaks under 2% of the base peak dropped;
- the three tallest peaks keep exact m/z (4 dp), as if read from printed labels;
- every other peak gets Gaussian m/z noise, sd 0.05, then is rounded to 2 dp; intensities rounded to 2 dp;
- IONMODE always printed; PEPMASS (exact, 4 dp) kept on 70%, observed 70.0%.

**Library 1 searches** use the pipeline's own `biohack.match.cosine`, with the same 0.02 precursor window, 0.07 fragment tolerance, ion-mode rule and per-molecule ranking as `biohack.match.search`. Each test spectrum is searched once and scored three ways:

| Search | What is removed from the library | Meaning |
|---|---|---|
| with leak | nothing | the old sample sets: the source spectrum itself is in the library |
| leave-one-spectrum-out | the source spectrum only | the molecule can still be found through its other spectra, if it has any |
| leave-molecule-out | every spectrum with the same inchikey14 | the molecule has no library spectrum at all |

**Library 2** runs `biohack.library2.run_csv` unchanged (auto ranking: mass-only when PEPMASS is printed, fragment-only when not) in groups of 100 Library 2 + 100 Library 1 spectra. Each group has its own candidate list of 800: the 100 true molecules, up to 3 same-mass decoys per true molecule (within 10 ppm, drawn from other library molecules and the real candidate list), and random others; candidate ids are shuffled so mass ties are not broken in the truth's favour. Library 2 molecules are searched in Library 1 leave-molecule-out, because by definition they have no reference spectrum.

Same-mass decoys: 61.3% of true molecules got at least one, mean 1.32 each.

Intervals are Wilson 95%.

## Library 1 accuracy (top-1 by inchikey14)

| Search | Subset | n | Correct | 95% CI |
|---|---|---:|---:|---|
| with leak | all | 22,000 | 95.7% | 95.5–96.0 |
| with leak | PEPMASS printed | 15,461 | 97.6% | 97.3–97.8 |
| with leak | no PEPMASS | 6,539 | 91.4% | 90.7–92.0 |
| leave-one-spectrum-out | all | 22,000 | 50.1% | 49.5–50.8 |
| leave-one-spectrum-out | PEPMASS printed | 15,461 | 54.9% | 54.1–55.7 |
| leave-one-spectrum-out | no PEPMASS | 6,539 | 38.8% | 37.6–40.0 |
| leave-molecule-out | all | 22,000 | 0.0% | 0.0–0.0 |
| leave-molecule-out | PEPMASS printed | 15,461 | 0.0% | 0.0–0.0 |
| leave-molecule-out | no PEPMASS | 6,539 | 0.0% | 0.0–0.1 |

Leave-molecule-out is 0% by construction: once every spectrum of the molecule is gone, the right inchikey14 cannot come back from a library search. It is still the right test for what Library 1 does when the answer is not there, which is what the threshold has to catch (next section). The honest *accuracy* figure is leave-one-spectrum-out.

Leave-one-spectrum-out, only where the answer is still findable (another library spectrum of the same molecule, same ion mode, and inside the 0.02 precursor window when PEPMASS is printed): 15,372 spectra, 71.7% correct (71.0–72.4); with PEPMASS 80.8% of 10,499, without 52.1% of 4,873. The other 30.1% of Library 1 test spectra have no such second spectrum, so without the leak Library 1 cannot find them at all.

### How often Library 1 is confidently wrong

Share of spectra whose top Library 1 hit scores at or above the threshold, and how many of those hits are right.

| Threshold | L1 set, honest: ≥ t | of which correct | L2 set (answer absent): ≥ t | L1 set, with leak: ≥ t | of which correct |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 79.2% | 59.3% | 53.0% | 100.0% | 95.7% |
| 0.6 | 72.2% | 61.5% | 42.7% | 99.9% | 95.7% |
| 0.7 | 61.6% | 64.3% | 31.1% | 98.9% | 95.8% |
| 0.8 | 45.2% | 65.1% | 19.7% | 94.2% | 95.9% |
| 0.9 | 21.4% | 59.3% | 9.8% | 67.8% | 95.3% |

## Library 2 accuracy (top-1 candidate is the true molecule)

| Subset | n | Correct | 95% CI | No call | Mean candidates in mass window |
|---|---:|---:|---|---:|---:|
| all | 22,000 | 51.7% | 51.1–52.4 | 0.0% | 2.50 |
| PEPMASS printed | 15,356 | 70.5% | 69.8–71.3 | 0.0% | 2.50 |
| no PEPMASS | 6,644 | 8.3% | 7.6–9.0 | 0.0% | n/a (no mass filter) |

By number of same-mass decoys planted next to the true molecule:

| Decoys | n | Correct with PEPMASS | Correct without PEPMASS |
|---:|---:|---:|---:|
| 0 | 8,510 | 98.6% | 10.0% |
| 1 | 4,363 | 68.6% | 9.4% |
| 2 | 2,728 | 55.7% | 6.1% |
| 3 | 6,399 | 41.2% | 6.1% |

With PEPMASS the pipeline ranks by mass error alone, so a same-mass isomer decoy is a coin toss; without PEPMASS it ranks every candidate by predicted fragments.

## Merged accuracy by threshold

The merge rule from `biohack.__main__.choose_structure`: Library 1 if its score reaches the threshold, else the Library 2 call, else Library 1's best guess. The test population is the Library 1 set and the Library 2 set in equal numbers. Library 2 spectra always get the leave-molecule-out search. Library 1 spectra get the leave-one-spectrum-out search (honest) or the full library (with leak).

| Threshold | Merged, honest | 95% CI | L1 part | L2 part | PEPMASS | no PEPMASS | Merged, with leak |
|---:|---:|---|---:|---:|---:|---:|---:|
| 0.5 | 41.8% | 41.4–42.3 | 49.6% | 34.1% | 51.4% | 19.4% | 64.9% |
| 0.6 | 43.6% | 43.2–44.1 | 49.0% | 38.3% | 54.0% | 19.5% | 67.0% |
| 0.7 | 44.9% | 44.4–45.4 | 47.5% | 42.3% | 56.0% | 19.0% | 68.8% |
| 0.8 | 44.9% | 44.4–45.4 | 44.0% | 45.8% | 57.2% | 16.0% | 69.7% |
| 0.9 | 43.1% | 42.6–43.6 | 37.6% | 48.6% | 57.5% | 9.5% | 65.9% |

### Sensitivity to the Library 1 : Library 2 mix

The equal mix above is a choice. Merged honest accuracy if the real images were mostly one kind or the other:

| Threshold | 25% L1 | 50% L1 | 75% L1 |
|---:|---:|---:|---:|
| 0.5 | 37.9% | 41.8% | 45.7% |
| 0.6 | 41.0% | 43.6% | 46.3% |
| 0.7 | 43.6% | 44.9% | 46.2% |
| 0.8 | 45.3% | 44.9% | 44.4% |
| 0.9 | 45.8% | 43.1% | 40.4% |

Best threshold per mix: 25% L1 → 0.9, 50% L1 → 0.7, 75% L1 → 0.6.

Estimate of the real mix: the share of real spectra with a Library 1 score at or above t, set against the test-set rates (counts from `outputs/ids_library1.csv`, read only):

| t | real ≥ t | L1 test ≥ t | L2 test ≥ t | implied L1 share |
|---:|---:|---:|---:|---:|
| 0.5 | 87.2% | 79.2% | 53.0% | 100% |
| 0.6 | 76.2% | 72.2% | 42.7% | 100% |
| 0.7 | 59.8% | 61.6% | 31.1% | 94% |
| 0.8 | 39.4% | 45.2% | 19.7% | 77% |
| 0.9 | 16.4% | 21.4% | 9.8% | 57% |

The implied share is not constant across thresholds (100% at the low end, 57% at 0.9): real images do not score exactly like these test spectra; they have fewer very high scores, as extraction noise on top of the recipe would cause. So this pins the mix only loosely: at every threshold it says at least 57% of real spectra behave like Library 1 molecules.

### Is the best threshold really better? (paired bootstrap)

Spectra resampled with replacement 2,000 times, Library 1 and Library 2 sets separately, all thresholds scored on the same resample (a tie goes to the lower threshold):

| Threshold | Mean merged, honest | 95% interval | Resamples where it is the best |
|---:|---:|---|---:|
| 0.5 | 41.8% | 41.4–42.3 | 0% |
| 0.6 | 43.6% | 43.1–44.1 | 0% |
| 0.7 | 44.9% | 44.4–45.4 | 51% |
| 0.8 | 44.9% | 44.4–45.4 | 49% |
| 0.9 | 43.1% | 42.6–43.6 | 0% |

### Finer grid (honest, equal mix)

| t | 0.40 | 0.45 | 0.50 | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 | 0.80 | 0.85 | 0.90 | 0.95 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| merged | 39.6% | 40.7% | 41.8% | 42.8% | 43.6% | 44.4% | 44.9% | 45.1% | 44.9% | 44.1% | 43.1% | 42.5% |

### Batch by batch (honest, equal mix)

**The batches are not interchangeable samples.** The sampler shuffled library *spectra* and took the first unused molecule each time, so early batches are close to drawing images spectrum by spectrum (molecules with many library spectra come up first), and the last batches hold what was left: molecules with one or two spectra, which leave-one-spectrum-out often cannot find. That is why accuracy falls and the best threshold rises in batches 9–11. Pooled, the 11 batches use every usable library molecule once, so the pooled tables above weight every molecule equally; the next section reweights them spectrum by spectrum.

| Batch | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | best |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 46.0% | 47.4% | 48.1% | 47.3% | 44.1% | 0.7 |
| 2 | 45.3% | 46.6% | 47.2% | 46.4% | 43.9% | 0.7 |
| 3 | 44.8% | 45.8% | 46.3% | 46.0% | 43.7% | 0.7 |
| 4 | 44.9% | 46.7% | 47.2% | 46.2% | 43.5% | 0.7 |
| 5 | 45.2% | 46.5% | 47.2% | 46.8% | 44.4% | 0.7 |
| 6 | 44.4% | 45.8% | 46.9% | 46.5% | 43.8% | 0.7 |
| 7 | 43.8% | 45.5% | 46.6% | 45.9% | 44.2% | 0.7 |
| 8 | 42.6% | 44.5% | 45.9% | 45.8% | 44.4% | 0.7 |
| 9 | 40.2% | 42.1% | 43.6% | 44.4% | 43.0% | 0.8 |
| 10 | 33.9% | 36.7% | 39.1% | 40.5% | 39.9% | 0.8 |
| 11 | 28.9% | 32.5% | 35.8% | 38.1% | 39.3% | 0.9 |

Batches won: 0.5: 0, 0.6: 0, 0.7: 8, 0.8: 2, 0.9: 1.

## Spectrum by spectrum: the same results reweighted

If the challenge drew its images spectrum by spectrum, molecules with many library spectra are over-represented, and those are exactly the ones Library 1 can still find without the leak. Each test spectrum below is weighted by the number of library spectra its molecule has (mean 3.6 per molecule).

| Measure | all | PEPMASS printed | no PEPMASS |
|---|---:|---:|---:|
| Library 1, with leak | 96.0% | 97.7% | 92.2% |
| Library 1, leave-one-spectrum-out | 61.5% | 67.1% | 48.2% |
| Library 2 | 50.7% | 69.4% | 7.2% |

| Threshold | Merged, honest, weighted | 75% L1 | Merged, with leak, weighted |
|---:|---:|---:|---:|
| 0.5 | 47.5% | 54.2% | 65.1% |
| 0.6 | 49.1% | 54.6% | 67.0% |
| 0.7 | 49.9% | 54.1% | 68.7% |
| 0.8 | 49.3% | 51.6% | 69.6% |
| 0.9 | 46.7% | 46.2% | 65.9% |

## Recommendation

Accuracy (honest) in each plausible scenario, and each threshold's worst shortfall from the best threshold for that scenario:

| Scenario | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---:|---:|---:|---:|---:|
| molecule-weighted, 50% L1 | 41.8% | 43.6% | 44.9% | 44.9% | 43.1% |
| molecule-weighted, 75% L1 | 45.7% | 46.3% | 46.2% | 44.4% | 40.4% |
| spectrum-weighted, 50% L1 | 47.5% | 49.1% | 49.9% | 49.3% | 46.7% |
| spectrum-weighted, 75% L1 | 54.2% | 54.6% | 54.1% | 51.6% | 46.2% |
| **worst shortfall** | 3.1 pts | 1.3 pts | 0.5 pts | 3.0 pts | 8.3 pts |

**Recommended threshold: 0.7.** It has the smallest worst-case shortfall (0.5 points) across the scenarios above (the 25% Library 1 mix is left out because the real-score comparison puts the real share at 57% or more). On the pooled equal mix the best single value is 0.7; with the leak it would be 0.8. Trust the honest figures: the leak puts the exact image spectrum in the library, which rewards trusting Library 1 more than it deserves when the answer is not there. 0.6 would lose up to 1.3 points. 0.8 would lose up to 3.0 points.

## The precursor fallback: measured and rejected

Library 2 has an optional fallback for the case where the precursor mass printed on the image excludes every candidate: instead of giving up, it ranks candidates by fragment evidence alone, requiring at least one matched fragment and refusing to call a tie between structures. It sounded like free recall, so we measured it on this same test set, with and without the flag, over both the full and leave-one-spectrum-out searches.

It loses accuracy. Merged honest accuracy falls from **44.9% to 41.4%**, and on the spectra that print a precursor from **56.0% to 51.0%**. Spectra with no printed precursor are unaffected, necessarily: the fallback only fires when a reported precursor window empties the candidate list. What it does is turn no-calls into calls, and most of those calls are wrong — the confidently-wrong failure the merge threshold exists to limit. A blank row costs one molecule; a wrong row that looks like a call is worse, because nothing downstream knows to distrust it.

So the fallback ships as `--precursor-fallback`, **off by default**, and the submitted run does not use it. Per-spectrum results for this comparison are in `outputs/fallback_eval/` (gitignored). These figures were computed from those files, not by `biohack.nightly_testset`, so a regenerated report will drop this section — re-add it if you rebuild the report.
