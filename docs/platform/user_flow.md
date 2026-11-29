# Spectra: what the app does

A local window onto the team pipeline. It runs the pipeline on a folder of spectrum images and shows the real work at each step, so a viewer can check every result before trusting it.

```bash
uv run python -m app                         # opens http://127.0.0.1:8765/
uv run python -m app --data PATH             # challenge data somewhere other than ./data
```

The app uses the standard library and the project's own dependencies, binds to 127.0.0.1, and makes no network calls. It imports team code under `src/biohack/` read-only and never edits pipeline output. Each run writes to `outputs/runs/<time>/`, which is gitignored.

## Flow

1. **Start.** Add a folder, run the project data, or run the organisers' example. The example's invented data is labelled on every screen.
2. **Run.** Three stages, each showing its newest real output:
   - Reading images: the spectrum just read, its peaks appearing in m/z order.
   - Matching Library 1: the spectrum above and the matched library spectrum mirrored below, matched peaks tied together, cosine similarity counting up to the reported score.
   - Matching Library 2: the real candidate count at each mass tolerance, then the best candidate's predicted fragments against the observed peaks.

   Finished stages stay clickable, with previous and next through everything they produced. The log is kept in the run folder.
3. **Results.** A quiet line of measured reading accuracy, broken down by image style. Binder picks per protein: choosing one opens its evidence (the structure from its SMILES, the library match, the docking score when there is one, and what is still unknown). Library 2 results are marked as weaker evidence.
4. **Triage.** One small spectrum per panel, virtualised so a full run holds. Each is shaded by the model's state:
   - hit: named by a measured spectrum
   - model unsure: named only from predicted fragments, not named, or the reader left a warning
   - no signal: no peaks read

   Filters for state, layout, format, header and review.
5. **Spectrum detail.** The original image with the detected bars ringed (toggle with space). Every peak says whether its m/z came from a printed label or a bar position, and its error. Confirm with C, reject with R, move with J and K.

## Rules the app keeps

- People review; they don't edit. Confirm and reject go to `outputs/review/flags.csv` as spectrum ID, status and note. The submission is always rebuilt by the pipeline.
- No confidence scores. Every number says where it came from.
- Accuracy figures are read from `docs/extractor/TEST_REPORT.md` and `docs/scores.md`, never estimated in the app. Molecule top-1 shows "not measured yet" until `biohack.evaluate ids` logs it.

## Waiting on the pipeline

- **Which peaks came from a printed label.** The extractor doesn't record it yet, so the app shows "not recorded" and the bar-position bound. A `peak_source` list next to `peaks` in each panel ("label" or "bar" per peak) switches it on.
- **Docking scores.** Read from `docking.csv` in the run folder, or `outputs/docking.csv`, with columns `target_id, spectrum_id, score`.
- **Library spectra in the Library 1 view** come from `cache/library_fast.pkl`, written the first time Library 1 runs.
