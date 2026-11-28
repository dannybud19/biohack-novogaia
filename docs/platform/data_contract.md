# Data contract: what the app reads

The app opens a **run folder**. A synthetic placeholder and the real results use the same layout, so swapping them is choosing which run to open.

```bash
uv run python -m app.synth                      # build a synthetic placeholder run
uv run python -m app.assemble                   # gather the real outputs into a run, then check it
uv run python -m app.assemble --check <run>     # check any run against this contract
uv run python -m app                            # open the app, then pick the run on the start screen
```

## Layout

```
outputs/runs/<time>-<kind>/
  run.json              where the images and data live for this run
  extracted/<id>.json   one per image          biohack.extract (Danny)
  spectra.mgf           one block per panel    biohack.extract (Danny)
  ids_library1.csv      one row per panel      biohack.run_library1 (Milica)
  ids_library2.csv      one row per panel      biohack.library2 (Gerald)
  structures.csv        one row per panel      merge step
  targets.csv           up to 3 per protein    docking (Milica)
  docking.csv           one row per pick       docking (Milica), optional
  poses/target_<n>.sdf  rank-1 pose            docking (Milica), optional
  log.txt               process log            the app
```

`run.json` holds `images` (the image folder), `data` (the folder with `proteins/`, `candidates/` and `ms_database/`), and optionally `cache` (the Library 1 cache) and `"synthetic": true`. A real run uses `data/`.

## Files

**`extracted/<id>.json`**: `{"image": "0578.png", "panels": [...]}`. Each panel has:
- `spectrum_id`: `0578`, or `0578a`, `0578b`, `0578c` for stacked panels, top down
- `peaks`: `[[mz, intensity], ...]`, intensity relative to the tallest bar (0 to 1)
- `header`: only fields printed on the image (`PEPMASS`, `CHARGE`, `IONMODE`, `ADDUCT`, `COLLISION_ENERGY`, `INSTRUMENT_TYPE`, `FORMULA`)
- `plot_box_px`: `[x0, y0, x1, y1]`, with y1 the x-axis, in original image pixels
- `peak_px`: `[[x, y], ...]` for each bar top, same order as `peaks`
- `notes`: the reader's warning, or empty
- `peak_source` *(proposed, optional)*: `"label"` or `"bar"` per peak, same order as `peaks`. Danny's extractor does not write it yet. Without it the app shows "not recorded" and the bar-position error.

**`ids_library1.csv`**: `spectrum_id, smiles, inchikey14, score, n_matched_peaks, runner_up_smiles`. A row for every panel; `smiles` is blank when nothing matched. `score` is cosine similarity.

**`ids_library2.csv`**: `spectrum_id, candidate_id, smiles, inchikey14, score, n_candidates_in_mass_window`.

**`structures.csv`**: `spectrum_id, smiles, inchikey14`, the submission file.

**`targets.csv`**: `target_id, spectrum_id, rank`, the submission file. `target_id` is `1` to `5`.

**`docking.csv`** *(format proposed here)*: `target_id, spectrum_id, score`, docking score in kcal/mol, lower is better.

**`poses/target_<n>.sdf`**: the docked binder in the frame of `data/proteins/target_<n>.pdb`.

## What the synthetic run contains

`python -m app.synth` builds a run with the same files from nothing in `data/`:
- **Molecules:** 24 well-known natural products and food compounds (no antibiotics).
- **Spectra:** each one is built from the fragments `biohack.library2` predicts for its molecule, plus the precursor and a little noise. Charts are drawn with Pillow. 22% of images are stacked; 15% are JPEG.
- **The reader:** simulated. Labelled peaks are exact, others land within a pixel, the smallest bars are sometimes missed, and 3% of panels are unreadable. It writes `peak_source`.
- **Library 1 and Library 2:** the team's own code, run on a synthetic library and on candidates that include close variants of each molecule.
- **Proteins:** five public PDB entries (1HSG, 3PTB, 1EMA, 2LZM, 1UBQ; public domain), each with a pocket centred on its bound ligand or functional residues.
- **Docking scores and poses:** made up. Poses are the molecule placed at the pocket centre, not docked. Their SDF titles say so.

Every synthetic screen carries a "Synthetic placeholder" banner.
