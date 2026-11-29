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
  extracted/<id>.json              one per image            biohack.extract
  spectra.mgf                      one block per panel      biohack.extract
  ids_library1.csv                 one row per panel        biohack.run_library1
  ids_library2.csv                 one row per panel        biohack.library2
  structures.csv                   one row per panel        biohack.__main__ merge
  structures_sources.csv           one row per panel        biohack.__main__ merge, optional
  docking_handoff/ligands.csv      one row per molecule     biohack.__main__ ligands, optional
  docking_handoff/ligand_map.csv   spectrum to molecule     biohack.__main__ ligands, optional
  docking.csv                      one row per molecule and protein   biohack.modal_dock, optional
  targets.csv                      up to 3 per protein      biohack.__main__ targets
  manual_picks.csv                 hand picks               src/biohack/manual_picks.csv, optional
  poses/target_<n>.sdf             one record per pick      biohack.modal_dock, optional
  evaluation/binder_handoff_audit.csv  one row per pick     biohack.evaluate_submission, optional
  evaluation/report.txt            the evaluator's report   biohack.evaluate_submission, optional
  log.txt                          process log              the app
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

**`structures_sources.csv`**: `spectrum_id, source, score`. `source` is `library1` (score at or above the merge threshold), `library2`, `library1_guess` (below the threshold, nothing better) or `none`. The app labels each molecule with it.

**`docking_handoff/ligands.csv`** and **`ligand_map.csv`**: the distinct molecules sent to docking (`ligand_id, smiles`) and which spectra proposed each one.

**`docking.csv`**: every molecule and protein pair docking scored, in `biohack.dock.DOCKING_COLUMNS`: `spectrum_id, target_id, score, pose_file, ligand_id, smiles, molecular_weight, rank_in_target, fast_score, refined_score, exhaustiveness, all_spectrum_ids, error`. Scores are Vina kcal/mol, lower is better; `score` is the refined score when there is one. Only `target_id, spectrum_id, score` are required. The app shows the shortlist per protein, where each pick ranks among everything docked, both runs, and other spectra of the same molecule.

**`manual_picks.csv`**: `target_id, spectrum_id, rank`, plus any extra columns such as `reason`. The app marks those picks "hand" and shows the reason.

**`poses/target_<n>.sdf`**: the docked binders in the frame of `data/proteins/target_<n>.pdb`, one record per pick, each tagged `spectrum_id`. The explorer shows the pose of the pick you choose.

**`evaluation/binder_handoff_audit.csv`**: `biohack.evaluate_submission`'s trace of each pick (`status`, `reason`). It is shown with each pick and summed under Submission.

## What the synthetic run contains

`python -m app.synth` builds a run with the same files from nothing in `data/`:
- **Molecules:** 24 well-known natural products and food compounds (no antibiotics).
- **Spectra:** each one is built from the fragments `biohack.library2` predicts for its molecule, plus the precursor and a little noise. Charts are drawn with Pillow. 22% of images are stacked; 15% are JPEG.
- **The reader:** simulated. Labelled peaks are exact, others land within a pixel, the smallest bars are sometimes missed, and 3% of panels are unreadable. It writes `peak_source`.
- **Library 1 and Library 2:** the team's own code, run on a synthetic library and on candidates that include close variants of each molecule.
- **Merge, ligand map, pick layering and evaluation:** the team's own code (`biohack.__main__` stages 4, 5 and 7, `biohack.evaluate_submission`), pointed at the run. `python -m app.synth --downstream <run>` redoes only these.
- **One hand pick** in `manual_picks.csv`, so the "hand" label can be seen.
- **Proteins:** five public PDB entries (1HSG, 3PTB, 1EMA, 2LZM, 1UBQ; public domain), each with a pocket centred on its bound ligand or functional residues.
- **Docking scores and poses:** made up, in `biohack.modal_dock`'s columns: every shortlisted molecule scored in every pocket, the best eight refined, three poses per protein. Poses are the molecule placed at the pocket centre, not docked; their SDF tags say so.

Every synthetic screen carries a "Synthetic placeholder" banner.
