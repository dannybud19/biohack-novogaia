# Spectra platform: user flow

Based on the low-fi Figma (screens 01–04) and the code on `main` as of Sat 28 Nov.

## Who it's for and the one job

**A researcher has a folder of spectrum *pictures* and wants to know which ones contain a binder for each protein.**

The platform runs our pipeline on that folder and lets them check the answer at each step before trusting it.

## The rule the whole design follows

The pipeline is automatic. The person **reviews**; they don't hand-edit results.

- The judges re-run our commands from a clean checkout. Anything typed into the UI wouldn't reproduce.
- Hand-typed peak values would also count as derived data, which can't be committed.
- So review decisions become **bug reports** for the extractor, not edits to `spectra.mgf`.

## Flow

```mermaid
flowchart LR
  A[01 Load dataset] --> B[01b Running]
  B --> C[02 Review queue]
  C <--> D[03 Spectrum detail]
  C --> E[04 Shortlist]
  E --> F[05 Binding]
  F --> G[06 Export]
  D -. flag .-> H[(review flags → Danny)]
```

| # | Screen | User does | System does | Backed by |
|---|---|---|---|---|
| 01 | Load dataset | Picks a folder | Counts images and panels (stacked a/b/c). Nothing leaves the machine. | `extract.find_panels` |
| 01b | **Running** *(new)* | Waits; can cancel | Runs extraction → Library 1 → Library 2. Shows per-stage progress and failures. | `biohack.extract`, `run_library1`, `library2` |
| 02 | Review queue | Works through the **least confident first**; filters by style or stacked | Grid with a status for each spectrum | `outputs/extracted/*.json` |
| 03 | Spectrum detail | Checks the overlay and peaks: Confirm / Needs another look / Reject | Draws the detected plot box and bars on the image. Shows each peak's source (label or bar). | `evaluate overlay`, extractor JSON |
| 04 | Shortlist | Compares candidate molecules for a spectrum; selects some for docking | Ranks matches from both libraries with evidence | `outputs/ids_library1.csv`, `ids_library2.csv` |
| 05 | **Binding** *(new)* | Sees 5 proteins × top 3 spectra | Docking score for each pocket → rank 1–3 | Milica's docking → `targets.csv`, `poses/` |
| 06 | **Export** *(new)* | Clicks export | Writes `submission_files/`, runs the validator, shows the reproduce command | `evaluate validate` |

## Fixes to the current Figma

1. **One status vocabulary.**
   - At the moment, 02 says *Hit / Unsure / No signal*, while 03 says *Confirmed / Rejected / Needs another look*.
   - "Hit" reads like "binder found", which is confusing on a screen that is only about reading images.
   - Use the same four everywhere: **Not reviewed · Confirmed · Needs another look · Rejected**.
   - Separately, show an automatic **confidence** dot (high / medium / low) from the extractor.
2. **Sort 02 by confidence, lowest first.** Nobody reviews 1,545 images; people review the 50 the code is unsure about. The header should read "[n] low-confidence to review", not "[n] of [total] reviewed".
3. **04 header:** "[Candidate count] identified from [total] spectra", not "…from [Reviewed count] reviewed". Identification doesn't wait for review. "Reviewed only" can be a filter.
4. **04 needs a per-spectrum view:** spectrum ID → its top candidates. A flat molecule list loses which picture each molecule came from, and the answer is a spectrum ID.
5. **03:** header fields that weren't printed should show "not on image" rather than blank. Those fields are deliberately left out of the MGF.
6. **Add 01b, 05, 06.** Binding and Export are already in the nav but have no frames.

## Running the UI

```bash
uv run python -m biohack.app                                   # data/spectra_images + outputs/extracted
uv run python -m biohack.app --images DIR --extracted DIR      # any other folder, e.g. synthetic renders
```

- **Dependencies:** none beyond the standard library. RDKit is used for formulas if it's installed.
- **Network:** it listens on 127.0.0.1 only.
- **Where review flags go:** `outputs/review/flags.csv` (spectrum ID, status, note), which is gitignored.
- **Confidence dots:** these are a heuristic (no peaks, fewer than 3 peaks, borrowed calibration, no header). They should be replaced once the extractor exports its own score.

## Build order (if we build it)

The UI is for the **video and the pitch**. The score comes from `submission_files/`, so the UI comes after the pipeline is done.

1. 03 Spectrum detail, read-only over the extractor JSON (most demo value; also helps Danny debug)
2. 02 Review queue
3. 04 Shortlist, once Library 1 is merged into main
4. 05 and 06 are mostly tables; do them last

The demo recording uses only `example_spectra/` and synthetic renders, never the challenge images.
