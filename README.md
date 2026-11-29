# Needles in a Haystack

**Discovering new antibiotics from nature.** Imperial BioHack × Anthropic, Novogaia track.

This repository is your starting point and your submission. Build in it and hand it back.

## The challenge

You're a researcher discovering new antibiotics from nature.

You've run an assay of a natural extract against five known proteins, and you can conclude it contains bioactive compounds that bind to them.

You send the extract off to a collaborator to get the mass spectra. However, your collaborator sends them back to you as a pile of images, and is no longer answering their emails.

**Your task:** work out which compound each spectrum corresponds to, and then which spectrum contains the molecule that binds to each protein.

Some of these compounds have spectra in the reference library. Others only match to molecules we have no spectra for.

## What you are given

| Folder | What is in it |
| --- | --- |
| `data/spectra_images/` | About 1,500 images of MS/MS spectra. Pictures, not data. Some hold several stacked panels. |
| `data/ms_database/` | A reference library of spectra with their structures. |
| `data/proteins/` | Five protein receptors, `target_1.pdb` to `target_5.pdb`, with `pockets.csv` giving the binding site of each. |
| `data/candidates/` | 1,500 candidate structures with no spectra attached. |

**Please do not upload the data provided to a public repository**, such as GitHub. We will provide the code to regenerate it from the source after the hack for you to ship with your repos. `.gitignore` already excludes `data/`; please leave those lines alone.

## What you have to find

Five molecules are hidden in the image pile. Each one binds one of the five proteins.

**Answer with spectrum IDs.**

**The spectrum ID is the image's file name**: `0578.png` is spectrum `0578`, and so is `0578.jpg`. Where an image holds several stacked panels, each panel is a separate spectrum — `0578a`, `0578b`, `0578c`, counting from the top panel down, with the letters printed on the image.

## Information

**1. No internet lookups at run time.** Running on remote compute is fine e.g. Modal, etc... Asking the internet a question is not: no database queries, no web search, no handing an image to a general-purpose model or agent.

After submission we will run your pipeline on a few spectra ourselves to check it works.

**2. You should build your own way of getting peaks out of an image.** 

**3. Where this data comes from**

The spectra are drawn from a public spectral library, credited in `LICENCE.md`. So, **you now know where the answers live. We know you know. Please do not go and fetch them.**

**4. Looking up a protein's known binders is not an answer.** You could read the five PDB files, work out what each protein is, and look up a molecule already known to bind it. We ask for the **spectrum ID** of the picture it came from, so you still have to find it in the pile.

**5. No pre-packaged spectrum-to-structure agents.** Named examples: the Google Antigravity mass spectrometry skills, and the Coley group's `msms-structure-elucidation.skills`. The underlying tools those wrap are fair game.

## Running and submitting

This is a `uv` project. Use `uv`.

```bash
uv sync                    # create the environment
uv add <package>           # add a dependency; this updates pyproject.toml
uv run python -m biohack   # run your code
```

Put your code under `src/biohack/`. Put your answers in `submission_files/`. A filled-in example is in `submission_files/example_submission_files/`.

| File | Format |
| --- | --- |
| `spectra.mgf` | the spectra and metadata you extracted, one block per spectrum, `TITLE=` the spectrum ID |
| `structures.csv` | `spectrum_id, smiles, inchikey14` — either column may be blank |
| `targets.csv` | `target_id, spectrum_id, rank` — which spectrum holds the binder of each protein, up to three guesses per protein (rank your guesses)|
| `poses/target_<n>.sdf` | the docked binder, in the frame of `data/proteins/target_<n>.pdb`. Optional. |
| `proposal.md` | optional notes for yourself; nothing is scored from it |

**On `spectra.mgf`.** Give us spectra, not just peak lists — MGF is the format the rest of the field uses, and it is what you would feed to any downstream tool anyway. Alongside the peaks, record whatever metadata you managed to read off the picture: precursor mass, charge, polarity, adduct, collision energy, instrument etc...

**The metadata is scored**, as part of the 35% for reading the images. Most of that 35% is the peaks and a small part of it is the header. **Only fields that were actually printed on your picture count - Leave a field out if it is not on the picture.**

Make sure to add to this README, under the line below, the commands that reproduce your `submission_files/` from a clean checkout. Keep it short. We will run them on a few spectra to check your pipeline works.

Hand back the whole repository (minus /data) as a zip, including `pyproject.toml` and `uv.lock` so the environment can be rebuilt exactly, **and a two-minute video**. Both are due at **12:00 on Sunday 29 November**.

**What goes in the video:** how you tackled each part — images, molecules, binders — and what you would do if no spectral or molecular database existed (i.e. how you would work out the structure of a never-before-seen molecule from its spectrum). 

## How you are scored

Three quarters of the marks are automatic, from the files in `submission_files/`:

| What | Weight |
| --- | --- |
| Peaks and metadata read off the images | 35% |
| Molecules identified | 25% |
| Binders matched to proteins | 10% |
| Docked pose | 5% |

The remaining 25% is judged by hand from the repository and the video, in four equal parts: approach, presentation, code quality, reproducibility.

**The top three teams then pitch, live, for three minutes.** Teach us your approach, show it working, say where you would take it next, and answer how you would handle a molecule with no library spectrum, no database entry, never seen before — how would you find it? 

**Prizes:** £1,000 grand prize, £500 runner-up. Everyone who takes this track gets strong preference for Novogaia internships next year.

---

## Our approach

**Reading the images.** Panels are found geometrically, where a long vertical axis meets a long
horizontal one, so a stacked image gives several. The x-axis is calibrated by OCR of the printed tick
numbers, with a robust line fit that needs at least 3 agreeing ticks, else it borrows the calibration of
a panel with the same x extent. Each bar is measured as the run of ink rising from the baseline, and
intensities are normalised to the tallest bar rather than to the y-axis maximum, which often extends
past 100. Estimated m/z is then snapped to the printed peak labels where an image has them, read both
upright and rotated. Headers are OCR'd per panel and parsed by regex; only fields actually printed on
the picture are written out.

On the full set this read all 1,545 images into 2,000 spectra and 62,057 peaks in 120 s, with no image
failing to give peaks and no empty panels. Two runs of the same code give a byte-identical MGF. On the
six invented example images provided with the challenge it recovers 86% of peaks at 93% precision.

**Identifying the molecules.** Two searches run over the extracted spectra. Library 1 is a cosine
search of the reference library in `data/ms_database/`, with a 0.02 precursor window where the image
printed one, a 0.07 fragment tolerance, an ion-mode rule, and candidates ranked per molecule rather
than per spectrum. Library 2 covers the molecules with no spectrum at all: it scores the 1,500
structures in `data/candidates/` by predicted fragments, ranking on precursor mass where the image
printed one and on fragment matches where it did not. The merge takes Library 1 when its score reaches
the 0.7 threshold, else the Library 2 call, else Library 1's best guess anyway, so a row is rarely
left blank.

Across the 2,000 spectra that gives 1,196 confident Library 1 calls, 433 from Library 2, 370 Library 1
best guesses below the threshold, and 1 no-call, for 1,850 distinct molecules. The per-spectrum source
and score are in `outputs/pipeline/structures_sources.csv`.

**How accurate that is.** We measured it on 22,000 held-out library spectra per library, each one a
different molecule, degraded to look like the images. Library 1 gets 95.7% right when the source
spectrum is left in the library and 50.1% once that spectrum is removed. Those two numbers bound the
real Library 1 figure, depending on whether a given image's own spectrum is in `data/ms_database/`,
which we cannot tell from the picture. Library 2 gets 51.7%,
split 70.5% where the image printed a precursor mass and 8.3% where it did not: without a mass to
filter on, ranking by predicted fragments alone is weak. Merged at the 0.7 threshold the pipeline is
44.9% honest, and 0.7 is the value with the smallest worst-case shortfall across the mixes we tested.
We also measured a precursor fallback, which ranks by fragments when the printed precursor excludes
every candidate, and rejected it: merged accuracy fell from 44.9% to 41.4%, so it ships as an opt-in
flag that is off. The full tables, thresholds and caveats are in `docs/nightly_testset.md`.

**Picking the binders.** Rather than trust the fast prefilter, we re-docked the whole shortlist at
AutoDock Vina exhaustiveness 16: 1,528 molecules into all five pockets, 7,640 molecule-target pairs,
plus 96 of the molecules the shortlist had excluded. Five ranking rules were then applied to those
scores — raw Vina score, floored ligand efficiency, one target per molecule, Vinardo rescoring, and
both-agree — and the 15 submitted picks are their consensus; the `reason` column of
`src/biohack/manual_picks.csv` records how many of the five back each pick.

The margins deserve stating plainly. On all five targets third place is separated from fourth by less
than 0.5 kcal/mol, and the margins deciding our own picks run from 0.01 to 0.18 kcal/mol, against a
stated Vina error of about 2 kcal/mol. Repeat seeds show the scores are reproducible to 0.01 kcal/mol,
but reproducible is not accurate, and changing the scoring function moves 9 of the 15 slots. So the
rank order within a target is not a result, and these are predicted binders, not measured ones.
`docs/nightly_docking.md` has the rule-by-rule comparison.

**Seeing it work.** `uv run python -m app` opens a local viewer on the pipeline: add images, read them,
run both library searches, and look at the results. It imports the team's own matching code so the
numbers agree with the pipeline's, binds to `127.0.0.1`, and makes no network calls.

## How to reproduce our submission

**Short version.** From a clean checkout, with the challenge data in `data/`:

```bash
brew install tesseract        # Debian/Ubuntu: apt install tesseract-ocr
uv sync
uv run python -m biohack
```

That rebuilds every file in `submission_files/` from the images in `data/spectra_images/`, however
many are there. Docking is skipped by default, because it needs Modal or a conda environment with
Vina; `targets.csv` and `poses/` are rebuilt from the consensus binder picks in
`src/biohack/manual_picks.csv` and the matching poses in `assets/consensus_poses/`, and everything
else is regenerated. A few images take a couple of minutes; all 1,545 take about 3 hours, nearly all of
it Library 1. No stage uses the network unless you ask for `--modal` or `--collect`.

The rest of this section is detail.


Needs [uv](https://docs.astral.sh/uv/) and the Tesseract OCR binary. We used **Tesseract 5.5.5**; other
versions may read some characters differently. The challenge data goes in `data/` as supplied.

```bash
brew install tesseract        # Debian/Ubuntu: apt install tesseract-ocr
uv sync
uv run python -m biohack      # every submission file, from the images
```

The stages, each reading the files of the one before. Every stage has a `--skip-<stage>` flag.

| Stage | Code | Writes |
|---|---|---|
| 1 extract | `biohack.extract` | `outputs/extracted/*.json`, `submission_files/spectra.mgf` |
| 2 library1 | `biohack.run_library1` (spectral search in `data/ms_database/`) | `outputs/ids_library1.csv` |
| 3 library2 | `biohack.library2` (the 1,500 `data/candidates/`), only for spectra Library 1 is unsure of | `outputs/ids_library2.csv` |
| 4 merge | `biohack.__main__` | `submission_files/structures.csv` |
| 5 ligands | `biohack.ligand_mapping`, one id per distinct structure | `outputs/docking_handoff/ligands.csv`, `ligand_map.csv` |
| 6 dock | `biohack.modal_dock` (AutoDock Vina into the five pockets) | `outputs/docking.csv`, `outputs/docking_results/` |
| 7 targets | `biohack.__main__`, from `manual_picks.csv` and this run's docking | `submission_files/targets.csv`, `submission_files/poses/` |
| 8 evaluate | `biohack.evaluate_submission` | its report, `outputs/evaluation/` |

The merge takes Library 1 when its score reaches `--threshold`, else a Library 2 candidate, else
Library 1's best guess anyway.

**Docking needs Modal** (`uv run modal token new` once), or a conda environment with `vina`, `meeko`
and `openbabel`; Vina has no pip wheel. So it has three modes:

| Mode | Command adds | What happens |
|---|---|---|
| default | nothing | Docking is skipped. `targets.csv` and the poses come from `manual_picks.csv` and `assets/consensus_poses/` (below); without them they are left exactly as they are |
| run | `--modal` | Docks the whole shortlist on Modal and waits for it (hours), then installs the picks and poses |
| fetch | `--collect` | Downloads a finished run's results from the Modal volume, docks nothing, installs them |

Results are installed only when they are complete and make a valid `targets.csv`; otherwise nothing
changes. If `src/biohack/manual_picks.csv` exists (`target_id,spectrum_id,rank`, extra columns such
as a reason allowed), its picks take the ranks they name and docking fills the rest. It is checked
first (at most 3 per target, only spectrum ids in `spectra.mgf`) and applied on every run, with or
without new docking results. If `assets/consensus_poses/target_<n>.sdf` holds a pose of exactly the
picked spectra for all five targets, those poses are installed too; otherwise this run's docking
poses are, or with no new docking the existing poses are left alone. `--docking-label smoke` fetches
the 5-molecule test run instead of the full one.

**The binder picks.** The 15 picks in `src/biohack/manual_picks.csv` are the consensus of five ranking
rules applied to the full exhaustiveness-16 re-dock of the shortlist: raw Vina score, floored ligand
efficiency, one target per molecule, Vinardo rescoring, and both-agree (Vina and Vinardo); the
`reason` column records how many of the five rules agree on each pick. See `docs/nightly_docking.md`
for the re-dock and the rule-by-rule comparison.

A full run without docking takes about 3 hours on an 18-core laptop: 2 minutes for the images, about 2.9 hours
for Library 1 (one process; spectra with no printed precursor are compared with the whole library),
and a few for Library 2, which runs in parallel. Intermediate files and logs go in `outputs/pipeline/`.
Only `--modal` and `--collect` use the network.

Rerun later stages without repeating earlier ones:

```bash
uv run python -m biohack --skip-extract                        # libraries onwards
uv run python -m biohack --skip-extract --skip-library1        # Library 2 onwards
uv run python -m biohack --skip-extract --skip-library1 --skip-library2 --threshold 0.8
uv run python -m biohack --skip-extract --skip-library1 --skip-library2 --skip-merge --collect
uv run python -m biohack --help
```

Library 1 checkpoints its progress. If it is interrupted, `--skip-extract` resumes it; a run that
extracts again starts Library 1 over, because its checkpoint then describes old spectra.

### Reading the images on their own

```bash
uv run python -m biohack.extract
```

This reads `data/spectra_images/` and writes `outputs/extracted/<image_id>.json` and
`submission_files/spectra.mgf` (about 2.5 minutes on an 18-core laptop).

It works on any number of images. The command above rebuilds `submission_files/spectra.mgf` from
whatever is in `data/spectra_images/`, even if the file held more spectra before. To try a few images
and leave the full results alone, put them in another folder and give both outputs (both are
required, and neither may be inside `submission_files/` or `outputs/extracted/`):

```bash
uv run python -m biohack.extract --dir <folder> --out outputs/try --mgf outputs/try.mgf
```

A run stops with an error, writing nothing, only if Tesseract is missing, if more than half of the
images give no peaks, or if there are no images.

**`submission_files/spectra.mgf` and git.** The file is tracked, and a run fills it with real data. In
our working copy it is marked skip-worktree so that data is never committed:

```bash
git update-index --skip-worktree submission_files/spectra.mgf
```

The flag is local and does not travel with a clone: set it again after cloning, and check
`git diff --cached` before any commit that touches `submission_files/`.
