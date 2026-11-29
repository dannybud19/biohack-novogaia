# Docking (phase 2) — build log

Built overnight 28–29 Nov. Everything lives in two new files; no existing
file was changed.

- `src/biohack/dock.py` — the testable half: receptor cleaning, the
  shortlist filter, SMILES to 3D PDBQT, pose to SDF, and the submission
  writers. Pure Python + RDKit, no network.
- `src/biohack/modal_dock.py` — the Modal app: the image, the two docking
  passes, and the ranking.

**No results, scores, spectrum ids or SMILES appear in this file on
purpose.** `docs/` is committed, and the briefing's rule 6 says nothing
derived from the data may be. The numbers live in `outputs/docking.csv`,
which stays ignored. See "Collecting the results" below.

## How to run it

```sh
modal run src/biohack/modal_dock.py --smoke     # 5 molecules, ~2 min, writes to outputs/ only
modal run --detach src/biohack/modal_dock.py    # the whole shortlist
python -m biohack.dock shortlist                # what would be docked, no Modal
python -m biohack.dock receptors                # what receptor cleaning keeps
```

Run the smoke test first. It exercises every step end to end — receptor
prep, ligand prep, Vina, pose conversion, and all three output files — and
costs about two minutes.

## Collecting the results

The screen runs **on the worker**, not on the laptop, and writes to a Modal
volume. A detached run therefore finishes even if the machine that started
it sleeps. If the laptop is still connected when it ends, the files are
downloaded automatically. Otherwise:

```sh
modal volume get biohack-docking-results full/docking.csv outputs/docking.csv
modal volume get biohack-docking-results full/targets.csv submission_files/targets.csv
modal volume get biohack-docking-results full/poses      submission_files/poses
modal app list                                  # is it still going?
modal app logs <app-id>                         # what it is doing
```

`targets.csv` and the poses are **not committed** — they are skip-worktree
locally and go only into the final zip.

## What it does

**Receptors.** Waters go. Known buffer and cryoprotectant residues go
(glycerol, formate, sulfate, chloride, the usual list) even when they sit in
the pocket, because they are artefacts of crystallisation and would block
it. Everything else hetero survives if any of its atoms lies inside the
pocket box widened by 2 Å. That single rule, with no residue named per
target, keeps exactly the cofactors the briefing expects: target 1's NADPH,
target 2's pterin and its magnesium, target 4's magnesium, target 5's
nickel, and nothing for target 3. It also correctly drops the second copy of
a cofactor sitting in another chain's pocket. Hydrogens are added at pH 7.4
and the result converted to rigid PDBQT by Open Babel.

One wrinkle: Vina 1.2 cannot type nickel, so that atom is stripped from
target 5's receptor after conversion and the drop is reported. The rest of
that pocket is unaffected.

**Shortlist.** From `submission_files/structures.csv`. Gerald's
`build_ligand_mapping` assigns the stable `LIG_` ids and keeps the spectrum
provenance; this adds the filter. Dropped: over 700 Da, molecules with an
element Vina cannot type, fewer than 6 heavy atoms, lipid-like, sugar-like,
and duplicates. Salts are reduced to their largest fragment first.

- *lipid-like* = eight unbranched non-ring CH2 in a row, or no ring at all
  and 12+ rotatable bonds.
- *sugar-like* = has a furanose/pyranose ring (one ring oxygen, all sp3, 3+
  exocyclic hydroxyls) **and** the sugar covers 60%+ of the heavy atoms.
  Deliberately conservative: a glycosylated natural product keeps its
  aglycone, which is usually the part that binds, so glycosides are docked.
- *duplicates* are merged on canonical SMILES, not just on the exact string,
  so two spectra that wrote the same molecule differently collapse to one.

Every input row is accounted for: kept + dropped equals the row count. The
reason counts print at the start of every run.

**Ranking is per distinct molecule, not per spectrum.** `targets.csv` wants
three *distinct* spectrum ids per target, so letting one molecule take two
slots under two spectrum ids would waste a guess. Merged duplicates are
reported under one representative spectrum id; every id is kept in
`docking.csv`'s `all_spectrum_ids`.

**Docking.** Fast pass at exhaustiveness 4 over the shortlist against all
five targets, then the top 30 per target re-docked at exhaustiveness 16 with
poses kept. Vina seed is fixed at 42, so a rerun reproduces the scores.
Affinity maps are computed once per chunk and reused across the ligands in
it — that is the expensive part, so chunking by target matters.

**Poses.** `submission_files/poses/target_n.sdf`, top 3 per target, with
spectrum id, ligand id, score and SMILES as tags. Vina never moves the
receptor, so these are already in the receptor's frame, which is what the
deliverable asks for. Verified on the smoke run: every pose atom falls
inside its pocket box and the SDF round-trips through RDKit with
stereochemistry intact.

## Things that went wrong, so nobody repeats them

1. **`pip install vina` does not work.** There are no wheels; it builds from
   source, needs Boost, and Vina 1.2.5's C++ does not compile under Debian's
   current g++ (`parallel_mc.cpp` fails). Use conda-forge instead —
   `micromamba_install("vina=1.2.5", channels=["conda-forge"])` gives a
   working Python API *and* CLI in seconds.
2. **meeko 0.8.0 imports `scipy` and `gemmi` at module load** without
   declaring either. Both must be in the image or every ligand fails with
   `ModuleNotFoundError` at the `from meeko import ...` line.
3. **Do not pass a `modal.Dict` handle as a function argument.** The first
   version parked receptors in an ephemeral Dict and passed it to
   `starmap`; `Dict.ephemeral()` is an async context manager and the client
   hung before launching a single container — image built, zero tasks, no
   error. Receptors now go on a volume attached through the decorator.
4. **Failures must be loud.** An early run reported "0 scores" and carried
   on quietly, which hid cause 2 completely. `dock_chunk` now returns the
   full traceback with each failed row, `_report_failures` groups them and
   prints one in full, and a pass where *everything* failed aborts the run
   instead of writing an empty submission.

## Notes for whoever picks this up

- Receptor PDBQTs are cached on the `biohack-docking-receptors` volume,
  keyed by a hash of the cleaned receptor. Change the cleaning rules and the
  key changes, so a stale pocket can never be reused by accident.
- `--limit N` docks only the first N molecules; `--refine-top`,
  `--fast-exhaustiveness` and `--refine-exhaustiveness` are all flags.
- The filter thresholds are arguments to `build_shortlist`, not constants
  buried in it, so loosening the 700 Da cut or keeping lipids is a one-line
  change if there is time to dock more.
- Worth doing if there is time: check a pocket in PyMOL against the box, and
  re-dock the top few at exhaustiveness 32.
