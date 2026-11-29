"""Validate submission inputs and score labelled molecule predictions."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from functools import lru_cache
from dataclasses import dataclass
from pathlib import Path

from biohack.audit_handoff import TRACE_COLUMNS, audit_handoff
from biohack.library2 import read_panels


STRUCTURE_COLUMNS = ("spectrum_id", "smiles", "inchikey14")
TARGET_COLUMNS = ("target_id", "spectrum_id", "rank")
TARGET_IDS = ("1", "2", "3", "4", "5")


@dataclass(frozen=True)
class MoleculePrediction:
    smiles: str
    inchikey14: str
    inchikey: str = ""

    @property
    def is_empty(self) -> bool:
        return not (self.smiles or self.inchikey14 or self.inchikey)


def read_extraction(path: Path) -> dict[str, dict]:
    panels = {}
    for panel in read_panels(path):
        sid = panel["spectrum_id"]
        if sid in panels:
            raise ValueError(f"{path}: duplicate extracted spectrum_id {sid!r}")
        panels[sid] = panel
    return panels


def _submission_rows(path: Path, fields: tuple[str, ...], kind: str, *, optional=(), ordered=False):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        try:
            header = next(reader, [])
            duplicates = {name for name in header if header.count(name) > 1}
            if duplicates:
                raise ValueError(f"{path}: repeated CSV column names: {', '.join(sorted(duplicates))}")
            missing = set(fields) - set(header)
            extra = set(header) - set(fields) - set(optional)
            if missing or extra:
                details = []
                if missing:
                    details.append(f"missing columns: {', '.join(sorted(missing))}")
                if extra:
                    details.append(f"unexpected columns: {', '.join(sorted(extra))}")
                raise ValueError(f"{path}: expected final {kind}.csv header "
                                 f"({', '.join(fields)}); {'; '.join(details)}")
            if ordered and tuple(header) != fields:
                raise ValueError(f"{path}: expected header in this order: {','.join(fields)}")
            for values in reader:
                if len(values) != len(header):
                    raise ValueError(f"{path}:{reader.line_num}: malformed row: "
                                     f"expected {len(header)} fields, found {len(values)}")
                yield reader.line_num, dict(zip(header, values))
        except csv.Error as error:
            raise ValueError(f"{path}:{reader.line_num}: malformed CSV: {error}") from error


def _check_spectrum(sid: str, extracted_ids, location: str) -> None:
    if not sid.strip():
        raise ValueError(f"{location}: spectrum_id must be nonempty")
    if extracted_ids is not None and sid not in extracted_ids:
        raise ValueError(f"{location}: spectrum_id {sid!r} absent from extraction")


def read_molecule_predictions(path: Path, extracted_ids) -> dict[str, MoleculePrediction]:
    """A present blank row is an empty prediction; an absent key is a missing row."""
    predictions = {}
    for line, row in _submission_rows(path, STRUCTURE_COLUMNS, "structures"):
        location = f"{path}:{line}"
        sid = row["spectrum_id"]
        _check_spectrum(sid, extracted_ids, location)
        if sid in predictions:
            raise ValueError(f"{location}: duplicate molecule spectrum_id {sid!r}")
        predictions[sid] = MoleculePrediction(row["smiles"].strip(), row["inchikey14"].strip())
    return predictions


def read_binder_predictions(path: Path, extracted_ids=None) -> dict[str, dict[int, str]]:
    """Index picks per target and rank. A blank spectrum ID is an empty pick."""
    targets: dict[str, dict[int, str]] = {}
    seen_picks: set[tuple[str, str]] = set()
    for line, row in _submission_rows(path, TARGET_COLUMNS, "targets", ordered=True):
        location = f"{path}:{line}"
        target, sid = row["target_id"], row["spectrum_id"]
        _check_target(target, location)
        try:
            rank = int(row["rank"])
            if rank not in (1, 2, 3):
                raise ValueError
        except ValueError as error:
            raise ValueError(f"{location}: rank must be an integer from 1 to 3") from error
        if sid:
            _check_spectrum(sid, extracted_ids, location)
            if (target, sid) in seen_picks:
                raise ValueError(f"{location}: duplicate binder spectrum_id {sid!r} for target {target!r}")
            seen_picks.add((target, sid))
        picks = targets.setdefault(target, {})
        if rank in picks:
            raise ValueError(f"{location}: duplicate rank {rank} for target {target!r}")
        picks[rank] = sid
    for target, picks in targets.items():
        ranks = sorted(picks)
        guess_ranks = sorted(rank for rank, sid in picks.items() if sid)
        if ranks != list(range(1, len(ranks) + 1)) or guess_ranks != list(range(1, len(guess_ranks) + 1)):
            raise ValueError(f"{path}: ranks for target {target!r} must be consecutive starting at 1")
    return targets


def _check_target(target: str, location: str) -> None:
    if target not in TARGET_IDS:
        raise ValueError(f"{location}: unknown target_id {target!r}; expected 1 to 5")


def read_binder_answers(path: Path) -> dict[str, str]:
    answers = {}
    for line, row in _submission_rows(path, ("target_id", "spectrum_id"), "binder answers"):
        location = f"{path}:{line}"
        target, sid = row["target_id"], row["spectrum_id"]
        _check_target(target, location)
        if target in answers:
            raise ValueError(f"{location}: duplicate binder answer for target {target!r}")
        _check_spectrum(sid, None, location)
        answers[target] = sid
    if not answers:
        raise ValueError(f"{path}: no labelled targets")
    return answers


def report_binder_scores(predictions, answers=None) -> None:
    top1 = top3 = 0
    for target in TARGET_IDS:
        picks = predictions.get(target, {})
        count = sum(bool(sid) for sid in picks.values())
        if answers is None or target not in answers:
            print(f"Target {target}: {count} guesses; correct rank: unavailable")
            continue
        rank = next((rank for rank, sid in picks.items() if sid == answers[target]), None)
        top1 += rank == 1
        top3 += rank is not None
        print(f"Target {target}: {count} guesses; correct rank: {rank if rank is not None else 'miss'}")
    if answers is None:
        print("Binder top-1 and top-3: unavailable (no answer key)")
    else:
        print(f"Binder top-1: {top1}/{len(answers)}; top-3: {top3}/{len(answers)}")


WORKING_COLUMNS = {
    "library1": ("score", "n_matched_peaks", "runner_up_smiles"),
    "library2": ("candidate_id", "score", "n_candidates_in_mass_window"),
}
OUTCOMES = ("correct", "wrong", "no_call", "missing", "invalid")


def read_scoring_rows(path: Path, *, library: str | None = None, answers: bool = False):
    """Read a labelled benchmark or a completed prediction from one source."""
    metadata = ("candidate_id",) if answers else WORKING_COLUMNS.get(library, ())
    optional = ("smiles", "inchikey14", "inchikey", *metadata)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream), [])
    if not {"smiles", "inchikey14", "inchikey"}.intersection(header):
        raise ValueError(f"{path}: expected a smiles, inchikey14, or inchikey column")
    rows = {}
    for line, row in _submission_rows(path, ("spectrum_id",), "molecule scoring", optional=optional):
        sid = row["spectrum_id"]
        if not sid.strip() or sid in rows:
            raise ValueError(f"{path}:{line}: blank or duplicate spectrum_id {sid!r}")
        rows[sid] = MoleculePrediction(*(row.get(name, "").strip()
                                        for name in ("smiles", "inchikey14", "inchikey")))
    return rows


@lru_cache(maxsize=4096)
def _key_from_smiles(smiles: str) -> str:
    from rdkit import Chem, rdBase

    params = Chem.SmilesParserParams()
    params.parseName = False
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles, params)
        key = Chem.MolToInchiKey(molecule) if molecule is not None else ""
    if not key:
        raise ValueError("invalid SMILES or unable to derive InChIKey")
    return key


def connectivity_key(row: MoleculePrediction) -> str:
    keys = [key for key in (row.inchikey14, row.inchikey) if key]
    for key in keys:
        if not re.fullmatch(r"[A-Z]{14}(?:-[A-Z]{10}-[A-Z])?", key):
            raise ValueError("malformed InChIKey")
    if row.smiles:
        keys.append(_key_from_smiles(row.smiles))
    if not keys:
        raise ValueError("no molecular identifier")
    if len({key[:14] for key in keys}) != 1 or len({key for key in keys if len(key) > 14}) > 1:
        raise ValueError("provided molecular identifiers disagree")
    return keys[0][:14]


def score_molecules(predictions, answers, *, extraction=None) -> list[dict]:
    if not answers:
        raise ValueError("answer CSV contains no labelled spectra")
    extras = predictions.keys() - answers.keys()
    if extras:
        raise ValueError(f"{len(extras)} prediction IDs absent from answer CSV; first: {min(extras)!r}")
    if extraction is not None:
        absent = answers.keys() - extraction.keys()
        if absent:
            raise ValueError(f"{len(absent)} answer IDs absent from extraction; first: {min(absent)!r}")
    audit = []
    for sid, answer in answers.items():
        try:
            expected = connectivity_key(answer)
        except ValueError as error:
            raise ValueError(f"invalid answer for {sid!r}: {error}") from error
        prediction = predictions.get(sid)
        observed = ""
        if prediction is None:
            outcome, reason = "missing", "no prediction row"
        elif prediction.is_empty:
            outcome, reason = "no_call", "present row with blank SMILES and keys"
        else:
            try:
                observed = connectivity_key(prediction)
            except ValueError as error:
                outcome, reason = "invalid", str(error)
            else:
                agrees = observed == expected
                outcome = "correct" if agrees else "wrong"
                reason = "connectivity agrees" if agrees else "connectivity differs"
        pepmass = ""
        if extraction is not None:
            header = extraction[sid]["header"]
            pepmass = "with" if any(key.upper() == "PEPMASS" and value is not None
                                    and str(value).strip() for key, value in header.items()) else "without"
        audit.append({
            "spectrum_id": sid, "reported_pepmass": pepmass, "outcome": outcome, "reason": reason,
            "expected_connectivity": expected, "predicted_connectivity": observed,
        })
    return audit


def report_molecule_scores(audit: list[dict]) -> None:
    groups = {"all": audit}
    if audit and audit[0]["reported_pepmass"]:
        for value in ("with", "without"):
            groups[f"{value} PEPMASS"] = [row for row in audit if row["reported_pepmass"] == value]
    for label, rows in groups.items():
        counts = Counter(row["outcome"] for row in rows)
        correct = counts["correct"]
        called = correct + counts["wrong"]
        print(f"{label}: labelled={len(rows)}, " + ", ".join(f"{kind}={counts[kind]}" for kind in OUTCOMES))
        top1 = f"{correct / len(rows):.2%}" if rows else "n/a"
        valid = f"{correct / called:.2%}" if called else "n/a"
        print(f"  top-1={correct}/{len(rows)} ({top1}); accuracy among valid calls={correct}/{called} ({valid})")
    print("The first 14 InChIKey characters measure connectivity and do not distinguish stereoisomers.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extracted", type=Path)
    parser.add_argument("--structures", type=Path, help="final structures.csv")
    parser.add_argument("--targets", type=Path, help="final targets.csv")
    parser.add_argument("--binder-answers", type=Path, help="labelled target_id,spectrum_id CSV")
    parser.add_argument("--answers", type=Path, help="separate molecule answer CSV")
    parser.add_argument("--library", choices=tuple(WORKING_COLUMNS), help="working prediction CSV source")
    parser.add_argument("--audit", type=Path, default=Path("outputs/evaluation/molecule_audit.csv"))
    parser.add_argument("--ligand-map", type=Path)
    parser.add_argument("--docking-manifest", type=Path, help="ligands.csv used by docking")
    parser.add_argument("--docking-results", type=Path)
    parser.add_argument("--ranker-audit", type=Path)
    parser.add_argument("--handoff-audit", type=Path, help="write one trace row per binder guess")
    args = parser.parse_args()
    upstream = (args.ligand_map, args.docking_manifest, args.docking_results, args.ranker_audit)
    if (args.handoff_audit or any(upstream)) and args.targets is None:
        parser.error("handoff audit requires --targets")
    try:
        if args.binder_answers is not None and args.targets is None:
            parser.error("--binder-answers requires --targets")
        if args.answers is not None:
            if args.structures is None or args.targets is not None:
                parser.error("--answers requires --structures and cannot be combined with --targets")
            paths = {args.structures.resolve(), args.answers.resolve(), args.audit.resolve()}
            if len(paths) != 3:
                parser.error("predictions, answers, and audit must use distinct files")
            predictions = read_scoring_rows(args.structures, library=args.library)
            answers = read_scoring_rows(args.answers, answers=True)
            extraction = read_extraction(args.extracted) if args.extracted else None
            audit = score_molecules(predictions, answers, extraction=extraction)
            args.audit.parent.mkdir(parents=True, exist_ok=True)
            with args.audit.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(audit[0]))
                writer.writeheader()
                writer.writerows(audit)
            if args.library:
                print(args.library)
            report_molecule_scores(audit)
            print(f"Audit: {args.audit}")
            return
        if args.targets is None:
            parser.error("input validation requires --targets")
        panels = read_extraction(args.extracted) if args.extracted else None
        if args.structures is not None:
            if panels is None:
                parser.error("structure validation requires --extracted")
            molecules = read_molecule_predictions(args.structures, panels)
            print(f"Extracted panels: {len(panels)}")
            print(f"Molecule rows: {len(molecules)}; empty: "
                  f"{sum(row.is_empty for row in molecules.values())}; missing: {len(panels) - len(molecules)}")
        binders = read_binder_predictions(args.targets, panels)
        answers = read_binder_answers(args.binder_answers) if args.binder_answers else None
        report_binder_scores(binders, answers)
        if args.handoff_audit or any(upstream):
            output = args.handoff_audit or Path("outputs/evaluation/binder_handoff_audit.csv")
            inputs = (*upstream, args.targets, args.structures, args.binder_answers)
            if output.resolve() in {path.resolve() for path in inputs if path is not None}:
                parser.error("handoff audit output must differ from all input CSVs")
            traces, issues = audit_handoff(
                binders, ligand_map=args.ligand_map, manifest=args.docking_manifest,
                docking=args.docking_results, rank_audit=args.ranker_audit,
            )
            output.parent.mkdir(parents=True, exist_ok=True)
            with output.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=TRACE_COLUMNS)
                writer.writeheader()
                writer.writerows(traces)
            for issue in issues:
                print(f"Handoff issue: {issue}", file=sys.stderr)
            counts = Counter(trace["status"] for trace in traces)
            print(f"Handoff audit: {output}; verified={counts['verified']}, "
                  f"unverified={counts['unverified']}, conflicts={counts['conflict']}")
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
