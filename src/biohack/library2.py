"""Offline Library 2 precursor screening and possible fragment generation."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import asdict, dataclass
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from itertools import chain, combinations, islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import TYPE_CHECKING, Iterator

if TYPE_CHECKING:
    from rdkit import Chem

CANDIDATES_PATH = Path("data/candidates/candidates.csv")
EXTRACTED_PATH = Path("outputs/extracted")
OUTPUT_PATH = Path("outputs/ids_library2.csv")
SHORTLIST_PATH = Path("outputs/shortlist_library2.jsonl")
CSV_COLUMNS = (
    "spectrum_id", "candidate_id", "smiles", "inchikey14", "score",
    "n_candidates_in_mass_window",
)
FRAGMENT_RULE_VERSION = "single-bond-h-cap-v1"
TWO_CUT_RULE_VERSION = "single-plus-two-bond-h-cap-v1"
MAX_TWO_CUT_PAIRS = 48
FRAGMENT_TOLERANCE_DA = 0.01
# Covers floating-point noise in exact masses and subtraction, independent of
# the acquisition tolerance and printed precursor precision.
MASS_TIE_DA = 1e-9
PROTON_MASS = 1.007276466621
# Monoisotopic ion mass shifts for a neutral molecule, in Da.
ADDUCTS = {
    "[M+H]+": (1, PROTON_MASS),
    "[M+Na]+": (1, 22.989220702),
    "[M+NH4]+": (1, 18.033825553),
    "[M+K]+": (1, 38.963157907),
    "[M]+": (1, 0.0),
    "[M-H]-": (-1, -PROTON_MASS),
    "[M+Cl]-": (-1, 34.969401262),
    "[M+HCOOH-H]-": (-1, 44.998202851),
    "[M+CH3COOH-H]-": (-1, 59.013852915),
}


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    smiles: str
    structure: str
    exact_mass: float
    formula: str
    inchikey14: str
    charge: int


def load_candidates(path: Path) -> tuple[list[Candidate], list[dict]]:
    candidates, rejected = [], []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not {"candidate_id", "smiles"}.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} requires candidate_id and smiles columns")
        for line, row in enumerate(reader, 2):
            try:
                candidates.append(parse_candidate(row["candidate_id"], row["smiles"]))
            except ValueError as error:
                rejected.append({
                    "line": line, "candidate_id": row["candidate_id"],
                    "smiles": row["smiles"], "reason": str(error),
                })
    return candidates, rejected


def parse_candidate(candidate_id: str, smiles: str) -> Candidate:
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdMolDescriptors

    if not candidate_id or not candidate_id.strip():
        raise ValueError("missing candidate ID")
    if not smiles or not smiles.strip():
        raise ValueError("missing SMILES")
    params = Chem.SmilesParserParams()
    params.parseName = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles.strip(), params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("invalid SMILES")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("unsupported disconnected structure")
    if any(atom.GetAtomicNum() not in {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
           for atom in mol.GetAtoms()):
        raise ValueError("unsupported element or wildcard atom")
    if any(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()):
        raise ValueError("unsupported radical structure")
    charge = Chem.GetFormalCharge(mol)
    if charge not in (0, 1):
        raise ValueError(f"unsupported net formal charge {charge:+d}")
    # Atom maps are annotations and should not affect cache identity or cut indices.
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    key = Chem.MolToInchiKey(mol)
    if not key:
        raise ValueError("could not generate InChIKey")
    return Candidate(
        candidate_id, smiles, Chem.MolToSmiles(mol), rdMolDescriptors.CalcExactMolWt(mol),
        rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True), key[:14], charge,
    )


def precursor_mz(candidate: Candidate, adduct: str) -> float | None:
    """Return a singly charged precursor m/z, or None for an incompatible structure."""
    ion = ADDUCTS.get(adduct)
    if ion is None or candidate.charge != int(adduct == "[M]+"):
        return None
    if adduct == "[M-H]-":
        from rdkit import Chem

        if not any(atom.GetTotalNumHs() for atom in
                   Chem.MolFromSmiles(candidate.structure).GetAtoms()):
            return None
    return candidate.exact_mass + ion[1]


def _printed_precursor(value) -> tuple[float, float] | None:
    """Return m/z and half the printed increment, including scientific notation."""
    if value is None:
        return None
    parts = str(value).split()
    try:
        printed = Decimal(parts[0])
        mz = float(printed)
        if not math.isfinite(mz) or mz <= 0:
            return None
        half_increment = float(Decimal((0, (5,), printed.as_tuple().exponent - 1)))
    except (IndexError, InvalidOperation, OverflowError, ValueError):
        return None
    return mz, half_increment


def _fragment_ion(fragment: Chem.Mol, delta: int) -> tuple[Chem.Mol, int] | None:
    from rdkit import Chem, rdBase

    # Try heteroatom protonation or deprotonation. Require a sanitized,
    # closed-shell ion with the requested charge.
    for atom in fragment.GetAtoms():
        if atom.GetFormalCharge() or atom.GetAtomicNum() not in (7, 8, 16):
            continue
        hydrogens = atom.GetNumExplicitHs()
        if delta < 0 and (not hydrogens or atom.GetAtomicNum() == 7):
            continue
        ion = Chem.RWMol(fragment)
        site = ion.GetAtomWithIdx(atom.GetIdx())
        site.SetFormalCharge(delta)
        site.SetNumExplicitHs(hydrogens + delta)
        with rdBase.BlockLogs():
            if Chem.SanitizeMol(ion, catchErrors=True):
                continue
        if Chem.GetFormalCharge(ion) == delta and not any(
            atom.GetNumRadicalElectrons() for atom in ion.GetAtoms()
        ):
            return ion, atom.GetIdx()
    return None


@lru_cache(maxsize=8192)
def _fragments(structure: str, adduct: str, rule_version: str) -> dict:
    """Model H-capped cuts and singly protonated or deprotonated product ions.

    Protonation tries neutral N, O, or S. Deprotonation removes H from O or S.
    Only sanitized closed-shell ions are emitted, one side at a time. Bond
    cuts use zero-based atom indices in the canonical structure SMILES.
    The two-cut rule emits only the middle component, capped at both cuts
    using one available H from each discarded component.
    """
    if adduct not in ("[M+H]+", "[M-H]-"):
        return {"status": "unsupported_ion", "reason": "no fragment rule for this adduct",
                "peaks": []}

    from rdkit import Chem, rdBase
    from rdkit.Chem import rdMolDescriptors

    delta = ADDUCTS[adduct][0]
    parent = Chem.MolFromSmiles(structure)
    # Freeze each parent's H count before cutting. Each endpoint gets one
    # ordinary H cap. For either proposed ion, its cap must be available
    # from the other side of the original precursor. Only one side is
    # emitted as an ion in a given explanation.
    for atom in parent.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    masses: dict[float, list[dict]] = {}
    eligible = [
        tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
        for bond in parent.GetBonds()
        if not bond.IsInRing() and bond.GetBondType() == Chem.BondType.SINGLE
    ]
    cut_sets = ((cut,) for cut in eligible)
    if rule_version == TWO_CUT_RULE_VERSION:
        pairs = islice(combinations(sorted(eligible), 2), MAX_TWO_CUT_PAIRS)
        cut_sets = chain(cut_sets, pairs)
    for cuts in cut_sets:
        split = Chem.RWMol(parent)
        for cut in cuts:
            split.RemoveBond(*cut)
            for index in cut:
                atom = split.GetAtomWithIdx(index)
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() + 1)
        atom_indices = []
        with rdBase.BlockLogs():
            try:
                parts = Chem.GetMolFrags(split, asMols=True, fragsMolAtomMapping=atom_indices)
            except ValueError:
                continue
        for side, fragment in enumerate(parts):
            if Chem.GetFormalCharge(fragment):
                continue
            retained = set(atom_indices[side])
            if not all(len(retained.intersection(cut)) == 1 for cut in cuts):
                continue
            discarded = [indices for index, indices in enumerate(atom_indices) if index != side]
            if not all(any(parent.GetAtomWithIdx(index).GetNumExplicitHs() for index in indices)
                       for indices in discarded):
                continue
            result = _fragment_ion(fragment, delta)
            if result is None:
                continue
            ion, site = result
            mz = round(rdMolDescriptors.CalcExactMolWt(ion), 8)
            cut_metadata = ({"bond_cut": list(cuts[0])} if len(cuts) == 1 else
                            {"bond_cuts": [list(cut) for cut in cuts]})
            masses.setdefault(mz, []).append({
                **cut_metadata,
                "fragment_atoms": list(atom_indices[side]),
                "formula": rdMolDescriptors.CalcMolFormula(ion, separateIsotopes=True),
                "ion_assumption": adduct.replace("M", "F", 1),
                "ion_site": atom_indices[side][site],
                "charge": delta,
                "predicted_mz": mz,
            })
    return {
        "status": "ok" if masses else "no_supported_fragments",
        "peaks": [{"mz": mz, "explanations": masses[mz]} for mz in sorted(masses)],
    }


def _read_peaks(raw_peaks: list, location: str) -> list[list[float]]:
    peaks = []
    for peak_index, pair in enumerate(raw_peaks, start=1):
        peak_location = f"{location}, peak {peak_index}"
        peak_value = f" (value={pair!r})"
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"{peak_location}: expected [m/z, intensity]{peak_value}")
        if any(type(value) not in (int, Decimal) for value in pair):
            raise ValueError(f"{peak_location}: expected two numeric values{peak_value}")
        try:
            mz, intensity = map(float, pair)
        except OverflowError as error:
            raise ValueError(f"{peak_location}: peak value is out of range{peak_value}") from error
        if not math.isfinite(mz) or not math.isfinite(intensity) or mz <= 0 or intensity < 0:
            raise ValueError(f"{peak_location}: invalid m/z or intensity{peak_value}")
        peaks.append([mz, intensity])
    return peaks


def read_panels(path: str | Path, *, report_invalid_panels: bool = False) -> Iterator[dict]:
    """Yield panels in file order, sorting filenames for directory inputs."""
    path = Path(path)
    files = [path]
    if path.is_dir():
        files = sorted(file for file in path.glob("*.json") if file.is_file())
    if not files:
        raise ValueError(f"no extracted JSON files in {path}")
    for file in files:
        try:
            image = json.loads(file.read_text(encoding="utf-8"), parse_float=Decimal)
        except (OSError, ValueError, InvalidOperation) as error:
            raise ValueError(f"{file}: could not read extracted JSON: {error}") from error
        if not isinstance(image, dict) or not isinstance(image.get("panels"), list):
            raise ValueError(f"{file}: expected an image object with a panels list")
        for index, panel in enumerate(image["panels"], start=1):
            location = f"{file}: panel {index}"
            if not isinstance(panel, dict):
                raise ValueError(f"{location}: expected an object")
            spectrum_id = panel.get("spectrum_id")
            if "spectrum_id" in panel:
                location += f" (spectrum_id={spectrum_id!r})"
            if not isinstance(spectrum_id, str) or not spectrum_id.strip():
                raise ValueError(f"{location}: spectrum_id must be a nonempty string")
            raw_peaks = panel.get("peaks")
            if not isinstance(raw_peaks, list):
                raise ValueError(f"{location}: peaks must be a list")
            raw_header = panel.get("header")
            if not isinstance(raw_header, dict):
                raise ValueError(f"{location}: header must be an object")
            try:
                peaks = _read_peaks(raw_peaks, location)
            except ValueError as error:
                if not report_invalid_panels:
                    raise
                yield {"spectrum_id": spectrum_id, "input_error": str(error)}
                continue
            header = {
                key: str(value) if isinstance(value, Decimal) else value
                for key, value in raw_header.items()
            }
            yield {"spectrum_id": spectrum_id, "header": header, "peaks": peaks}


def shortlist_panel(panel: dict, candidates: list[Candidate], *, ppm: float = 10,
                    min_da: float = 0, enforce_mass_window: bool = True) -> dict:
    """Keep each candidate with at least one compatible precursor hypothesis."""
    if any(not math.isfinite(tol) or tol < 0 for tol in (ppm, min_da)):
        raise ValueError("precursor tolerances must be finite and nonnegative")
    header = {key.upper(): value for key, value in panel["header"].items()}
    printed = _printed_precursor(header.get("PEPMASS"))
    if printed is None:
        printed = _printed_precursor(header.get("PRECURSOR_MZ"))
    observed, rounding = printed if printed is not None else (None, None)
    tolerance = max(min_da, observed * (ppm / 1e6)) + rounding if printed else None
    if tolerance is not None and not math.isfinite(tolerance):
        raise ValueError("computed precursor tolerance must be finite")
    mode = str(header.get("IONMODE") or header.get("POLARITY") or "").strip().lower()
    polarity = {"positive": 1, "pos": 1, "+": 1, "negative": -1, "neg": -1, "-": -1}
    sign = polarity.get(mode)
    adduct = "".join(str(header.get("ADDUCT") or "").split())
    raw_charge = header.get("CHARGE")
    charge = "" if raw_charge is None else str(raw_charge).strip()
    charge_match = re.fullmatch(r"([+-]?)([1-9][0-9]*)([+-]?)", charge)
    ion_issue = None
    if mode and sign is None:
        ion_issue = f"unrecognized polarity {mode!r}"
    elif adduct and adduct not in ADDUCTS:
        ion_issue = f"unsupported adduct {adduct!r}"
    elif charge:
        if not charge_match or charge_match[2] != "1" or (charge_match[1] and charge_match[3]):
            ion_issue = f"unsupported charge {charge!r}"
        else:
            charge_sign = {"+": 1, "-": -1}.get(charge_match[1] or charge_match[3])
            if sign and charge_sign and sign != charge_sign:
                ion_issue = "printed charge conflicts with printed polarity"
            sign = sign or charge_sign

    if not ion_issue and adduct and sign and ADDUCTS[adduct][0] != sign:
        ion_issue = "printed adduct conflicts with printed polarity or charge"
    hypotheses = [
        hypothesis for hypothesis in ((adduct,) if adduct else ADDUCTS)
        if not ion_issue and (sign is None or ADDUCTS[hypothesis][0] == sign)
    ]

    status = "applied"
    reason = ion_issue
    if observed is None:
        status = "skipped"
        reason = "missing or unreadable precursor m/z"
        if ion_issue:
            reason += f"; {ion_issue}"
    elif ion_issue:
        status = "unsupported_ion"
    elif not enforce_mass_window:
        status = "relaxed"
        reason = "fragment fallback after empty precursor window"

    formula = str(header.get("FORMULA") or "").strip()
    matches = []
    if hypotheses:
        for candidate in candidates:
            if formula and candidate.formula != formula:
                continue
            passing = []
            for hypothesis in hypotheses:
                expected = precursor_mz(candidate, hypothesis)
                if expected is None:
                    continue
                error = expected - observed if observed is not None else None
                if enforce_mass_window and error is not None and abs(error) > tolerance:
                    continue
                passing.append({
                    "adduct": hypothesis, "expected_precursor_mz": expected,
                    "mass_error_da": error,
                })
            if passing:
                matches.append({**asdict(candidate), "hypotheses": passing})
    return {
        **panel,
        "mass_screening": {
            "status": status, "reason": reason, "observed_mz": observed, "window_da": tolerance,
            "adduct_hypotheses": hypotheses,
        },
        "n_candidates_in_mass_window": len(matches) if status == "applied" else None,
        "n_candidates_retained": len(matches),
        "candidates": matches,
    }


def _match_fragments(peaks: list, predicted: list[float], tolerance_da: float) -> dict:
    masses = sorted(set(predicted))
    observed = sorted(
        (index for index, (_, intensity) in enumerate(peaks) if intensity > 0),
        key=lambda index: (-peaks[index][1], peaks[index][0], index),
    )
    neighbors = {}
    for index in observed:
        mz = peaks[index][0]
        neighbors[index] = range(
            bisect_left(masses, mz - tolerance_da), bisect_right(masses, mz + tolerance_da),
        )
    assigned = {}

    def assign(index, visited):
        for mass_index in neighbors[index]:
            if mass_index in visited:
                continue
            visited.add(mass_index)
            previous = assigned.get(mass_index)
            if previous is None or assign(previous, visited):
                assigned[mass_index] = index
                return True
        return False

    # Adding peaks in descending intensity, with reassignment of already
    # matched peaks, maximizes explained intensity under one-to-one matching.
    for index in observed:
        assign(index, set())
    matched = sorted(assigned.values())
    # Scale first so even very large finite input intensities can be summed.
    scale = peaks[observed[0]][1] if observed else 1
    total = math.fsum(peaks[index][1] / scale for index in observed)
    explained = math.fsum(peaks[index][1] / scale for index in matched)
    return {
        "score": explained / total if total else 0.0,
        "matched_peak_count": len(matched),
        "matched_mz": sorted(peaks[index][0] for index in matched),
        "matched_indices": matched,
    }


def _weight_diagnostic_peaks(record: dict, matched_by_candidate: list[list[int]]) -> None:
    """Reweight baseline matches, retaining the total observed intensity denominator."""
    candidates = record["candidates"]
    peaks = record["peaks"]
    candidate_count = len({candidate["candidate_id"] for candidate in candidates})
    peak_candidates = defaultdict(set)
    for candidate, matched in zip(candidates, matched_by_candidate, strict=True):
        for index in matched:
            peak_candidates[index].add(candidate["candidate_id"])
    weights = {
        index: 1 + math.log((candidate_count + 1) / (len(ids) + 1))
        for index, ids in peak_candidates.items()
    }
    scale = max((intensity for _, intensity in peaks), default=0) or 1
    total = math.fsum(intensity / scale for _, intensity in peaks)
    for candidate, matched in zip(candidates, matched_by_candidate, strict=True):
        candidate["baseline_score"] = candidate["score"]
        numerator = math.fsum(peaks[index][1] / scale * weights[index] for index in matched)
        candidate["score"] = numerator / total if total else 0.0
    record["diagnostic_peaks"] = {
        "candidate_count": candidate_count,
        "peaks": [{"peak_index": index, "mz": peaks[index][0], "intensity": peaks[index][1],
                   "matched_candidates": len(peak_candidates[index]), "weight": weights[index]}
                  for index in sorted(weights)],
    }


def screen_panel(panel: dict, candidates: list[Candidate], *, ppm: float = 10,
                 min_da: float = 0, fragment_da: float = FRAGMENT_TOLERANCE_DA,
                 fragment_rule: str = FRAGMENT_RULE_VERSION,
                 diagnostic_peaks: bool = False, enforce_mass_window: bool = True) -> dict:
    """Rank shortlisted candidates by their best single adduct explanation."""
    if not math.isfinite(fragment_da) or fragment_da < 0:
        raise ValueError("fragment tolerance must be finite and nonnegative")
    record = shortlist_panel(panel, candidates, ppm=ppm, min_da=min_da,
                             enforce_mass_window=enforce_mass_window)
    matched_by_candidate = []
    for candidate in record["candidates"]:
        for hypothesis in candidate["hypotheses"]:
            fragments = _fragments(
                candidate["structure"], hypothesis["adduct"], fragment_rule,
            )
            hypothesis["fragments"] = fragments
            hypothesis.update(_match_fragments(
                panel["peaks"], [peak["mz"] for peak in fragments["peaks"]], fragment_da,
            ))
        best = min(candidate["hypotheses"], key=lambda h: (
            -h["score"], -h["matched_peak_count"],
            abs(h["mass_error_da"]) if not enforce_mass_window and h["mass_error_da"] is not None else 0,
            h["adduct"],
        ))
        candidate.update({key: best[key] for key in ("score", "matched_peak_count", "matched_mz")})
        candidate["best_adduct"] = best["adduct"]
        if diagnostic_peaks:
            matched_by_candidate.append(best["matched_indices"])
        for hypothesis in candidate["hypotheses"]:
            del hypothesis["matched_indices"]
    if diagnostic_peaks:
        _weight_diagnostic_peaks(record, matched_by_candidate)
    record["candidates"].sort(key=lambda c: (
        -c["score"], -c["matched_peak_count"], c["candidate_id"], c["inchikey14"], c["structure"],
    ))
    return record


def rank_candidates(record: dict, mode: str) -> tuple[list[dict], str]:
    """Apply the selected ranking to a common mass shortlist."""
    candidates = record["candidates"]
    if mode == "fragment-only":
        ranked = [
            candidate for candidate in candidates
            if any(h["fragments"]["status"] != "unsupported_ion"
                   for h in candidate["hypotheses"])
        ]
        return ranked, "ranked by fragment score"
    if mode not in ("mass-only", "hybrid"):
        raise ValueError(f"unknown ranking mode {mode!r}")
    if not candidates:
        return [], "no compatible candidate"
    if record["mass_screening"]["observed_mz"] is None:
        return [], "no observed precursor for mass ranking"

    matches = []
    for candidate in candidates:
        hypothesis = min(candidate["hypotheses"], key=lambda h: (
            abs(h["mass_error_da"]), h["adduct"],
        ))
        matches.append((candidate, hypothesis))
    matches.sort(key=lambda match: (
        abs(match[1]["mass_error_da"]), match[0]["candidate_id"],
        match[0]["inchikey14"], match[0]["structure"],
    ))
    ranked = [
        {**candidate, "score": hypothesis.get("score"),
         "matched_peak_count": hypothesis.get("matched_peak_count", 0),
         "matched_mz": hypothesis.get("matched_mz", [])}
        for candidate, hypothesis in matches
    ]
    if mode == "mass-only":
        return ranked, "smallest absolute precursor mass error"

    best_error = abs(matches[0][1]["mass_error_da"])
    tied = [
        hypothesis for _, hypothesis in matches
        if abs(hypothesis["mass_error_da"]) - best_error <= MASS_TIE_DA
    ]
    if len(tied) == 1:
        return ranked, "kept mass winner: no numerical mass tie"
    if any(h["fragments"]["status"] == "unsupported_ion" for h in tied):
        return ranked, "kept mass winner: unsupported fragment ion in mass tie"
    best_score = max(h["score"] for h in tied)
    if best_score <= 0:
        return ranked, "kept mass winner: no matched fragment evidence"
    leaders = [
        index for index, hypothesis in enumerate(tied)
        if math.isclose(hypothesis["score"], best_score, rel_tol=0, abs_tol=1e-12)
    ]
    if len(leaders) != 1:
        return ranked, "kept mass winner: fragment scores tied"
    if leaders[0] == 0:
        return ranked, "kept mass winner: best fragment score in mass tie"
    ranked.insert(0, ranked.pop(leaders[0]))
    return ranked, "changed mass winner: fragment score broke numerical mass tie"


def _rank_precursor_fallback(record: dict) -> tuple[list[dict], str]:
    """Require positive fragment evidence and prefer smaller precursor errors on ties."""
    def evidence(candidate: dict) -> tuple[float, int, float]:
        adduct = next(h for h in candidate["hypotheses"] if h["adduct"] == candidate["best_adduct"])
        return -candidate["score"], -candidate["matched_peak_count"], abs(adduct["mass_error_da"])

    fragment_rank, _ = rank_candidates(record, "fragment-only")
    ranked = sorted((c for c in fragment_rank if c["score"] > 0), key=evidence)
    if not ranked:
        return [], "no matched fragment evidence outside the precursor window"
    winner = ranked[0]
    score, count, error = evidence(winner)
    for candidate in ranked[1:]:
        other_score, other_count, other_error = evidence(candidate)
        if candidate["inchikey14"] != winner["inchikey14"] and other_count == count and (
            math.isclose(other_score, score, rel_tol=0, abs_tol=1e-12)
            and math.isclose(other_error, error, rel_tol=0, abs_tol=MASS_TIE_DA)
        ):
            return [], "fragment evidence and precursor error tied between structures"
    return ranked, "ranked outside the precursor window by fragment score"


def run_csv(candidates_path: Path, extracted_path: Path, output_path: Path, *,
            ppm: float = 10, min_da: float = 0,
            fragment_da: float = FRAGMENT_TOLERANCE_DA,
            ranking: str = "auto",
            fragment_rule: str = FRAGMENT_RULE_VERSION,
            diagnostic_peaks: bool = False, precursor_fallback: bool = False) -> tuple[int, int]:
    """Write one merge row per supplied panel, with blank fields for a no-call."""
    if precursor_fallback and (ranking != "auto" or diagnostic_peaks):
        raise ValueError("precursor fallback requires auto ranking without diagnostic peak weighting")
    candidates, rejected = load_candidates(candidates_path)
    for row in rejected:
        print(f"{candidates_path}:{row['line']}: rejected candidate "
              f"{row['candidate_id']!r}: {row['reason']}", file=sys.stderr)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    panels = no_calls = 0
    with NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="", dir=output_path.parent, delete=False,
    ) as stream:
        temporary = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fieldnames=CSV_COLUMNS)
            writer.writeheader()
            for panel in read_panels(extracted_path, report_invalid_panels=True):
                panels += 1
                if "input_error" in panel:
                    no_calls += 1
                    print(f"{panel['spectrum_id']}: no-call ({panel['input_error']})", file=sys.stderr)
                    writer.writerow({"spectrum_id": panel["spectrum_id"]})
                    continue
                panel_ranking = ranking
                if ranking == "auto":
                    header = {key.upper(): value for key, value in panel["header"].items()}
                    panel_ranking = (
                        "mass-only" if _printed_precursor(header.get("PEPMASS")) is not None
                        else "fragment-only"
                    )
                    print(f"{panel['spectrum_id']}: auto selected {panel_ranking}", file=sys.stderr)
                if panel_ranking == "mass-only":
                    record = shortlist_panel(panel, candidates, ppm=ppm, min_da=min_da)
                else:
                    record = screen_panel(panel, candidates, ppm=ppm, min_da=min_da,
                                          fragment_da=fragment_da, fragment_rule=fragment_rule,
                                          diagnostic_peaks=diagnostic_peaks)
                spectrum_id = record["spectrum_id"]
                mass = record["mass_screening"]
                row = {
                    "spectrum_id": spectrum_id,
                    "n_candidates_in_mass_window": record["n_candidates_in_mass_window"],
                }
                if mass["status"] == "skipped":
                    print(f"{spectrum_id}: mass filter skipped ({mass['reason']})", file=sys.stderr)
                ranked, decision = rank_candidates(record, panel_ranking)
                used_fallback = (precursor_fallback and mass["status"] == "applied"
                                 and not record["candidates"])
                if used_fallback:
                    fallback_record = screen_panel(
                        panel, candidates, ppm=ppm, min_da=min_da, fragment_da=fragment_da,
                        fragment_rule=fragment_rule, enforce_mass_window=False,
                    )
                    ranked, decision = _rank_precursor_fallback(fallback_record)
                    print(f"{spectrum_id}: precursor fallback ({decision})", file=sys.stderr)
                if panel_ranking != "fragment-only" and not used_fallback:
                    print(f"{spectrum_id}: {panel_ranking} decision ({decision})", file=sys.stderr)
                if ranked:
                    row.update({key: ranked[0][key] for key in CSV_COLUMNS[1:5]})
                    for rank, candidate in enumerate(ranked[:5], start=1):
                        score = candidate["score"]
                        score_text = f"{score:.6f}" if score is not None else "n/a"
                        fallback_info = ""
                        if used_fallback:
                            best_adduct = candidate["best_adduct"]
                            best = next(h for h in candidate["hypotheses"] if h["adduct"] == best_adduct)
                            fallback_info = f" adduct={best_adduct} mass_error_da={best['mass_error_da']:+.6f}"
                        print(
                            f"{spectrum_id}: rank {rank} {candidate['candidate_id']} "
                            f"score={score_text} "
                            f"matched={candidate['matched_peak_count']} "
                            f"m/z={candidate['matched_mz']}{fallback_info}", file=sys.stderr,
                        )
                else:
                    no_calls += 1
                    if used_fallback or (panel_ranking != "fragment-only" and record["candidates"]):
                        reason = decision
                    elif record["candidates"]:
                        reason = "no supported fragment ion rule"
                    elif mass["status"] == "unsupported_ion":
                        reason = mass["reason"]
                    elif mass["status"] == "applied":
                        reason = "no compatible candidate in the mass window"
                    else:
                        reason = f"no compatible candidate ({mass['reason']})"
                    print(f"{spectrum_id}: no-call ({reason})", file=sys.stderr)
                writer.writerow(row)
            if not panels:
                raise ValueError(f"{extracted_path}: no extracted panels")
            stream.close()
            temporary.replace(output_path)
        finally:
            temporary.unlink(missing_ok=True)
    return panels, no_calls


def run(candidates_path: Path, extracted_path: Path, output_path: Path, *,
        ppm: float = 10, min_da: float = 0, shortlist_only: bool = False,
        fragment_da: float = FRAGMENT_TOLERANCE_DA,
        fragment_rule: str = FRAGMENT_RULE_VERSION,
        diagnostic_peaks: bool = False) -> list[dict]:
    """Write JSON Lines with a run record followed by one record per spectrum."""
    from rdkit import rdBase

    candidates, rejected = load_candidates(candidates_path)
    panels = read_panels(extracted_path, report_invalid_panels=True)
    first_panel = next(panels, None)
    if first_panel is None:
        raise ValueError(f"{extracted_path}: no extracted panels")
    if not shortlist_only and (not math.isfinite(fragment_da) or fragment_da < 0):
        raise ValueError("fragment tolerance must be finite and nonnegative")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as stream:
        metadata = {
            "rdkit_version": rdBase.rdkitVersion,
            "rejected_candidates": rejected,
        }
        if not shortlist_only:
            metadata["fragment_rule_version"] = fragment_rule
            metadata["fragment_tolerance_da"] = fragment_da
            if diagnostic_peaks:
                metadata["fragment_score"] = "diagnostic-peak-weighted"
        stream.write(json.dumps(metadata) + "\n")
        for panel in chain((first_panel,), panels):
            if "input_error" in panel:
                print(f"{panel['spectrum_id']}: no-call ({panel['input_error']})", file=sys.stderr)
                record = {**panel, "candidates": []}
            elif shortlist_only:
                record = shortlist_panel(panel, candidates, ppm=ppm, min_da=min_da)
            else:
                record = screen_panel(panel, candidates, ppm=ppm, min_da=min_da,
                                      fragment_da=fragment_da, fragment_rule=fragment_rule,
                                      diagnostic_peaks=diagnostic_peaks)
            stream.write(json.dumps(record, allow_nan=False) + "\n")
    return rejected


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, default=CANDIDATES_PATH)
    parser.add_argument("--extracted", type=Path, default=EXTRACTED_PATH)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--shortlist-only", action="store_true")
    parser.add_argument("--ppm", type=float, default=10)
    parser.add_argument("--min-da", type=float, default=0)
    parser.add_argument("--fragment-da", type=float, default=FRAGMENT_TOLERANCE_DA)
    parser.add_argument("--two-cut-fragments", action="store_true",
                        help="add experimental middle fragments from two non-ring single bonds")
    parser.add_argument("--diagnostic-peaks", action="store_true",
                        help="upweight matches to peaks shared by fewer candidates")
    parser.add_argument("--precursor-fallback", action="store_true",
                        help="with auto CSV ranking, try fragments when a reported precursor excludes every candidate")
    parser.add_argument("--ranking", choices=("auto", "mass-only", "fragment-only", "hybrid"),
                        help="CSV ranking mode (default: auto uses mass-only for usable PEPMASS)")
    args = parser.parse_args()
    if args.diagnostic_peaks and (args.shortlist_only or args.ranking in ("mass-only", "hybrid")
                                  or args.two_cut_fragments):
        parser.error("--diagnostic-peaks requires single-cut fragment ranking")
    output = args.output or (SHORTLIST_PATH if args.shortlist_only else OUTPUT_PATH)
    if args.precursor_fallback and (
        args.shortlist_only or output.suffix.lower() == ".jsonl" or args.diagnostic_peaks
        or args.ranking not in (None, "auto")
    ):
        parser.error("--precursor-fallback requires auto CSV ranking without diagnostic peak weighting")
    fragment_rule = TWO_CUT_RULE_VERSION if args.two_cut_fragments else FRAGMENT_RULE_VERSION
    if args.shortlist_only or output.suffix.lower() == ".jsonl":
        if args.ranking not in (None, "fragment-only"):
            parser.error("--ranking requires CSV output")
        rejected = run(args.candidates, args.extracted, output, ppm=args.ppm, min_da=args.min_da,
                       shortlist_only=args.shortlist_only, fragment_da=args.fragment_da,
                       fragment_rule=fragment_rule, diagnostic_peaks=args.diagnostic_peaks)
        print(f"Wrote {output} ({len(rejected)} rejected candidate rows)")
    else:
        panels, no_calls = run_csv(args.candidates, args.extracted, output,
                                   ppm=args.ppm, min_da=args.min_da, fragment_da=args.fragment_da,
                                   ranking=args.ranking or "auto", fragment_rule=fragment_rule,
                                   diagnostic_peaks=args.diagnostic_peaks,
                                   precursor_fallback=args.precursor_fallback)
        print(f"Wrote {output} ({panels} panels, {no_calls} no-calls)")


if __name__ == "__main__":
    main()
