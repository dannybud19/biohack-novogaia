"""Load Library 1 and Library 2 identification rows without merging their scores."""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Literal


@dataclass(frozen=True)
class Identification:
    spectrum_id: str
    smiles: str
    source_library: Literal["library1", "library2"]
    candidate_id: str | None
    evidence_status: str
    inchikey14: str | None = None
    similarity_score: float | None = None
    fragment_score: float | None = None
    n_matched_peaks: int | None = None
    n_candidates_in_mass_window: int | None = None
    runner_up_smiles: str | None = None
    source_score: str | None = None


def read_extracted_ids(path: str | Path) -> set[str]:
    """Read IDs from one extraction JSON or a directory, checking uniqueness."""
    path = Path(path)
    files = sorted(file for file in path.glob("*.json") if file.is_file()) if path.is_dir() else [path]
    if not files:
        raise ValueError(f"{path}: no extracted JSON files")
    locations: dict[str, str] = {}
    for file in files:
        try:
            image = json.loads(file.read_text(encoding="utf-8"))
        except ValueError as error:
            raise ValueError(f"{file}: invalid extraction JSON: {error}") from error
        if not isinstance(image, dict) or not isinstance(image.get("panels"), list):
            raise ValueError(f"{file}: expected a panels list")
        for index, panel in enumerate(image["panels"], start=1):
            location = f"{file}: panel {index}"
            spectrum_id = panel.get("spectrum_id") if isinstance(panel, dict) else None
            if not isinstance(spectrum_id, str) or not spectrum_id.strip():
                raise ValueError(f"{location}: spectrum_id must be a nonempty string")
            if spectrum_id in locations:
                raise ValueError(
                    f"{location}: duplicate extracted spectrum_id {spectrum_id!r}; "
                    f"first seen at {locations[spectrum_id]}"
                )
            locations[spectrum_id] = location
    return set(locations)


def _count(row: dict[str, str], column: str) -> int | None:
    raw = row.get(column, "").strip()
    if not raw:
        return None
    value = int(raw)
    if value < 0:
        raise ValueError(f"{column} must be nonnegative")
    return value


def _read_identifications(
    path: Path, source: Literal["library1", "library2"], extracted_ids: set[str] | None,
) -> list[Identification]:
    rows = []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        missing = {"spectrum_id", "smiles"} - set(fields)
        if missing:
            raise ValueError(f"{path}: missing required columns: {', '.join(sorted(missing))}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}: duplicate CSV column")
        for row in reader:
            location = f"{path}:{reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{location}: wrong number of CSV fields")
            spectrum_id = row["spectrum_id"]
            if not spectrum_id.strip():
                raise ValueError(f"{location}: spectrum_id must be a nonempty string")
            if extracted_ids is not None and spectrum_id not in extracted_ids:
                raise ValueError(f"{location}: spectrum_id {spectrum_id!r} absent from extracted JSON")
            smiles = row["smiles"].strip()
            try:
                raw_score = row.get("score", "")
                score = float(raw_score) if raw_score.strip() else None
                if score is not None and not math.isfinite(score):
                    raise ValueError("score must be finite")
                matched = _count(row, "n_matched_peaks")
                mass_count = _count(row, "n_candidates_in_mass_window")
            except ValueError as error:
                raise ValueError(f"{location}: spectrum_id {spectrum_id!r}: {error}") from error
            if not smiles:
                status = "no_call"
            elif explicit_status := row.get("evidence_status", "").strip():
                status = explicit_status
            elif score is not None:
                status = "similarity" if source == "library1" else "fragment"
            elif source == "library2" and mass_count is not None and mass_count > 0:
                status = "mass_only"
            else:
                status = "unscored"
            rows.append(Identification(
                spectrum_id=spectrum_id,
                smiles=smiles,
                source_library=source,
                candidate_id=row.get("candidate_id", "").strip() or None,
                evidence_status=status,
                inchikey14=row.get("inchikey14", "").strip() or None,
                similarity_score=score if source == "library1" else None,
                fragment_score=score if source == "library2" else None,
                n_matched_peaks=matched,
                n_candidates_in_mass_window=mass_count,
                runner_up_smiles=row.get("runner_up_smiles", "").strip() or None,
                source_score=raw_score,
            ))
    return rows


def load_identifications(
    library1_csv: str | Path, library2_csv: str | Path, *, extracted: str | Path | None = None,
) -> list[Identification]:
    """Load both sources in file order, including no-calls and multiple proposals."""
    extracted_ids = read_extracted_ids(extracted) if extracted is not None else None
    return [
        *_read_identifications(Path(library1_csv), "library1", extracted_ids),
        *_read_identifications(Path(library2_csv), "library2", extracted_ids),
    ]
