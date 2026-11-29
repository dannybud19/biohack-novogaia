"""Write a docking queue and its spectrum provenance from both libraries."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

from biohack.ligand_mapping import build_ligand_mapping
from biohack.load_identifications import load_identifications, read_extracted_ids


LIGAND_COLUMNS = ("ligand_id", "smiles")
MAP_COLUMNS = (
    "ligand_id", "spectrum_id", "smiles", "source_library", "candidate_id",
    "evidence_status", "inchikey14", "similarity_score", "source_score", "fragment_score",
    "n_matched_peaks", "n_candidates_in_mass_window", "runner_up_smiles",
)
REVIEW_COLUMNS = ("spectrum_id", "status", "n_ligands", "n_links", "n_no_calls", "ligand_ids")


def _write_csv(path: Path, columns: tuple[str, ...], rows: Iterable[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def build_handoff(
    library1: Path, library2: Path, out_dir: Path, *, extracted: Path | None = None,
) -> Counter[str]:
    """Build the queue and audit every spectrum in the inputs and optional extraction."""
    output_names = ("ligands.csv", "ligand_map.csv", "spectrum_review.csv")
    if {library1.resolve(), library2.resolve()} & {(out_dir / name).resolve() for name in output_names}:
        raise ValueError("handoff outputs must not overwrite an identification input")
    rows = load_identifications(library1, library2, extracted=extracted)
    mapping = build_ligand_mapping(rows)
    spectrum_ids = read_extracted_ids(extracted) if extracted is not None else set(mapping.spectra)
    no_calls = Counter(row.spectrum_id for row in rows if row.evidence_status == "no_call")
    links = Counter(link.identification.spectrum_id for link in mapping.links)
    review = []
    for spectrum_id in sorted(spectrum_ids):
        spectrum = mapping.spectra.get(spectrum_id)
        ligand_ids = spectrum.ligand_ids if spectrum else ()
        review.append({
            "spectrum_id": spectrum_id,
            "status": spectrum.status if spectrum else "no_call",
            "n_ligands": len(ligand_ids),
            "n_links": links[spectrum_id],
            "n_no_calls": no_calls[spectrum_id],
            "ligand_ids": ";".join(ligand_ids),
        })
    out_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(out_dir / "ligands.csv", LIGAND_COLUMNS, (
        {"ligand_id": ligand_id, "smiles": smiles}
        for ligand_id, smiles in sorted(mapping.ligands.items())
    ))
    _write_csv(out_dir / "ligand_map.csv", MAP_COLUMNS, (
        {**asdict(link.identification), "ligand_id": link.ligand_id,
         "evidence_status": link.evidence_status,
         "fragment_score": (link.identification.source_score
                            if link.identification.source_library == "library2" else None)}
        for link in mapping.links
    ))
    _write_csv(out_dir / "spectrum_review.csv", REVIEW_COLUMNS, review)
    counts = Counter(row["status"] for row in review)
    counts.update(spectra=len(review), ligands=len(mapping.ligands), links=len(mapping.links))
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library1", type=Path, required=True)
    parser.add_argument("--library2", type=Path, required=True)
    parser.add_argument("--extracted", type=Path, help="optional Danny JSON folder")
    parser.add_argument("--out-dir", "--output-dir", type=Path, default=Path("outputs/docking_handoff"))
    args = parser.parse_args()
    try:
        counts = build_handoff(args.library1, args.library2, args.out_dir, extracted=args.extracted)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{error}\n")
    print(f"Wrote {counts['ligands']} ligands and {counts['links']} links for "
          f"{counts['spectra']} spectra to {args.out_dir}")
    for status in ("library1_only", "library2_only", "both_libraries_same_structure",
                   "competing_structures", "no_call", "all_rejected"):
        print(f"{status}: {counts[status]}")


if __name__ == "__main__":
    main()
