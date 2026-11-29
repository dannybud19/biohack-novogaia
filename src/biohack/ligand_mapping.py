"""Map exact proposed SMILES to stable ligand IDs and preserve provenance."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from hashlib import sha256
from typing import Literal

from biohack.load_identifications import Identification


@dataclass(frozen=True)
class LigandLink:
    ligand_id: str
    identification: Identification
    evidence_status: str


@dataclass(frozen=True)
class SpectrumMapping:
    status: Literal["library1_only", "library2_only", "both_libraries_same_structure",
                    "competing_structures", "no_call", "all_rejected"]
    ligand_ids: tuple[str, ...]


@dataclass(frozen=True)
class LigandMapping:
    ligands: dict[str, str]
    links: tuple[LigandLink, ...]
    spectra: dict[str, SpectrumMapping]


def build_ligand_mapping(identifications: Iterable[Identification]) -> LigandMapping:
    """Assign IDs by exact SMILES; retain unique proposal links, including rejections."""
    ids_by_smiles: dict[str, str] = {}
    links = []
    seen: set[Identification] = set()
    ligands: dict[str, str] = {}
    by_spectrum: dict[str, list[LigandLink]] = defaultdict(list)
    for row in identifications:
        proposals = by_spectrum[row.spectrum_id]
        if row.evidence_status == "no_call" or not row.smiles.strip():
            continue
        if row in seen:
            continue
        seen.add(row)
        if row.smiles not in ids_by_smiles:
            ids_by_smiles[row.smiles] = "LIG_" + sha256(row.smiles.encode("utf-8")).hexdigest()
        status = row.evidence_status
        link = LigandLink(
            ids_by_smiles[row.smiles], row,
            "unknown" if status == "unscored" else status,
        )
        links.append(link)
        proposals.append(link)
        if status != "rejected":
            ligands[link.ligand_id] = row.smiles

    spectra = {}
    for spectrum_id, proposals in by_spectrum.items():
        eligible = [link for link in proposals if link.evidence_status != "rejected"]
        ligand_ids = tuple(sorted({link.ligand_id for link in eligible}))
        sources = {link.identification.source_library for link in eligible}
        if not ligand_ids:
            status = "all_rejected" if proposals else "no_call"
        elif len(ligand_ids) > 1:
            status = "competing_structures"
        elif len(sources) > 1:
            status = "both_libraries_same_structure"
        else:
            status = "library1_only" if "library1" in sources else "library2_only"
        spectra[spectrum_id] = SpectrumMapping(status, ligand_ids)

    return LigandMapping(ligands, tuple(links), spectra)
