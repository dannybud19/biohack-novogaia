"""Dock shortlisted molecules into the five target pockets with AutoDock Vina.

This module holds the parts of the docking stage that are worth testing on
their own: cleaning a receptor PDB, choosing which molecules are worth
docking, turning a SMILES into a 3D PDBQT ligand, turning a Vina pose back
into an SDF record, and writing the submission files.

The Vina calls sit behind :class:`VinaSession`, which `biohack.modal_dock`
drives on Modal.  Vina never moves the receptor, so every pose this module
writes is already in the receptor's own coordinate frame -- which is what
``submission_files/poses/target_n.sdf`` is meant to contain.

Nothing here touches the network.
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
import tempfile
import traceback
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors

from biohack.ligand_mapping import build_ligand_mapping
from biohack.load_identifications import Identification

RDLogger.DisableLog("rdApp.*")

# --------------------------------------------------------------------------
# Receptor preparation
# --------------------------------------------------------------------------

WATERS = frozenset({"HOH", "DOD", "WAT", "H2O"})

# Crystallisation and buffer leftovers.  These are artefacts of how the
# structure was grown, not part of the binding site, so they go even when
# they happen to sit in the pocket -- otherwise they block it.
JUNK_RESIDUES = frozenset({
    "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "2PE", "P6G", "P33", "MPD", "BU3",
    "SO4", "PO4", "EPE", "MES", "TRS", "BTB", "CIT", "FLC", "TLA", "MLA", "MLI",
    "ACT", "ACY", "FMT", "OXL", "SIN", "BCT", "CO3", "NO3", "AZI", "SCN", "CAC",
    "DMS", "DMF", "IPA", "MOH", "EOH", "ACN", "URE", "IMD", "BME", "DTT", "TCE",
    "CL", "BR", "IOD", "F", "NA", "K", "CS", "RB", "LI", "NH4", "UNX", "UNL",
})

# Metals and cofactors that genuinely line a site stay with the receptor.
# Vina scores these as part of the rigid protein.
KEEP_METALS = frozenset({
    "MG", "MN", "ZN", "FE", "FE2", "FES", "SF4", "NI", "CA", "CU", "CU1",
    "CO", "3CO", "MO", "W", "V", "CD", "HG", "PT", "AU",
})

# Vina 1.2 knows these receptor atom types.  Anything else makes it refuse the
# whole file, so `strip_unsupported_receptor_atoms` can drop the offenders.
VINA_RECEPTOR_TYPES = frozenset({
    "C", "A", "N", "NA", "NS", "OA", "OS", "F", "P", "SA", "S", "Cl", "CL",
    "Br", "BR", "I", "Mg", "MG", "Mn", "MN", "Zn", "ZN", "Ca", "CA", "Fe",
    "FE", "Cu", "CU", "H", "HD", "HS", "He", "Li", "Be", "B", "Si",
})


@dataclass(frozen=True)
class Box:
    """A docking box, in the receptor's coordinate frame, in angstrom."""

    target_id: int
    centre: tuple[float, float, float]
    size: tuple[float, float, float]

    def contains(self, point: tuple[float, float, float], margin: float = 0.0) -> bool:
        return all(
            abs(coord - centre) <= size / 2.0 + margin
            for coord, centre, size in zip(point, self.centre, self.size)
        )


def load_pockets(path: str | Path) -> dict[int, Box]:
    """Read ``pockets.csv`` into a box per target."""
    boxes: dict[int, Box] = {}
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        required = {"target_id", "centre_x", "centre_y", "centre_z", "size_x", "size_y", "size_z"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        for row in reader:
            target_id = int(row["target_id"])
            if target_id in boxes:
                raise ValueError(f"{path}: duplicate target_id {target_id}")
            centre = tuple(float(row[f"centre_{axis}"]) for axis in "xyz")
            size = tuple(float(row[f"size_{axis}"]) for axis in "xyz")
            if not all(math.isfinite(value) for value in (*centre, *size)):
                raise ValueError(f"{path}: target {target_id}: non-finite box")
            if any(value <= 0 for value in size):
                raise ValueError(f"{path}: target {target_id}: box size must be positive")
            boxes[target_id] = Box(target_id, centre, size)  # type: ignore[arg-type]
    if not boxes:
        raise ValueError(f"{path}: no pockets")
    return boxes


def _residue_key(line: str) -> tuple[str, str, str, str]:
    return (line[17:20].strip(), line[21], line[22:26].strip(), line[26].strip())


def _atom_xyz(line: str) -> tuple[float, float, float]:
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


@dataclass(frozen=True)
class ReceptorPrep:
    """A cleaned receptor, plus what was taken out and what was kept."""

    pdb: str
    kept_hetero: tuple[str, ...]
    dropped_waters: int
    dropped_hetero: tuple[str, ...]


def clean_receptor_pdb(pdb_text: str, box: Box, *, margin: float = 2.0) -> ReceptorPrep:
    """Strip waters, drop crystallisation junk, keep cofactors in the pocket.

    A heteroatom residue survives when it is not a water, not a known buffer
    or cryoprotectant, and has at least one atom inside the pocket box
    (widened by ``margin``).  That rule keeps target 1's NADPH and target 2's
    pterin and magnesium without naming any of them.
    """
    protein: list[str] = []
    hetero_atoms: dict[tuple[str, str, str, str], list[str]] = OrderedDict()
    waters = 0
    for line in pdb_text.splitlines():
        record = line[:6]
        if record == "ATOM  ":
            protein.append(line)
        elif record == "HETATM":
            name = line[17:20].strip()
            if name in WATERS:
                waters += 1
                continue
            hetero_atoms.setdefault(_residue_key(line), []).append(line)
        elif record == "TER   ":
            protein.append(line)

    if not protein:
        raise ValueError("receptor has no ATOM records")

    kept: list[str] = []
    kept_names: list[str] = []
    dropped_names: list[str] = []
    for key, lines in hetero_atoms.items():
        name = key[0]
        label = f"{name}/{key[1]}{key[2]}"
        if name in JUNK_RESIDUES:
            dropped_names.append(f"{label} (buffer)")
            continue
        if not any(box.contains(_atom_xyz(line), margin) for line in lines):
            dropped_names.append(f"{label} (outside box)")
            continue
        kept.extend(lines)
        kind = "metal" if name in KEEP_METALS else "cofactor"
        kept_names.append(f"{label} ({kind}, {len(lines)} atoms)")

    body = "\n".join([*protein, *kept, "END"]) + "\n"
    return ReceptorPrep(body, tuple(kept_names), waters, tuple(dropped_names))


def strip_unsupported_receptor_atoms(pdbqt_text: str) -> tuple[str, tuple[str, ...]]:
    """Drop receptor atoms whose PDBQT type Vina would refuse."""
    out: list[str] = []
    removed: list[str] = []
    for line in pdbqt_text.splitlines():
        if line[:6] in ("ATOM  ", "HETATM"):
            atom_type = line[77:79].strip()
            if atom_type and atom_type not in VINA_RECEPTOR_TYPES:
                removed.append(f"{line[17:20].strip()}:{atom_type}")
                continue
        out.append(line)
    return "\n".join(out) + "\n", tuple(sorted(set(removed)))


def receptor_pdb_to_pdbqt(pdb_text: str, *, ph: float = 7.4, timeout: int = 900) -> str:
    """Add hydrogens and convert a cleaned receptor to rigid PDBQT with Open Babel."""
    with tempfile.TemporaryDirectory() as work:
        src = Path(work) / "receptor.pdb"
        dst = Path(work) / "receptor.pdbqt"
        src.write_text(pdb_text, encoding="utf-8")
        result = subprocess.run(
            ["obabel", "-ipdb", str(src), "-opdbqt", "-O", str(dst), "-xr", "-p", str(ph)],
            capture_output=True, text=True, timeout=timeout, check=False,
        )
        if not dst.exists() or dst.stat().st_size == 0:
            raise RuntimeError(f"obabel produced no receptor PDBQT: {result.stderr.strip()[:2000]}")
        return dst.read_text(encoding="utf-8")


# --------------------------------------------------------------------------
# The shortlist
# --------------------------------------------------------------------------

STRUCTURE_COLUMNS = ("spectrum_id", "smiles", "inchikey14")

MAX_MOLECULAR_WEIGHT = 700.0
MIN_HEAVY_ATOMS = 6

# Elements Meeko and Vina can type for a ligand.
LIGAND_ELEMENTS = frozenset({"C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H", "B", "Si"})

# Eight unbranched CH2 in a row: a fatty acyl tail, not a drug-like scaffold.
_LIPID_CHAIN = Chem.MolFromSmarts("[CH2;!R]" * 8)


@dataclass(frozen=True)
class Structure:
    spectrum_id: str
    smiles: str
    inchikey14: str


@dataclass(frozen=True)
class Candidate:
    """One distinct molecule to dock, and every spectrum that proposed it."""

    ligand_id: str
    smiles: str
    spectrum_ids: tuple[str, ...]
    molecular_weight: float

    @property
    def spectrum_id(self) -> str:
        """The spectrum this molecule is reported under."""
        return self.spectrum_ids[0]


@dataclass(frozen=True)
class Shortlist:
    kept: tuple[Candidate, ...]
    dropped: tuple[tuple[str, str, str], ...]  # spectrum id, smiles, reason

    def reason_counts(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for _, _, reason in self.dropped:
            counts[reason] = counts.get(reason, 0) + 1
        return dict(sorted(counts.items(), key=lambda item: -item[1]))


def load_structures(path: str | Path) -> list[Structure]:
    """Read ``structures.csv``; blank SMILES rows are kept as no-calls."""
    rows: list[Structure] = []
    seen: set[str] = set()
    path = Path(path)
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        missing = set(STRUCTURE_COLUMNS) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        for row in reader:
            spectrum_id = (row["spectrum_id"] or "").strip()
            if not spectrum_id:
                raise ValueError(f"{path}:{reader.line_num}: blank spectrum_id")
            if spectrum_id in seen:
                raise ValueError(f"{path}:{reader.line_num}: duplicate spectrum_id {spectrum_id!r}")
            seen.add(spectrum_id)
            rows.append(Structure(
                spectrum_id,
                (row["smiles"] or "").strip(),
                (row["inchikey14"] or "").strip(),
            ))
    return rows


def largest_fragment(mol: Chem.Mol) -> Chem.Mol:
    """Keep the biggest covalent piece, so a salt docks as its parent."""
    pieces = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    return max(pieces, key=lambda piece: piece.GetNumHeavyAtoms()) if len(pieces) > 1 else mol


def is_lipid_like(mol: Chem.Mol) -> bool:
    """A long free acyl tail, or a big floppy molecule with no ring at all."""
    if _LIPID_CHAIN is not None and mol.HasSubstructMatch(_LIPID_CHAIN):
        return True
    return mol.GetRingInfo().NumRings() == 0 and Descriptors.NumRotatableBonds(mol) >= 12


def _sugar_rings(mol: Chem.Mol) -> list[tuple[int, ...]]:
    rings = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) not in (5, 6):
            continue
        atoms = [mol.GetAtomWithIdx(index) for index in ring]
        if any(atom.GetIsAromatic() for atom in atoms):
            continue
        if any(atom.GetHybridization() != Chem.HybridizationType.SP3 for atom in atoms):
            continue
        oxygens = [atom for atom in atoms if atom.GetSymbol() == "O"]
        carbons = [atom for atom in atoms if atom.GetSymbol() == "C"]
        if len(oxygens) != 1 or len(carbons) != len(ring) - 1:
            continue
        hydroxyls = sum(
            any(n.GetSymbol() == "O" and n.GetIdx() not in ring for n in atom.GetNeighbors())
            for atom in carbons
        )
        if hydroxyls >= 3:
            rings.append(tuple(ring))
    return rings


def is_sugar_like(mol: Chem.Mol) -> bool:
    """True for free mono- and disaccharides, not for glycosylated drugs.

    A glycoside keeps its aglycone, which is usually the part that binds, so
    only molecules that are mostly sugar are dropped.
    """
    rings = _sugar_rings(mol)
    if not rings:
        return False
    covered: set[int] = set()
    for ring in rings:
        covered.update(ring)
        for index in ring:
            for neighbour in mol.GetAtomWithIdx(index).GetNeighbors():
                if neighbour.GetSymbol() == "O":
                    covered.add(neighbour.GetIdx())
    return len(covered) >= 0.6 * mol.GetNumHeavyAtoms()


def build_shortlist(
    structures: list[Structure],
    *,
    max_weight: float = MAX_MOLECULAR_WEIGHT,
    keep_lipids: bool = False,
    keep_sugars: bool = False,
) -> Shortlist:
    """Turn every proposed structure into the distinct molecules worth docking.

    Gerald's :func:`build_ligand_mapping` assigns the stable ``LIG_`` ids and
    keeps the spectrum provenance; this adds the drug-likeness filter and
    merges molecules that differ only in how their SMILES was written.
    """
    identifications = [
        Identification(
            spectrum_id=row.spectrum_id,
            smiles=row.smiles,
            source_library="library1",
            candidate_id=None,
            evidence_status="unscored" if row.smiles else "no_call",
            inchikey14=row.inchikey14 or None,
        )
        for row in structures
    ]
    mapping = build_ligand_mapping(identifications)
    spectra_for: dict[str, list[str]] = {}
    for link in mapping.links:
        spectra_for.setdefault(link.ligand_id, []).append(link.identification.spectrum_id)

    dropped: list[tuple[str, str, str]] = [
        (row.spectrum_id, "", "no structure proposed") for row in structures if not row.smiles
    ]

    by_canonical: dict[str, Candidate] = {}
    for ligand_id, smiles in sorted(mapping.ligands.items()):
        spectrum_ids = tuple(sorted(dict.fromkeys(spectra_for.get(ligand_id, []))))
        label = spectrum_ids[0] if spectrum_ids else ligand_id
        # build_ligand_mapping already folded identical SMILES onto one ligand
        # id; record the spectra that lost out so every input row is accounted
        # for in the report.
        dropped.extend((sid, smiles, "duplicate molecule") for sid in spectrum_ids[1:])

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            dropped.append((label, smiles, "unparsable SMILES"))
            continue
        mol = largest_fragment(mol)
        try:
            Chem.SanitizeMol(mol)
        except Exception:  # noqa: BLE001 - RDKit raises several unrelated types here
            dropped.append((label, smiles, "unparsable SMILES"))
            continue
        if mol.GetNumHeavyAtoms() < MIN_HEAVY_ATOMS:
            dropped.append((label, smiles, "too small to dock"))
            continue
        offenders = {atom.GetSymbol() for atom in mol.GetAtoms()} - LIGAND_ELEMENTS
        if offenders:
            dropped.append((label, smiles, f"element Vina cannot type ({'/'.join(sorted(offenders))})"))
            continue
        weight = Descriptors.MolWt(mol)
        if weight > max_weight:
            dropped.append((label, smiles, f"over {max_weight:.0f} Da"))
            continue
        if not keep_lipids and is_lipid_like(mol):
            dropped.append((label, smiles, "lipid-like"))
            continue
        if not keep_sugars and is_sugar_like(mol):
            dropped.append((label, smiles, "sugar-like"))
            continue

        canonical = Chem.MolToSmiles(mol)
        existing = by_canonical.get(canonical)
        if existing is not None:
            merged = tuple(sorted(dict.fromkeys(existing.spectrum_ids + spectrum_ids)))
            by_canonical[canonical] = Candidate(
                existing.ligand_id, existing.smiles, merged, existing.molecular_weight,
            )
            dropped.append((label, smiles, "duplicate molecule"))
            continue
        by_canonical[canonical] = Candidate(ligand_id, canonical, spectrum_ids, weight)

    kept = tuple(sorted(by_canonical.values(), key=lambda candidate: candidate.spectrum_id))
    return Shortlist(kept, tuple(dropped))


# --------------------------------------------------------------------------
# Ligands
# --------------------------------------------------------------------------


class LigandError(RuntimeError):
    """A SMILES that could not be turned into a docking-ready 3D ligand."""


def embed_ligand(smiles: str, *, seed: int = 0xC0FFEE) -> Chem.Mol:
    """SMILES to a single optimised 3D conformer, hydrogens included."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise LigandError(f"unparsable SMILES: {smiles}")
    mol = Chem.AddHs(largest_fragment(mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise LigandError(f"could not embed 3D coordinates: {smiles}")
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    except (ValueError, RuntimeError):
        pass  # an unminimised conformer still docks; Vina re-optimises anyway
    return mol


def ligand_pdbqt(smiles: str, *, seed: int = 0xC0FFEE) -> str:
    """SMILES to a flexible-ligand PDBQT string via RDKit and Meeko."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol = embed_ligand(smiles, seed=seed)
    preparator = MoleculePreparation()
    setups = preparator.prepare(mol) if hasattr(preparator, "prepare") else preparator(mol)
    if not setups:
        raise LigandError(f"Meeko produced no setup: {smiles}")
    written = PDBQTWriterLegacy.write_string(setups[0])
    if isinstance(written, tuple):
        pdbqt, ok, message = (list(written) + [True, ""])[:3]
        if not ok:
            raise LigandError(f"Meeko refused the ligand ({message}): {smiles}")
    else:
        pdbqt = written
    if not pdbqt or "ATOM" not in pdbqt:
        raise LigandError(f"empty ligand PDBQT: {smiles}")
    return pdbqt


def pose_to_mol(pose_pdbqt: str, smiles: str) -> Chem.Mol:
    """Rebuild a docked pose as an RDKit molecule, in the receptor's frame.

    Meeko's own reader is tried first because it restores bond orders from the
    metadata it wrote.  If that metadata did not survive Vina, the pose is read
    through Open Babel and the bond orders are copied from the known SMILES.
    """
    try:
        from meeko import PDBQTMolecule, RDKitMolCreate

        pdbqt_mol = PDBQTMolecule(pose_pdbqt, is_dlg=False, skip_typing=True)
        mols = [mol for mol in RDKitMolCreate.from_pdbqt_mol(pdbqt_mol) if mol is not None]
        if mols and mols[0].GetNumAtoms() and mols[0].GetNumConformers():
            return mols[0]
    except Exception:  # noqa: BLE001 - fall through to the Open Babel route
        pass

    with tempfile.TemporaryDirectory() as work:
        src = Path(work) / "pose.pdbqt"
        dst = Path(work) / "pose.sdf"
        src.write_text(pose_pdbqt, encoding="utf-8")
        subprocess.run(
            ["obabel", "-ipdbqt", str(src), "-osdf", "-O", str(dst)],
            capture_output=True, text=True, timeout=300, check=False,
        )
        if not dst.exists() or dst.stat().st_size == 0:
            raise LigandError("could not convert pose to SDF")
        supplier = Chem.SDMolSupplier(str(dst), removeHs=False, sanitize=False)
        mol = next((entry for entry in supplier if entry is not None), None)
    if mol is None:
        raise LigandError("could not read converted pose")
    template = Chem.MolFromSmiles(smiles)
    if template is not None:
        try:
            return AllChem.AssignBondOrdersFromTemplate(template, Chem.RemoveHs(mol, sanitize=False))
        except (ValueError, RuntimeError):
            pass
    return mol


# --------------------------------------------------------------------------
# Vina
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class DockResult:
    ligand_id: str
    target_id: int
    score: float | None
    pose_pdbqt: str | None
    error: str | None = None


class VinaSession:
    """One receptor with its affinity maps, reused across many ligands.

    Computing the maps is the expensive part of a Vina run, so a whole chunk
    of ligands is docked against a single session.
    """

    def __init__(
        self, receptor_pdbqt: str, box: Box, *, cpu: int = 0, seed: int = 42, verbosity: int = 0,
    ) -> None:
        from vina import Vina

        self.box = box
        self._work = tempfile.TemporaryDirectory()
        receptor_path = Path(self._work.name) / "receptor.pdbqt"
        receptor_path.write_text(receptor_pdbqt, encoding="utf-8")
        self.vina = Vina(sf_name="vina", cpu=cpu, seed=seed, verbosity=verbosity)
        self.vina.set_receptor(str(receptor_path))
        self.vina.compute_vina_maps(center=list(box.centre), box_size=list(box.size))

    def close(self) -> None:
        self._work.cleanup()

    def __enter__(self) -> VinaSession:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def dock(
        self, ligand_id: str, ligand_pdbqt_text: str, *, exhaustiveness: int, keep_pose: bool = True,
    ) -> DockResult:
        try:
            self.vina.set_ligand_from_string(ligand_pdbqt_text)
            self.vina.dock(exhaustiveness=exhaustiveness, n_poses=1)
            score = float(self.vina.energies(n_poses=1)[0][0])
            pose = self.vina.poses(n_poses=1) if keep_pose else None
        except Exception:  # noqa: BLE001 - one bad ligand must not kill the chunk
            # Keep the whole traceback: a silent chunk of zero scores is the
            # hardest thing to debug, so the reason travels back with the row.
            return DockResult(
                ligand_id, self.box.target_id, None, None, traceback.format_exc(limit=6).strip(),
            )
        if not math.isfinite(score):
            return DockResult(ligand_id, self.box.target_id, None, None, "non-finite score")
        return DockResult(ligand_id, self.box.target_id, score, pose)


# --------------------------------------------------------------------------
# Submission files
# --------------------------------------------------------------------------

DOCKING_COLUMNS = (
    "spectrum_id", "target_id", "score", "pose_file",
    "ligand_id", "smiles", "molecular_weight", "rank_in_target",
    "fast_score", "refined_score", "exhaustiveness", "all_spectrum_ids", "error",
)
TARGET_COLUMNS = ("target_id", "spectrum_id", "rank")
MAX_PICKS_PER_TARGET = 3


def write_docking_csv(path: str | Path, rows: list[dict]) -> None:
    """Write every molecule-target pair that was scored."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=DOCKING_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_targets_csv(path: str | Path, picks: dict[int, list[str]]) -> None:
    """Write up to three distinct spectrum ids per target, ranks from 1.

    The column order and the consecutive ranks are what
    ``biohack.evaluate_submission`` insists on. Lines end in LF, like the
    submitted targets.csv, so a rerun can reproduce it byte for byte.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(TARGET_COLUMNS)
        for target_id in sorted(picks):
            seen: set[str] = set()
            rank = 0
            for spectrum_id in picks[target_id]:
                if not spectrum_id or spectrum_id in seen:
                    continue
                seen.add(spectrum_id)
                rank += 1
                writer.writerow([target_id, spectrum_id, rank])
                if rank >= MAX_PICKS_PER_TARGET:
                    break


def mol_to_sdf_block(mol: Chem.Mol, properties: dict[str, object]) -> str:
    """One SDF record for a docked pose, with its provenance as tags.

    Returned as text so the container that has Meeko and Open Babel can build
    it and the caller only has to concatenate.
    """
    tagged = Chem.Mol(mol)
    tagged.SetProp("_Name", str(properties.get("spectrum_id", "pose")))
    try:
        block = Chem.MolToMolBlock(tagged)
    except (ValueError, RuntimeError):
        block = Chem.MolToMolBlock(tagged, kekulize=False)
    tags = "".join(f">  <{key}>\n{value}\n\n" for key, value in properties.items())
    return f"{block}{tags}$$$$\n"


def write_poses_sdf(path: str | Path, blocks: list[str]) -> int:
    """Write the picked poses for one target, in the receptor's frame."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    usable = [block for block in blocks if block and block.strip()]
    path.write_text("".join(usable), encoding="utf-8")
    return len(usable)


# --------------------------------------------------------------------------
# A small local CLI, for checking the filter without touching Modal
# --------------------------------------------------------------------------


def _main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Inspect the docking inputs locally.")
    sub = parser.add_subparsers(dest="command", required=True)

    shortlist_parser = sub.add_parser("shortlist", help="report what would be docked")
    shortlist_parser.add_argument("--structures", type=Path, default=Path("submission_files/structures.csv"))
    shortlist_parser.add_argument("--show", type=int, default=0, help="print this many kept molecules")

    receptor_parser = sub.add_parser("receptors", help="report what receptor cleaning keeps")
    receptor_parser.add_argument("--proteins", type=Path, default=Path("data/proteins"))

    args = parser.parse_args(argv)

    if args.command == "shortlist":
        structures = load_structures(args.structures)
        result = build_shortlist(structures)
        print(f"{len(structures)} rows in {args.structures}")
        print(f"{len(result.kept)} molecules to dock, {len(result.dropped)} set aside")
        for reason, count in result.reason_counts().items():
            print(f"  {count:5d}  {reason}")
        for candidate in result.kept[: args.show]:
            print(f"  {candidate.spectrum_id}  {candidate.molecular_weight:7.1f}  {candidate.smiles}")
        return 0

    boxes = load_pockets(args.proteins / "pockets.csv")
    for target_id, box in sorted(boxes.items()):
        text = (args.proteins / f"target_{target_id}.pdb").read_text(encoding="utf-8")
        prep = clean_receptor_pdb(text, box)
        print(f"target {target_id}: dropped {prep.dropped_waters} waters")
        for name in prep.kept_hetero:
            print(f"  kept    {name}")
        for name in prep.dropped_hetero:
            print(f"  dropped {name}")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
