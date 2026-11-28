
"""Library 1: identify molecules by matching MS/MS spectra."""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np

from biohack.library import LIBRARY_PATH, read_mgf


CACHE = Path("cache/library.pkl")


def load_library():
    """Load the reference library and cache it for future searches."""

    if CACHE.exists():
        return pickle.loads(CACHE.read_bytes())

    lib = []

    for spectrum in read_mgf(LIBRARY_PATH):
        precursor = spectrum.precursor_mz

        if precursor is None or len(spectrum.mz) == 0:
            continue

        max_intensity = spectrum.intensity.max()

        if max_intensity <= 0:
            continue

        lib.append((
            precursor,
            spectrum.meta.get("IONMODE", "").lower(),
            spectrum.meta.get("SMILES", ""),
            spectrum.meta.get("INCHIKEY", "")[:14],
            spectrum.meta.get("COMPOUND_NAME", ""),
            spectrum.mz.astype(np.float32),
            (spectrum.intensity / max_intensity).astype(np.float32)
        ))

    lib.sort(key=lambda record: record[0])

    CACHE.parent.mkdir(exist_ok=True)
    CACHE.write_bytes(pickle.dumps(lib))

    return lib


def cosine(mz_a, int_a, mz_b, int_b, tol=0.07):
    """Calculate cosine similarity and number of matched query peaks."""

    order_a = np.argsort(mz_a)
    order_b = np.argsort(mz_b)

    mz_a = np.asarray(mz_a)[order_a]
    int_a = np.asarray(int_a)[order_a]
    mz_b = np.asarray(mz_b)[order_b]
    int_b = np.asarray(int_b)[order_b]

    a = np.sqrt(np.clip(int_a, 0, None))
    b = np.sqrt(np.clip(int_b, 0, None))

    used = set()
    dot = 0.0

    for i in np.argsort(-a):
        j = np.searchsorted(mz_b, mz_a[i] - tol)

        best = 0.0
        best_j = -1

        while j < len(mz_b) and mz_b[j] <= mz_a[i] + tol:
            if j not in used and b[j] > best:
                best = b[j]
                best_j = j
            j += 1

        if best_j >= 0:
            used.add(best_j)
            dot += a[i] * best

    denominator = np.linalg.norm(a) * np.linalg.norm(b)
    score = dot / (denominator + 1e-12)

    return score, len(used)


def search(
    lib,
    precursor,
    mz,
    intensity,
    ionmode=None,
    prec_tol=0.02,
    top=5,
    frag_tol=0.07
):
    """
    Search for matching molecules.

    Uses precursor mass to narrow the search when available.
    If precursor mass is missing, searches the full library.

    Returns:
        hits: ranked list of (score, matched_peaks, record)
        candidate_count: number of reference spectra compared
    """

    # Step 1: select candidate reference spectra.

    if precursor is None:
        candidates = lib
    else:
        precursors = np.array([record[0] for record in lib])

        lo = np.searchsorted(precursors, precursor - prec_tol)
        hi = np.searchsorted(precursors, precursor + prec_tol)

        candidates = lib[lo:hi]

    # Step 2: compare fragment peaks.

    best_by_molecule = {}
    candidate_count = 0

    for record in candidates:

        # Filter by ion mode when both values are available.
        if ionmode and record[1] and record[1] != ionmode.lower():
            continue

        candidate_count += 1

        score, matched_peaks = cosine(
            mz,
            intensity,
            record[5],
            record[6],
            tol=frag_tol
        )

        # Group multiple reference spectra for the same molecule.
        molecule_id = record[3] or record[2] or record[4]

        if molecule_id not in best_by_molecule:
            best_by_molecule[molecule_id] = (
                score,
                matched_peaks,
                record
            )

        elif score > best_by_molecule[molecule_id][0]:
            best_by_molecule[molecule_id] = (
                score,
                matched_peaks,
                record
            )

    # Step 3: rank distinct molecules by similarity.

    hits = sorted(
        best_by_molecule.values(),
        key=lambda hit: -hit[0]
    )

    return hits[:top], candidate_count
