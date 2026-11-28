
"""Fast Library 1 MS/MS spectrum matching."""

from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np

from biohack.library import LIBRARY_PATH, read_mgf


CACHE = Path("cache/library_fast.pkl")


def load_library():
    """Load reference spectra and precompute their norms."""

    if CACHE.exists():
        lib = pickle.loads(CACHE.read_bytes())
        print("Loaded optimised library cache.", flush=True)
        return lib

    print("Building optimised reference library...", flush=True)

    lib = []

    for spectrum in read_mgf(LIBRARY_PATH):
        precursor = spectrum.precursor_mz

        if precursor is None or len(spectrum.mz) == 0:
            continue

        max_intensity = spectrum.intensity.max()

        if max_intensity <= 0:
            continue

        order = np.argsort(spectrum.mz)

        mz = spectrum.mz[order].astype(np.float32)
        intensity = (
            spectrum.intensity[order] / max_intensity
        ).astype(np.float32)

        weighted = np.sqrt(np.clip(intensity, 0, None))
        norm = float(np.linalg.norm(weighted))

        lib.append((
            precursor,
            spectrum.meta.get("IONMODE", "").lower(),
            spectrum.meta.get("SMILES", ""),
            spectrum.meta.get("INCHIKEY", "")[:14],
            spectrum.meta.get("COMPOUND_NAME", ""),
            mz,
            weighted,
            norm,
        ))

    lib.sort(key=lambda record: record[0])

    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_bytes(pickle.dumps(lib))

    print(f"Cached {len(lib)} reference spectra.", flush=True)

    return lib


def cosine(mz_a, int_a, mz_b, weighted_b, norm_b, tol=0.07):
    """Calculate cosine similarity and matched query peak count."""

    order_a = np.argsort(mz_a)

    mz_a = np.asarray(mz_a, dtype=np.float32)[order_a]
    int_a = np.asarray(int_a, dtype=np.float32)[order_a]

    weighted_a = np.sqrt(np.clip(int_a, 0, None))
    norm_a = float(np.linalg.norm(weighted_a))

    if norm_a == 0 or norm_b == 0:
        return 0.0, 0

    used = set()
    dot = 0.0

    for i in np.argsort(-weighted_a):

        left = np.searchsorted(mz_b, mz_a[i] - tol)
        right = np.searchsorted(
            mz_b, mz_a[i] + tol, side="right"
        )

        best = 0.0
        best_j = -1

        for j in range(left, right):
            if j not in used and weighted_b[j] > best:
                best = weighted_b[j]
                best_j = j

        if best_j >= 0:
            used.add(best_j)
            dot += weighted_a[i] * best

    score = dot / (norm_a * norm_b + 1e-12)

    return score, len(used)


def search(
    lib,
    precursor,
    mz,
    intensity,
    ionmode=None,
    prec_tol=0.02,
    top=5,
    frag_tol=0.07,
):
    """Search the reference library and rank distinct molecules."""

    if precursor is None:
        candidates = lib
    else:
        precursors = np.fromiter(
            (record[0] for record in lib),
            dtype=np.float64,
            count=len(lib),
        )

        lo = np.searchsorted(precursors, precursor - prec_tol)
        hi = np.searchsorted(precursors, precursor + prec_tol)

        candidates = lib[lo:hi]

    best_by_molecule = {}
    candidate_count = 0

    for record in candidates:

        if ionmode and record[1] and record[1] != ionmode.lower():
            continue

        candidate_count += 1

        score, matched_peaks = cosine(
            mz,
            intensity,
            record[5],
            record[6],
            record[7],
            tol=frag_tol,
        )

        molecule_id = record[3] or record[2] or record[4]

        current = best_by_molecule.get(molecule_id)

        if current is None or score > current[0]:
            best_by_molecule[molecule_id] = (
                score,
                matched_peaks,
                record,
            )

    hits = sorted(
        best_by_molecule.values(),
        key=lambda hit: -hit[0],
    )

    return hits[:top], candidate_count
