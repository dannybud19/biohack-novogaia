"""Step 2: identify a spectrum by searching the reference library.

Filter the library by precursor m/z, then score peak-pattern similarity
with a simple cosine on matched peaks.
"""
from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np

from biohack.library import LIBRARY_PATH, read_mgf

CACHE = Path("cache/library.pkl")


def load_library():
    """Load the library once, then reuse a pickle under cache/ (gitignored)."""
    if CACHE.exists():
        return pickle.loads(CACHE.read_bytes())
    lib = []
    for s in read_mgf(LIBRARY_PATH):
        p = s.precursor_mz
        if p is None or len(s.mz) == 0:
            continue
        lib.append((p, s.meta.get("IONMODE", ""), s.meta.get("SMILES", ""),
                    s.meta.get("INCHIKEY", "")[:14], s.meta.get("COMPOUND_NAME", ""),
                    s.mz.astype(np.float32), (s.intensity / s.intensity.max()).astype(np.float32)))
    lib.sort(key=lambda r: r[0])
    CACHE.parent.mkdir(exist_ok=True)
    CACHE.write_bytes(pickle.dumps(lib))
    return lib


def cosine(mz_a, int_a, mz_b, int_b, tol=0.02):
    """Greedy peak matching within tol, cosine on sqrt intensities."""
    a, b = np.sqrt(int_a), np.sqrt(int_b)
    used, dot = set(), 0.0
    for i in np.argsort(-a):
        j = np.searchsorted(mz_b, mz_a[i] - tol)
        best, bj = 0.0, -1
        while j < len(mz_b) and mz_b[j] <= mz_a[i] + tol:
            if j not in used and b[j] > best:
                best, bj = b[j], j
            j += 1
        if bj >= 0:
            used.add(bj)
            dot += a[i] * best
    return dot / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-12)


def search(lib, precursor, mz, intensity, ionmode=None, prec_tol=0.02, top=5):
    precs = np.array([r[0] for r in lib])
    lo, hi = np.searchsorted(precs, precursor - prec_tol), np.searchsorted(precs, precursor + prec_tol)
    hits = []
    for r in lib[lo:hi]:
        if ionmode and r[1] and r[1] != ionmode:
            continue
        hits.append((cosine(mz, intensity, r[5], r[6]), r))
    hits.sort(key=lambda h: -h[0])
    return hits[:top], hi - lo
