"""Load the reference spectral library (data/ms_database/library.mgf)."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

LIBRARY_PATH = Path("data/ms_database/library.mgf")


@dataclass
class Spectrum:
    meta: dict[str, str]
    mz: np.ndarray
    intensity: np.ndarray = field(repr=False)

    @property
    def precursor_mz(self) -> float | None:
        v = self.meta.get("PRECURSOR_MZ") or self.meta.get("PEPMASS")
        try:
            return float(v.split()[0]) if v else None
        except ValueError:
            return None


def read_mgf(path: Path | str):
    """Stream spectra from an MGF file."""
    meta: dict[str, str] = {}
    peaks: list[tuple[float, float]] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line == "BEGIN IONS":
                meta, peaks = {}, []
            elif line == "END IONS":
                arr = np.array(peaks, dtype=float).reshape(-1, 2)
                yield Spectrum(meta, arr[:, 0], arr[:, 1])
            elif "=" in line and not line[0].isdigit():
                k, v = line.split("=", 1)
                meta[k] = v
            else:
                parts = line.split()
                if len(parts) >= 2:
                    peaks.append((float(parts[0]), float(parts[1])))
