"""Evaluate extracted JSON against a known-answer MGF."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

from biohack.library import read_mgf
from biohack.library2 import read_panels
from biohack.score_extraction import FIELDS, match, same


def evaluate_extraction(extracted: Path, truth: Path, *, tolerance: float = 0.1) -> list[dict]:
    """Return per-spectrum peak and header metrics in truth-file order."""
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("tolerance must be finite and nonnegative")

    predictions = {}
    for panel in read_panels(extracted):
        sid = panel["spectrum_id"]
        if sid in predictions:
            raise ValueError(f"{extracted}: duplicate predicted spectrum ID {sid!r}")
        predictions[sid] = panel

    rows = []
    seen = set()
    for spectrum in read_mgf(truth):
        sid = spectrum.meta.get("TITLE")
        if not sid or sid in seen:
            raise ValueError(f"{truth}: missing or duplicate TITLE {sid!r}")
        seen.add(sid)
        panel = predictions.get(sid)
        predicted = np.asarray(panel["peaks"] if panel else []).reshape(-1, 2)
        expected = np.column_stack((spectrum.mz, spectrum.intensity))
        pairs = match(predicted, expected, tolerance)
        header = {key.upper(): value for key, value in panel["header"].items()} if panel else {}
        fields = [field for field in FIELDS if field in spectrum.meta]
        headers_correct = sum(
            same(field, str(header[field]), spectrum.meta[field])
            for field in fields if header.get(field) is not None
        )
        count = len(pairs)
        rows.append({
            "spectrum_id": sid,
            "prediction_present": panel is not None,
            "matched_peaks": count,
            "truth_peaks": len(expected),
            "predicted_peaks": len(predicted),
            "recall": count / len(expected) if len(expected) else None,
            "precision": count / len(predicted) if len(predicted) else None,
            "mean_absolute_mz_error": (
                float(np.mean([abs(predicted[i, 0] - expected[j, 0]) for i, j in pairs]))
                if pairs else None
            ),
            "mean_absolute_intensity_error": (
                float(np.mean([abs(predicted[i, 1] - expected[j, 1]) for i, j in pairs]))
                if pairs else None
            ),
            "headers_correct": headers_correct,
            "headers_expected": len(fields),
            "header_accuracy": headers_correct / len(fields) if fields else None,
        })
    if not rows:
        raise ValueError(f"{truth}: no truth spectra")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extracted", type=Path, required=True)
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("outputs/evaluation/extraction.csv"))
    parser.add_argument("--tol", type=float, default=0.1)
    args = parser.parse_args()
    rows = evaluate_extraction(args.extracted, args.truth, tolerance=args.tol)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Evaluated {len(rows)} truth spectra; wrote {args.output}")


if __name__ == "__main__":
    main()
