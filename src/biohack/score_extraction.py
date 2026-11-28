"""Score extracted spectra against a known-answer MGF.

    uv run python -m biohack.score_extraction outputs/examples.mgf \
        submission_files/example_submission_files/spectra.mgf

Peaks match greedily within --tol m/z, biggest true peaks first.
"""
from __future__ import annotations

import argparse

import numpy as np

from biohack.library import read_mgf

FIELDS = ("PEPMASS", "IONMODE", "ADDUCT", "COLLISION_ENERGY", "INSTRUMENT_TYPE", "FORMULA")


def match(pred, true, tol):
    """Pair predicted and true peaks (m/z, intensity arrays) as (pred_row, true_row)."""
    used, pairs = set(), []
    for j in np.argsort(-true[:, 1]):
        d = np.abs(pred[:, 0] - true[j, 0]) if len(pred) else np.array([])
        cands = [i for i in np.argsort(d) if d[i] <= tol and i not in used]
        if cands:
            used.add(cands[0])
            pairs.append((cands[0], j))
    return pairs


def same(field, a, b):
    """Do two header values agree? Numbers within 0.01, text ignoring case."""
    if a is None or b is None:
        return False
    if field in ("PEPMASS", "COLLISION_ENERGY"):
        try:
            return abs(float(a.split()[0]) - float(b.split()[0])) <= 0.01
        except ValueError:
            return False
    return a.strip().lower() == b.strip().lower()


def main(argv=None):
    """Print a per-spectrum table and the overall peak and header scores."""
    ap = argparse.ArgumentParser()
    ap.add_argument("pred")
    ap.add_argument("truth")
    ap.add_argument("--tol", type=float, default=0.5)
    a = ap.parse_args(argv)
    pred = {s.meta["TITLE"]: s for s in read_mgf(a.pred)}
    rows, tot = [], dict(tp=0, nt=0, np=0, dmz=[], dint=[], fok=0, fn=0)
    for t in read_mgf(a.truth):
        sid = t.meta["TITLE"]
        tr = np.c_[t.mz, t.intensity]
        p = pred.get(sid)
        pr = np.c_[p.mz, p.intensity] if p is not None and len(p.mz) else np.zeros((0, 2))
        pairs = match(pr, tr, a.tol)
        dmz = [abs(pr[i, 0] - tr[j, 0]) for i, j in pairs]
        dint = [abs(pr[i, 1] - tr[j, 1]) for i, j in pairs]
        fok = sum(same(f, (p.meta.get(f) if p else None), t.meta.get(f)) for f in FIELDS if f in t.meta)
        fn = sum(f in t.meta for f in FIELDS)
        rows.append((sid, len(pairs), len(tr), len(pr), np.mean(dmz) if dmz else np.nan,
                     np.mean(dint) if dint else np.nan, f"{fok}/{fn}"))
        tot["tp"] += len(pairs); tot["nt"] += len(tr); tot["np"] += len(pr)
        tot["dmz"] += dmz; tot["dint"] += dint; tot["fok"] += fok; tot["fn"] += fn
    print(f"{'id':7} {'found':>7} {'extra':>6} {'|dmz|':>7} {'|dint|':>7} header")
    for sid, tp, nt, np_, dm, di, f in rows:
        print(f"{sid:7} {tp:>3}/{nt:<3} {np_ - tp:>6} {dm:7.3f} {di:7.3f} {f}")
    rec = tot["tp"] / max(1, tot["nt"]); prec = tot["tp"] / max(1, tot["np"])
    print(f"\npeak recall {rec:.0%}   precision {prec:.0%}   median |dmz| {np.median(tot['dmz']):.3f}"
          f"   median |dint| {np.median(tot['dint']):.3f}   header {tot['fok']}/{tot['fn']}")
    unexpected = len(set(pred) - {row[0] for row in rows})
    if unexpected:
        print(f"{unexpected} predicted spectra are not in the truth file (not counted above)")


if __name__ == "__main__":
    main()
