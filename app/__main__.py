"""Spectra: a local window onto the team pipeline.

    uv run python -m app                          # open the app
    uv run python -m app --data PATH --port 8765 --no-browser

Flow: add images, read them, match Library 1, match Library 2, results.
Each run writes to outputs/runs/<time>/ (gitignored). Standard library plus the
project's own dependencies; binds to 127.0.0.1 and makes no network calls.

Nothing here edits pipeline output. Team code under src/biohack/ is imported
read-only (matching and fragment functions) so the app shows the same numbers
the pipeline produces.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import pickle
import re
import shutil
import subprocess
import sys
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

STATIC = Path(__file__).parent / "static"
IMAGE_EXT = {".png", ".jpg", ".jpeg"}
HEADER_ORDER = ("PEPMASS", "CHARGE", "IONMODE", "ADDUCT", "COLLISION_ENERGY",
                "INSTRUMENT_TYPE", "FORMULA")
REVIEW_STATES = ("not_reviewed", "confirmed", "unsure", "rejected")
TITLE_RE = re.compile(r"^\d{4}[a-c]?$")
EXAMPLE = Path("submission_files/example_submission_files")
RUNS = Path("outputs/runs")
UPLOADS = Path("outputs/uploads")
L1_TOL = 0.07          # biohack.match default fragment tolerance
L2_PPM_LADDER = (1000, 300, 100, 30, 10)   # narrowing steps; 10 ppm is library2's default

CFG = {
    "data": Path("data"),
    "cache": Path("cache/library_fast.pkl"),
    "source": "none",                 # project | example | upload
    "images": None,
    "run_dir": None,
    "submission": Path("submission_files"),
    "review": Path("outputs/review"),
}
STAGES = [
    {"key": "read", "name": "Reading images", "unit": "images"},
    {"key": "lib1", "name": "Matching Library 1", "unit": "spectra"},
    {"key": "lib2", "name": "Matching Library 2", "unit": "spectra"},
]
DEFAULTS = {"data": CFG["data"], "cache": CFG["cache"]}
RUN = {"state": "idle", "stage": -1, "stages": [], "log": [], "error": "", "example": False}
LOCK = threading.Lock()
MEMO: dict = {}            # per-process caches: library records, candidates, stage views


# --------------------------------------------------------------------------- helpers

def project_images() -> Path:
    return CFG["data"] / "spectra_images"


def image_files(d: Path | None) -> list[Path]:
    if not d or not d.is_dir():
        return []
    return sorted(f for f in d.iterdir() if f.suffix.lower() in IMAGE_EXT)


def read_csv(path: Path | None) -> list[dict]:
    if not path or not path.exists():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def run_path(name: str) -> Path | None:
    return CFG["run_dir"] / name if CFG["run_dir"] else None


def is_example() -> bool:
    return bool(CFG["run_dir"] and CFG["run_dir"].name.endswith("-example"))


def run_meta() -> dict:
    f = run_path("run.json")
    try:
        return json.loads(f.read_text()) if f and f.exists() else {}
    except (OSError, json.JSONDecodeError):
        return {}


def is_synthetic() -> bool:
    return bool(run_meta().get("synthetic"))


def list_runs() -> list[dict]:
    out = []
    for p in sorted(RUNS.glob("*"), reverse=True) if RUNS.is_dir() else []:
        if not (p / "extracted").is_dir():
            continue
        kind = "synthetic" if p.name.endswith("-synthetic") else "example" if p.name.endswith("-example") else "real"
        images = sum(1 for _ in (p / "extracted").glob("*.json"))
        if images:                                   # a run that stopped before reading anything is not worth opening
            out.append({"name": p.name, "kind": kind, "images": images})
    return out


def log(line: str) -> None:
    with LOCK:
        RUN["log"].append(line.rstrip())
        RUN["log"] = RUN["log"][-300:]
    if CFG["run_dir"]:                       # kept with the run, so it is still there after a restart
        with (CFG["run_dir"] / "log.txt").open("a") as fh:
            fh.write(line.rstrip() + "\n")


def latest_run() -> Path | None:
    runs = sorted(p for p in RUNS.glob("*") if (p / "extracted").is_dir()) if RUNS.is_dir() else []
    return runs[-1] if runs else None


def fnum(v) -> float | None:
    try:
        x = float(str(v).split()[0])
    except (TypeError, ValueError, IndexError):
        return None
    return x if x == x and x not in (float("inf"), float("-inf")) else None     # nan is not valid JSON


# --------------------------------------------------------------------------- extracted panels

def panel_files() -> list[Path]:
    d = run_path("extracted")
    if not d or not d.is_dir():
        return []
    return sorted(d.glob("*.json"), key=lambda p: (p.stat().st_mtime, p.name))


def iter_panels():
    """(image name, panel index, panel count, panel dict) in the order they were read."""
    for f in panel_files():
        try:
            raw = json.loads(f.read_text())
        except (OSError, json.JSONDecodeError):
            continue
        panels = raw.get("panels", [])
        for k, p in enumerate(panels):
            p.setdefault("spectrum_id", f.stem)
            yield raw.get("image") or f"{f.stem}.png", k, len(panels), p


def find_panel(sid: str):
    d = run_path("extracted")
    if not d:
        return None
    for stem in (sid, sid[:-1]):
        f = d / f"{stem}.json"
        if f.exists():
            raw = json.loads(f.read_text())
            panels = raw.get("panels", [])
            for k, p in enumerate(panels):
                if p.get("spectrum_id") == sid:
                    return raw.get("image") or f"{stem}.png", k, len(panels), p
    return None


def peaks_with_px(p: dict) -> list[dict]:
    px = p.get("peak_px") or []
    return [{"mz": mz, "int": it, "px": px[i] if i < len(px) else None}
            for i, (mz, it) in enumerate(p.get("peaks") or [])]


# --------------------------------------------------------------------------- Library 1 view

def library_records():
    """The Library 1 cache written by biohack.match (precursor, mode, smiles, ik14, name, mz, sqrt-int, norm)."""
    key = ("lib", str(CFG["cache"]))
    if key not in MEMO:
        MEMO[key] = pickle.loads(CFG["cache"].read_bytes()) if CFG["cache"].exists() else None
    return MEMO[key]


def pair_peaks(q: list, lib_mz, lib_w, tol: float = L1_TOL) -> list[list[int]]:
    """One-to-one pairs, query peaks taken by intensity, as biohack.match.cosine does."""
    used, pairs = set(), []
    for i in sorted(range(len(q)), key=lambda i: -q[i][1]):
        best, best_j = 0.0, -1
        for j, mz in enumerate(lib_mz):
            if j not in used and abs(mz - q[i][0]) <= tol and lib_w[j] > best:
                best, best_j = lib_w[j], j
        if best_j >= 0:
            used.add(best_j)
            pairs.append([i, best_j])
    return pairs


def view_lib1(sid: str | None) -> dict:
    rows = [r for r in read_csv(run_path("ids_library1.csv")) if r.get("smiles") or r.get("inchikey14")]
    out = {"ids": [r["spectrum_id"] for r in rows], "reason": ""}
    if is_example():
        out["reason"] = "Example run. The example set ships with its answers, so no library search ran."
        return out
    if not rows:
        out["reason"] = "No Library 1 results yet."
        return out
    row = next((r for r in rows if r["spectrum_id"] == sid), rows[-1])
    found = find_panel(row["spectrum_id"])
    if not found:
        out["reason"] = f"Spectrum {row['spectrum_id']} is not in this run's extracted files."
        return out
    query = [list(x) for x in found[3].get("peaks") or []]
    out.update(id=row["spectrum_id"], query=query, smiles=row.get("smiles", ""),
               inchikey14=row.get("inchikey14", ""), score=fnum(row.get("score")),
               n_matched=fnum(row.get("n_matched_peaks")), library=None, pairs=[])
    lib = library_records()
    if lib is None:
        out["reason"] = f"Library cache not found at {CFG['cache']}, so the reference spectrum can't be drawn."
        return out
    from biohack.match import cosine
    prec = fnum((found[3].get("header") or {}).get("PEPMASS"))
    best = None
    for rec in lib:
        if rec[3] != row.get("inchikey14"):
            continue
        if prec is not None and abs(rec[0] - prec) > 0.02:
            continue
        score, _ = cosine([q[0] for q in query], [q[1] for q in query], rec[5], rec[6], rec[7], tol=L1_TOL)
        if best is None or score > best[0]:
            best = (score, rec)
    if best is None:
        out["reason"] = "The matched molecule's reference spectrum isn't in the library cache."
        return out
    rec = best[1]
    lib_mz = [float(x) for x in rec[5]]
    lib_w = [float(w) for w in rec[6]]
    out["library"] = {"mz": lib_mz, "int": [w * w for w in lib_w], "precursor": rec[0], "name": rec[4]}
    out["pairs"] = pair_peaks(query, lib_mz, lib_w)          # cache stores sqrt(intensity)
    return out


# --------------------------------------------------------------------------- Library 2 view

def candidates():
    path = CFG["data"] / "candidates" / "candidates.csv"
    key = ("cands", str(path))
    if key not in MEMO:
        if not path.exists():
            MEMO[key] = None
        else:
            from biohack.library2 import load_candidates
            MEMO[key], _ = load_candidates(path)
    return MEMO[key]


def view_lib2(sid: str | None) -> dict:
    rows = read_csv(run_path("ids_library2.csv"))
    out = {"ids": [r["spectrum_id"] for r in rows], "reason": ""}
    if is_example():
        out["reason"] = "Example run. The example set ships with its answers, so no candidate screen ran."
        return out
    if not rows:
        out["reason"] = "No Library 2 results yet."
        return out
    cands = candidates()
    if cands is None:
        out["reason"] = f"Candidates file not found under {CFG['data']}/candidates/, so the mass window can't be redrawn."
        return out
    row = next((r for r in rows if r["spectrum_id"] == sid), rows[-1])
    key = (str(CFG["run_dir"]), row["spectrum_id"])
    if key in MEMO:
        return {**MEMO[key], "ids": out["ids"]}
    found = find_panel(row["spectrum_id"])
    if not found:
        out["reason"] = f"Spectrum {row['spectrum_id']} is not in this run's extracted files."
        return out
    from biohack.library2 import screen_panel, shortlist_panel
    panel = {"spectrum_id": row["spectrum_id"], "header": found[3].get("header") or {},
             "peaks": [list(x) for x in found[3].get("peaks") or []]}
    ladder = [{"ppm": None, "n": len(cands)}]
    last = None
    for ppm in L2_PPM_LADDER:
        last = shortlist_panel(panel, cands, ppm=ppm)
        ladder.append({"ppm": ppm, "n": len(last["candidates"]), "window_da": last["mass_screening"]["window_da"]})
    screening = last["mass_screening"] if last else {}
    survivors = sorted(last["candidates"], key=lambda c: min(abs(h["mass_error_da"] or 0) for h in c["hypotheses"]))[:12] if last else []
    ranked = []
    if survivors:
        keep = {c["candidate_id"] for c in survivors}
        record = screen_panel(panel, [c for c in cands if c.candidate_id in keep], ppm=L2_PPM_LADDER[-1])
        for c in record["candidates"][:5]:
            best = next(h for h in c["hypotheses"] if h["adduct"] == c["best_adduct"])
            ranked.append({"candidate_id": c["candidate_id"], "formula": c["formula"], "smiles": c["smiles"],
                           "explained": c["score"], "matched": c["matched_peak_count"], "adduct": c["best_adduct"],
                           "predicted": sorted({round(f["mz"], 4) for f in best["fragments"]["peaks"]}),
                           "matched_mz": c["matched_mz"]})
    res = {"id": row["spectrum_id"], "observed": panel["peaks"], "ladder": ladder,
           "status": screening.get("status"), "status_reason": screening.get("reason"),
           "observed_mz": screening.get("observed_mz"), "ranked": ranked,
           "chosen": row.get("candidate_id", ""), "reason": ""}
    MEMO[key] = res
    return {**res, "ids": out["ids"]}


def view_read(sid: str | None) -> dict:
    panels = list(iter_panels())
    ids = [p["spectrum_id"] for _, _, _, p in panels]
    if not panels:
        return {"ids": [], "reason": "No extracted files yet."}
    pick = next((x for x in panels if x[3]["spectrum_id"] == sid), None)
    if pick is None:                         # newest panel that has peaks, else newest
        pick = next((x for x in reversed(panels) if x[3].get("peaks")), panels[-1])
    image, k, n, p = pick
    return {"ids": ids, "id": p["spectrum_id"], "image": image, "panel": k, "n_panels": n,
            "peaks": [list(x) for x in p.get("peaks") or []], "header": p.get("header") or {},
            "notes": p.get("notes", ""), "reason": ""}


# --------------------------------------------------------------------------- results

_formula_cache: dict[str, str] = {}


def formula(smiles: str) -> str:
    if not smiles:
        return ""
    if smiles not in _formula_cache:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
        RDLogger.DisableLog("rdApp.*")
        m = Chem.MolFromSmiles(smiles)
        _formula_cache[smiles] = CalcMolFormula(m) if m else ""
    return _formula_cache[smiles]


def molecules() -> list[dict]:
    groups: dict[str, list] = {}
    sources = (("Answer key", "answers.csv"),) if is_example() else (
        ("Library 1", "ids_library1.csv"), ("Library 2", "ids_library2.csv"))
    for src, name in sources:
        for r in read_csv(run_path(name)):
            if not (r.get("smiles") or r.get("inchikey14")):
                continue
            groups.setdefault(r["spectrum_id"], []).append({
                "source": src, "smiles": r.get("smiles", ""), "inchikey14": r.get("inchikey14", ""),
                "score": fnum(r.get("score")), "formula": formula(r.get("smiles", "")),
                "n_matched": fnum(r.get("n_matched_peaks")),
                "n_window": fnum(r.get("n_candidates_in_mass_window")),
                "candidate_id": r.get("candidate_id", ""),
            })
    submitted = {r["spectrum_id"]: r for r in read_csv(run_path("structures.csv"))}
    merged = merge_sources()
    rows = []
    for sid, cands in groups.items():
        cands.sort(key=lambda c: (c["source"] != "Library 1", -(c["score"] or 0)))   # measured match first
        sub, how = submitted.get(sid), merged.get(sid, {})
        if sub is not None:                     # the merge's choice goes first, as structures.csv has it
            key, smi = sub.get("inchikey14", ""), sub.get("smiles", "")
            want = "Library 2" if how.get("source") == "library2" else "Library 1"
            hit = next((c for c in cands if c["source"] == want and ((key and c["inchikey14"] == key) or (smi and c["smiles"] == smi))), None) \
                or next((c for c in cands if (key and c["inchikey14"] == key) or (smi and c["smiles"] == smi)), None)
            for c in cands:
                c["submitted"] = c is hit
            if hit:
                cands.remove(hit); cands.insert(0, hit)
        rows.append({"id": sid, "candidates": cands, "submitted": bool(sub and sub.get("smiles")) if submitted else True,
                     "merge": how.get("source") or ("" if not submitted else ("library1" if sub and sub.get("smiles") else "none")),
                     "merge_score": fnum(how.get("score"))})
    rows.sort(key=lambda r: r["id"])
    return rows


def merge_sources() -> dict[str, dict]:
    """structures_sources.csv from the merge: which library each submitted structure came from."""
    return {r["spectrum_id"]: r for r in read_csv(run_path("structures_sources.csv"))}


def tid(t) -> str:
    t = str(t or "")
    return t if t.startswith("target_") else f"target_{t}"


def manual_picks() -> dict:
    """manual_picks.csv (target_id, spectrum_id, rank, reason): picks a person made, which docking fills around."""
    path = run_path("manual_picks.csv")
    if not (path and path.exists()) and not (is_synthetic() or is_example()):
        path = Path("src/biohack/manual_picks.csv")
    return {(tid(r.get("target_id")), r.get("spectrum_id", "")): r.get("reason") or "" for r in read_csv(path)}


def handoff_audit() -> dict:
    """evaluation/binder_handoff_audit.csv from biohack.evaluate_submission: each pick traced back to its docking row."""
    return {(tid(r.get("target_id")), r.get("spectrum_id", "")): {"status": r.get("status", ""), "reason": r.get("reason", "")}
            for r in read_csv(run_path("evaluation/binder_handoff_audit.csv"))}


def binding() -> dict:
    src = run_path("targets.csv")
    if not (src and src.exists()) and not (is_synthetic() or is_example()):
        src = CFG["submission"] / "targets.csv"
    rows = read_csv(src)
    dock, per = docking()
    hand, audit = manual_picks(), handoff_audit()
    targets = {f"target_{n}": [] for n in range(1, 6)}
    for r in rows:
        t, sid = tid(r.get("target_id")), r.get("spectrum_id", "")
        d = dock.get((t, sid)) or {}
        targets.setdefault(t, []).append({"spectrum_id": sid, "rank": r.get("rank", ""), "score": d.get("score"),
                                          "manual": (t, sid) in hand, "reason": hand.get((t, sid), ""),
                                          "audit": audit.get((t, sid))})
    for v in targets.values():
        v.sort(key=lambda r: str(r["rank"]))
    out = []
    for k, v in targets.items():
        s = per.get(k) or {}
        out.append({"id": k, "picks": v, "scored": s.get("scored", 0), "failed": s.get("failed", 0),
                    "best": s.get("best"), "shortlist": s.get("shortlist", [])})
    return {"source": str(src) if src else "", "has_rows": bool(rows), "docked": bool(dock),
            "manual": len(hand), "targets": out}


def load_reviews() -> dict[str, dict]:
    return {r["spectrum_id"]: r for r in read_csv(CFG["review"] / "flags.csv")}


def save_review(sid: str, status: str, note: str = "") -> None:
    if status not in REVIEW_STATES:
        raise ValueError(status)
    rows = load_reviews()
    rows[sid] = {"spectrum_id": sid, "status": status, "note": note.replace("\n", " ")[:300],
                 "time": time.strftime("%Y-%m-%d %H:%M")}
    CFG["review"].mkdir(parents=True, exist_ok=True)
    with (CFG["review"] / "flags.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["spectrum_id", "status", "note", "time"])
        w.writeheader()
        w.writerows(sorted(rows.values(), key=lambda r: r["spectrum_id"]))


def panel_index() -> list[dict]:
    """One row per panel for the triage grid. Cached until the run's files change."""
    files = panel_files()
    sig = (str(CFG["run_dir"]), len(files), files[-1].stat().st_mtime if files else 0,
           *(p.stat().st_mtime if p and p.exists() else 0 for p in (run_path("ids_library1.csv"), run_path("ids_library2.csv"), run_path("answers.csv"))))
    if MEMO.get("index_sig") != sig:
        named = {m["id"]: m["candidates"][0]["source"] for m in molecules()}
        rows = []
        for image, k, n, p in iter_panels():
            peaks = p.get("peaks") or []
            sid = p["spectrum_id"]
            src = named.get(sid)
            notes = (p.get("notes") or "").strip()
            if not peaks:
                state, why = "no_signal", notes or "no peaks read"
            elif src in ("Library 1", "Answer key"):
                state, why = ("unsure", f"named, but the reader noted: {notes}") if notes and not notes.startswith("replayed") else ("hit", f"named by {src}")
            elif src == "Library 2":
                state, why = "unsure", "named only from predicted fragments"
            else:
                state, why = "unsure", f"peaks read, no molecule named{', ' + notes if notes else ''}"
            hdr = p.get("header") or {}
            rows.append({"id": sid, "image": image, "state": state, "why": why, "named_by": src or "",
                         "peaks": [[round(mz, 2), round(it, 3)] for mz, it in peaks],
                         "layout": "stacked" if n > 1 else "single", "format": Path(image).suffix.lstrip(".").upper().replace("JPEG", "JPG"),
                         "header": "printed" if hdr else "none"})
        MEMO["index"], MEMO["index_sig"] = rows, sig
    reviews = load_reviews()
    return [{**r, "review": reviews.get(r["id"], {}).get("status", "not_reviewed")} for r in MEMO["index"]]


# --------------------------------------------------------------------------- 3D: proteins, ligands, poses

ELEMENTS = {"C": 0, "N": 1, "O": 2, "S": 3}
POCKET_RADIUS = 8.0     # Å from the pocket centre in pockets.csv


def pockets() -> dict:
    out = {}
    for r in read_csv(CFG["data"] / "proteins" / "pockets.csv"):
        t = str(r.get("target_id", ""))
        t = t if t.startswith("target_") else f"target_{t}"
        out[t] = {"centre": [fnum(r.get(f"centre_{a}")) for a in "xyz"], "size": [fnum(r.get(f"size_{a}")) for a in "xyz"]}
    return out


def protein(target: str) -> dict | None:
    """Protein atoms for the 3D view: [x, y, z, element code, in pocket]. Waters and bound molecules left out."""
    key = ("protein", str(CFG["data"]), target)
    if key in MEMO:
        return MEMO[key]
    path = CFG["data"] / "proteins" / f"{target}.pdb"
    if not path.exists():
        return None
    pocket = pockets().get(target)
    atoms, residues, chains, pocket_res = [], set(), set(), {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        el = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
        inside = 0
        if pocket and None not in pocket["centre"] and None not in pocket["size"]:
            inside = int(all(abs(c - pc) <= sz / 2 for c, pc, sz in zip((x, y, z), pocket["centre"], pocket["size"])))
        atoms.append([round(x, 2), round(y, 2), round(z, 2), ELEMENTS.get(el, 4), inside])
        residues.add((line[21], line[22:27]))
        chains.add(line[21])
        if pocket and None not in pocket["centre"]:
            d = sum((c - pc) ** 2 for c, pc in zip((x, y, z), pocket["centre"])) ** 0.5
            if d <= POCKET_RADIUS:                          # residues lining the pocket centre, not the whole docking box
                k = (line[21].strip(), int(line[22:26]))
                pocket_res[k] = (line[17:20].strip(), min(d, pocket_res.get(k, ("", 1e9))[1]))
    MEMO[key] = {"target": target, "atoms": atoms, "pocket": pocket, "n_atoms": len(atoms),
                 "n_residues": len(residues), "n_chains": len(chains),
                 "pocket_residues": sorted([c, r] for c, r in pocket_res),
                 "pocket_detail": sorted(([c, r, n, round(d, 1)] for (c, r), (n, d) in pocket_res.items()), key=lambda x: x[3]),
                 "pocket_radius": POCKET_RADIUS, "chains": sorted(c.strip() or "A" for c in chains)}
    return MEMO[key]


def protein_pdb(target: str) -> str | None:
    """Protein atom records only, for the cartoon view. Waters and bound molecules left out."""
    path = CFG["data"] / "proteins" / f"{target}.pdb"
    if not path.exists():
        return None
    keep = ("HELIX", "SHEET", "ATOM", "TER")       # helix and sheet records drive the cartoon
    return "\n".join(l for l in path.read_text().splitlines() if l.startswith(keep)) + "\nEND\n"


def ligand_sdf(smiles: str) -> str | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None or not mol.GetNumAtoms():
        return None
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=7) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol)
    return Chem.MolToMolBlock(Chem.RemoveHs(mol))


def hero() -> list[dict]:
    """The start screen's material: the organisers' invented example molecules, their real example
    peak lists, 2D layouts, and fragments predicted by biohack.library2. Safe to show anywhere."""
    if "hero" in MEMO:
        return MEMO["hero"]
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    RDLogger.DisableLog("rdApp.*")
    try:
        from biohack.library2 import ADDUCTS, FRAGMENT_RULE_VERSION, _fragments, _match_fragments
    except ImportError:
        _fragments = None
    blocks = {b["id"]: b for b in parse_mgf(EXAMPLE / "spectra.mgf")}
    out = []
    for r in read_csv(EXAMPLE / "structures.csv"):
        b, mol = blocks.get(r["spectrum_id"]), Chem.MolFromSmiles(r.get("smiles") or "")
        if not b or mol is None or not mol.GetNumAtoms() or not b["peaks"]:
            continue
        Chem.Kekulize(mol, clearAromaticFlags=True)        # draw aromatic rings as alternating bonds
        AllChem.Compute2DCoords(mol)
        conf = mol.GetConformer()
        top = max(p[1] for p in b["peaks"]) or 1
        peaks = [[p[0], p[1] / top] for p in b["peaks"]]
        predicted, matched = [], []
        adduct = b["header"].get("ADDUCT", "[M+H]+").replace(" ", "")
        if _fragments and adduct in ADDUCTS:
            try:
                predicted = sorted({round(f["mz"], 4) for f in _fragments(Chem.MolToSmiles(mol), adduct, FRAGMENT_RULE_VERSION)["peaks"]})
                matched = _match_fragments(peaks, predicted, 0.02)["matched_mz"]
            except Exception:
                predicted, matched = [], []
        out.append({"id": r["spectrum_id"], "smiles": r["smiles"], "formula": CalcMolFormula(mol), "adduct": adduct,
                    "atoms": [[round(conf.GetAtomPosition(i).x, 3), round(conf.GetAtomPosition(i).y, 3), a.GetSymbol()] for i, a in enumerate(mol.GetAtoms())],
                    "bonds": [[bd.GetBeginAtomIdx(), bd.GetEndAtomIdx(), int(bd.GetBondTypeAsDouble())] for bd in mol.GetBonds()],
                    "peaks": peaks, "predicted": predicted, "matched": matched, "sdf": ligand_sdf(r["smiles"])})
    MEMO["hero"] = out
    return out


# the start page cycles through these public complexes (RCSB PDB, public domain); none is a challenge target
HERO = [
    ("3PTB", "trypsin", "BEN", "benzamidine", "NC(=N)c1ccccc1"),
    ("1STP", "streptavidin", "BTN", "biotin", "OC(=O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12"),
    ("3HS4", "carbonic anhydrase II", "AZM", "acetazolamide", "CC(=O)Nc1nnc(s1)S(N)(=O)=O"),
    ("1HSG", "HIV-1 protease", "MK1", "indinavir",
     "CC(C)(C)NC(=O)[C@@H]1CN(Cc2cccnc2)CCN1C[C@@H](O)C[C@@H](Cc1ccccc1)C(=O)N[C@@H]1c2ccccc2C[C@@H]1O"),
]
HERO_DIR = Path(__file__).parent / "synthetic" / "proteins"


def hero_pdb(pdb_id: str) -> str | None:
    if pdb_id not in {h[0] for h in HERO}:
        return None
    keep = ("HELIX", "SHEET", "ATOM", "TER")
    return "\n".join(l for l in (HERO_DIR / f"{pdb_id}.pdb").read_text().splitlines() if l.startswith(keep)) + "\nEND\n"


def hero_story(i: int = 0) -> dict:
    """One beat of the start page's loop: a spectrum, the molecule it names, and where that molecule sits
    in its protein. The pose and pocket come from the crystal structure; the spectrum is biohack.library2's
    predicted fragments with made-up heights, so the page labels it an illustration."""
    i %= len(HERO)
    if ("story", i) in MEMO:
        return MEMO[("story", i)]
    import math
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    RDLogger.DisableLog("rdApp.*")
    pdb_id, protein, resn, name, smiles = HERO[i]
    lines = (HERO_DIR / f"{pdb_id}.pdb").read_text().splitlines()
    het = [l for l in lines if l.startswith("HETATM") and l[17:20] == resn and l[16] in " A"]
    first = (het[0][21], het[0][22:26])                # one copy of the ligand
    lig = [l for l in het if (l[21], l[22:26]) == first]
    xyz = lambda l: (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    lig_xyz = [xyz(l) for l in lig]
    near: dict = {}                                    # residue -> (name, closest approach to the ligand in Å)
    for l in lines:
        if l.startswith("ATOM"):
            dist = min(sum((a - b) ** 2 for a, b in zip(xyz(l), q)) for q in lig_xyz) ** 0.5
            key = (l[21].strip(), int(l[22:26]))
            if dist < 4.5 and dist < near.get(key, ("", 99))[1]:
                near[key] = (l[17:20].title(), round(dist, 2))
    pocket = sorted(near.items(), key=lambda kv: kv[1][1])
    pose = Chem.MolFromPDBBlock("\n".join(lig) + "\nEND\n", removeHs=False)
    try:
        pose = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles), pose)
    except Exception:
        pass                                           # keep the bonds RDKit guessed from distances
    mol = Chem.MolFromSmiles(smiles)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    AllChem.Compute2DCoords(mol)
    conf = mol.GetConformer()
    prec = Descriptors.ExactMolWt(mol) + 1.007276
    mzs = {round(prec, 4)}
    if any(a.GetSymbol() == "N" for a in mol.GetAtoms()):
        mzs.add(round(prec - 17.0265, 4))
    if any(a.GetSymbol() == "O" for a in mol.GetAtoms()):
        mzs.add(round(prec - 18.0106, 4))
    try:
        from biohack.library2 import FRAGMENT_RULE_VERSION, _fragments
        frags = sorted({round(f["mz"], 4) for f in _fragments(smiles, "[M+H]+", FRAGMENT_RULE_VERSION)["peaks"] if f["mz"] > 40})
        step = max(1, len(frags) // 6)
        mzs.update(frags[::step][:6])
    except Exception:
        pass
    height = lambda mz: 0.15 + 0.85 * (math.sin(mz * 12.9898) * 43758.5453 % 1)
    peaks = sorted([mz, round(height(mz), 2)] for mz in mzs)
    top = max(h for _, h in peaks)
    peaks = [[mz, round(h / top, 2)] for mz, h in peaks]
    out = {"i": i, "n": len(HERO), "name": name, "protein": protein, "pdb": pdb_id, "formula": CalcMolFormula(mol),
           "peaks": peaks,
           "atoms": [[round(conf.GetAtomPosition(k).x, 3), round(conf.GetAtomPosition(k).y, 3), a.GetSymbol()] for k, a in enumerate(mol.GetAtoms())],
           "bonds": [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())] for b in mol.GetBonds()],
           "centre": [round(sum(c[k] for c in lig_xyz) / len(lig_xyz), 3) for k in range(3)],
           "pocket": [[c, r, nm, dist] for (c, r), (nm, dist) in pocket], "sdf": Chem.MolToMolBlock(pose) + "$$$$\n"}
    MEMO[("story", i)] = out
    return out

def mol3d(mol) -> dict:
    conf = mol.GetConformer()
    atoms = [[round(conf.GetAtomPosition(i).x, 3), round(conf.GetAtomPosition(i).y, 3), round(conf.GetAtomPosition(i).z, 3),
              ELEMENTS.get(a.GetSymbol().upper(), 4)] for i, a in enumerate(mol.GetAtoms())]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())] for b in mol.GetBonds()]
    return {"atoms": atoms, "bonds": bonds}


def ligand3d(smiles: str) -> dict | None:
    """3D coordinates generated by RDKit from the SMILES (ETKDG, then MMFF). Not a docked pose."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None or not mol.GetNumAtoms():
        return None
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=7) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol)
    return mol3d(Chem.RemoveHs(mol))


def pose_path(target: str) -> Path | None:
    dirs = [run_path("poses")] + ([] if is_synthetic() or is_example() else [CFG["submission"] / "poses"])
    for d in dirs:
        if d and (d / f"{target}.sdf").exists():
            return d / f"{target}.sdf"
    return None


def pose_blocks(target: str) -> list[tuple[str, str]]:
    """(spectrum_id, SDF record) for each pose in poses/target_<n>.sdf. Docking writes one per pick, best first."""
    path = pose_path(target)
    if not path:
        return []
    out = []
    for rec in path.read_text().split("$$$$"):
        if not rec.strip():
            continue
        m = re.search(r">\s*<spectrum_id>[^\n]*\n([^\n]+)", rec)
        sid = m.group(1).strip() if m else rec.lstrip("\n").splitlines()[0].split()[0] if rec.strip() else ""
        out.append((sid, rec.strip("\n") + "\n$$$$\n"))
    return out


def pose_sdf(target: str, sid: str = "") -> str | None:
    blocks = pose_blocks(target)
    if not blocks:
        return None
    return next((b for s, b in blocks if s == sid), None) if sid else blocks[0][1]


def pose(target: str, sid: str = "") -> dict | None:
    """The docked binder, in the protein's frame, when docking has written one."""
    text = pose_sdf(target, sid)
    if not text:
        return None
    sid = sid or pose_blocks(target)[0][0]
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromMolBlock(text.split("$$$$")[0])
    return {**mol3d(mol), "source": str(pose_path(target)), "id": sid, "ids": [s for s, _ in pose_blocks(target)]} if mol else None


def structure_svg(smiles: str) -> str | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Draw import rdMolDraw2D
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return None
    d = rdMolDraw2D.MolDraw2DSVG(360, 260)
    o = d.drawOptions()
    o.useBWAtomPalette()
    o.clearBackground = False
    o.bondLineWidth = 1.5
    d.DrawMolecule(mol)
    d.FinishDrawing()
    return d.GetDrawingText()


def docking() -> tuple[dict, dict]:
    """docking.csv: every molecule-target pair docking scored (modal_dock's columns; target_id, spectrum_id, score at least).

    Returns ({(target, spectrum id): row}, {target: summary}). A molecule proposed by several spectra
    is docked once; its row is found under each of them through all_spectrum_ids."""
    path = run_path("docking.csv")
    if not (path and path.exists()) and not (is_synthetic() or is_example()):
        path = Path("outputs/docking.csv")
    key = ("docking", str(path), path.stat().st_mtime if path and path.exists() else 0)
    if key in MEMO:
        return MEMO[key]
    found, per = {}, {}
    for r in read_csv(path):
        t = tid(r.get("target_id"))
        row = {"target": t, "spectrum_id": r.get("spectrum_id", ""),
               "score": fnum(r.get("score") or r.get("docking_score") or r.get("vina_score")),
               "fast": fnum(r.get("fast_score")), "refined": fnum(r.get("refined_score")),
               "exhaustiveness": fnum(r.get("exhaustiveness")), "ligand_id": r.get("ligand_id", ""),
               "smiles": r.get("smiles", ""), "weight": fnum(r.get("molecular_weight")),
               "rank": r.get("rank_in_target", ""), "pose_file": r.get("pose_file", ""),
               "spectra": [x for x in (r.get("all_spectrum_ids") or "").split(";") if x] or [r.get("spectrum_id", "")],
               "error": r.get("error", "")}
        s = per.setdefault(t, {"scored": 0, "failed": 0, "rows": []})
        if row["score"] is None:
            s["failed"] += 1
        else:
            s["scored"] += 1
            s["rows"].append(row)
        for sid in row["spectra"]:
            found.setdefault((t, sid), row)
    for t, s in per.items():
        s["rows"].sort(key=lambda x: x["score"])
        for i, x in enumerate(s["rows"], 1):
            x["position"] = i
        s["best"] = s["rows"][0]["score"] if s["rows"] else None
        s["shortlist"] = [{k: x[k] for k in ("spectrum_id", "score", "smiles", "rank", "weight", "position")} for x in s["rows"][:8]]
        del s["rows"]
    MEMO[key] = (found, per)
    return found, per


def evaluation() -> dict:
    """What biohack.evaluate_submission said about this run, if it ran: its report and the binder trace counts."""
    rep = run_path("evaluation/report.txt")
    lines = [l for l in rep.read_text().splitlines() if l.strip()] if rep and rep.exists() else []
    audit = handoff_audit()
    counts: dict = {}
    for a in audit.values():
        counts[a["status"]] = counts.get(a["status"], 0) + 1
    reasons = sorted({a["reason"] for a in audit.values() if a["status"] != "verified" and a["reason"]})
    return {"report": lines, "audit": counts, "reasons": reasons, "ran": bool(lines or audit)}


MERGE_LABEL = {"library1": "Library 1, above the merge threshold", "library2": "Library 2, as Library 1 was unsure",
               "library1_guess": "Library 1's best guess, below the merge threshold", "none": "nothing submitted"}


def evidence(target: str, sid: str) -> dict:
    mol = next((m for m in molecules() if m["id"] == sid), None)
    found = find_panel(sid)
    dock_rows, per = docking()
    dock = dock_rows.get((target, sid))
    hand, audit = manual_picks(), handoff_audit().get((target, sid))
    pick = next((p for p in (read_csv(run_path("targets.csv")) if run_path("targets.csv") else [])
                 if tid(p.get("target_id")) == target and p.get("spectrum_id") == sid), None)
    out = {"target": target, "id": sid, "image": found[0] if found else None,
           "n_peaks": len(found[3].get("peaks") or []) if found else 0,
           "header": (found[3].get("header") or {}) if found else {},
           "molecule": mol["candidates"][0] if mol else None, "docking": dock, "lib1": None, "lib2": None,
           "merge": {"source": mol["merge"], "label": MERGE_LABEL.get(mol["merge"], ""), "score": mol["merge_score"]} if mol else None,
           "alternatives": [c for c in mol["candidates"][1:4]] if mol else [],
           "scored_in_pocket": (per.get(target) or {}).get("scored", 0),
           "rank": pick.get("rank") if pick else None,
           "manual": (target, sid) in hand, "reason": hand.get((target, sid), ""), "audit": audit,
           "has_pose": bool(pose_sdf(target, sid)), "synthetic": is_synthetic()}
    unknown = []
    if not found:
        unknown.append("This spectrum isn't in the run's extracted files.")
    if mol is None:
        unknown.append("No molecule has been named for this spectrum.")
    elif out["molecule"]["source"] == "Library 1":
        out["lib1"] = view_lib1(sid)
        if out["lib1"].get("library") is None:
            unknown.append(out["lib1"].get("reason") or "The library spectrum couldn't be drawn.")
        if mol["merge"] == "library1_guess":
            unknown.append("Library 1's match is below the merge threshold and Library 2 had nothing better, so this is a guess.")
    elif out["molecule"]["source"] == "Library 2":
        out["lib2"] = view_lib2(sid)
        unknown.append("Named from predicted fragments, not a measured spectrum. No reference spectrum of this molecule was compared.")
    else:
        unknown.append("Taken from the example's answer key. No library search ran.")
    if dock is None:
        unknown.append("No docking score for this spectrum in this pocket, so the binding claim rests on the targets file alone."
                       if out["manual"] else "No docking score yet, so the binding claim rests on the targets file alone.")
    elif dock.get("error"):
        unknown.append(f"Docking reported an error: {dock['error'][:160]}")
    if dock and not out["has_pose"]:
        unknown.append("Docking scored this molecule but kept no pose for it.")
    if out["synthetic"] and dock:
        unknown.append("Synthetic placeholder: the docking scores are random and the pose is the molecule placed at the pocket centre.")
    if audit and audit["status"] != "verified":
        unknown.append(f"The evaluator couldn't fully trace this pick ({audit['status']}: {audit['reason']}).")
    if found and not (found[3].get("header") or {}).get("PEPMASS"):
        unknown.append("No precursor mass was read from the image, so the molecular mass isn't confirmed.")
    unknown.append("Stereochemistry can't be told apart by MS/MS; isomers that fragment alike remain possible.")
    out["unknown"] = unknown
    return out


def export_checks() -> list[dict]:
    rd = CFG["run_dir"]
    sub, checks = (rd if rd and (rd / "structures.csv").exists() else CFG["submission"]), []
    mgf = sub / "spectra.mgf"
    titles = [l[6:].strip() for l in mgf.read_text().splitlines() if l.startswith("TITLE=")] if mgf.exists() else []
    bad = [t for t in titles if not TITLE_RE.match(t)]
    checks.append({"name": "spectra.mgf", "ok": bool(titles) and not bad,
                   "detail": (f"{len(titles)} spectra" + (f", {len(bad)} titles not like 0578 or 0578a" if bad else "")) if titles else "no spectra yet"})
    s = read_csv(sub / "structures.csv")
    checks.append({"name": "structures.csv", "ok": bool(s), "detail": f"{len(s)} rows, {sum(bool(r.get('smiles')) for r in s)} with SMILES" if s else "no rows yet"})
    t = read_csv(sub / "targets.csv")
    per: dict = {}
    for r in t:
        per.setdefault(r.get("target_id"), []).append(r)
    over = [k for k, v in per.items() if len(v) > 3]
    checks.append({"name": "targets.csv", "ok": bool(t) and not over,
                   "detail": (f"{len(per)} proteins, {len(t)} picks" + (f", more than 3 for {', '.join(over)}" if over else "")) if t else "no picks yet"})
    poses = sorted((sub / "poses").glob("target_*.sdf")) if (sub / "poses").is_dir() else []
    n_poses = sum(len(pose_blocks(f.stem)) for f in poses) if sub == rd else len(poses)
    checks.append({"name": "poses/", "ok": bool(poses), "detail": f"{len(poses)} proteins, {n_poses} poses" if poses else "no poses yet (optional)"})
    return checks


def md_tables(text: str) -> list[tuple[str, list[dict]]]:
    """Every markdown table in a file, with the heading above it."""
    out, heading, rows, cols = [], "", None, None
    for line in text.splitlines() + [""]:
        if line.startswith("#"):
            heading = line.lstrip("# ").strip()
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if cols is None:
                cols, rows = cells, []
            elif not set("".join(cells)) <= set("-: "):
                rows.append(dict(zip(cols, cells)))
        elif cols is not None:
            out.append((heading, rows))
            cols = rows = None
    return out


def pct(v) -> float | None:
    v = str(v).strip().rstrip("%")
    try:
        x = float(v)
    except ValueError:
        return None
    return x / 100 if x > 1 or str(v).endswith("%") else x


def accuracy() -> dict:
    """Measured accuracy, read from the files where the team records it. Nothing is estimated here."""
    out = {"extraction": None, "styles": [], "top1": None, "sources": []}
    report = Path("docs/extractor/TEST_REPORT.md")
    if report.exists():
        text = report.read_text()
        for heading, rows in md_tables(text):
            if heading.lower().startswith("scores per synthetic style") and rows:
                styles = [{"style": r["style"], "recall": pct(r["recall"]), "precision": pct(r["precision"]),
                           "mz_med": fnum(r.get("med dmz")), "mz_p95": fnum(r.get("p95 dmz"))} for r in rows]
                ok = [x for x in styles if x["recall"] is not None]
                med = sorted(x["mz_med"] for x in ok if x["mz_med"] == x["mz_med"] and x["mz_med"] is not None)
                seeds = re.search(r"(\d+) seeds per style", text)
                commit = re.search(r"Code tested: `[^`]+` at commit `(\w+)`", text)
                date = re.search(r"Date: ([0-9-]+)", text)
                out["styles"] = sorted(styles, key=lambda x: (x["recall"] if x["recall"] is not None else -1))
                out["extraction"] = {
                    "recall": sum(x["recall"] for x in ok) / len(ok), "precision": sum(x["precision"] for x in ok) / len(ok),
                    "mz_med": med[len(med) // 2] if med else None, "n_styles": len(styles),
                    "n_charts": len(styles) * int(seeds.group(1)) if seeds else None,
                    "below_line": sum(1 for x in ok if x["recall"] < 0.95 or x["precision"] < 0.95),
                    "commit": commit.group(1) if commit else "", "date": date.group(1) if date else "",
                }
                out["sources"].append(str(report))
    scores = CFG.get("scores")
    if scores and scores.exists():                      # docs/scores.md from biohack.evaluate, when present
        for heading, rows in md_tables(scores.read_text()):
            valid = [r for r in rows if (fnum(r.get("coverage")) or 0) > 0 or r.get("kind") == "ids"]
            for r in valid:
                if r.get("kind") == "ids" and fnum(r.get("top1")) is not None:
                    out["top1"] = {"value": fnum(r["top1"]), "n": r.get("n"), "time": r.get("time"), "label": r.get("label")}
            ext = [r for r in valid if r.get("kind") == "extraction"]
            if ext:
                r = ext[-1]
                out["evaluate"] = {k: fnum(r.get(k)) for k in ("recall", "precision", "mz_med", "n")} | {"time": r.get("time"), "label": r.get("label")}
        out["sources"].append(str(scores))
    head = subprocess.run(["git", "log", "-1", "--format=%h", "--", "src/biohack/extract.py"], capture_output=True, text=True)
    out["extractor_now"] = head.stdout.strip()
    return out


def run_stats() -> dict:
    panels = list(iter_panels())
    return {"spectra": len(panels), "images": len({x[0] for x in panels}),
            "stacked": len({x[0] for x in panels if x[2] > 1}),
            "with_peaks": sum(bool(x[3].get("peaks")) for x in panels),
            "peaks": sum(len(x[3].get("peaks") or []) for x in panels),
            "lib1": len([r for r in read_csv(run_path("ids_library1.csv")) if r.get("smiles") or r.get("inchikey14")]),
            "lib2": len([r for r in read_csv(run_path("ids_library2.csv")) if r.get("smiles") or r.get("inchikey14")]),
            "merge": {k: sum(1 for r in merge_sources().values() if r.get("source") == k) for k in ("library1", "library2", "library1_guess", "none")},
            "docked_molecules": len({r["ligand_id"] or r["smiles"] for r in docking()[0].values()})}


# --------------------------------------------------------------------------- pipeline

def new_run(example: bool) -> None:
    run_dir = RUNS / (time.strftime("%Y%m%d-%H%M%S") + ("-example" if example else ""))
    (run_dir / "extracted").mkdir(parents=True, exist_ok=True)
    (run_dir / "run.json").write_text(json.dumps({"images": str(CFG["images"]), "source": CFG["source"]}))
    CFG["run_dir"] = run_dir
    with LOCK:
        RUN.update(state="running", stage=0, log=[], error="", example=example,
                   stages=[{**s, "status": "waiting", "done": 0, "total": 0, "detail": ""} for s in STAGES])


def stage_set(i: int, **kw) -> None:
    with LOCK:
        RUN["stage"] = i
        RUN["stages"][i].update(kw)


def fail(i: int, msg: str) -> None:
    stage_set(i, status="failed", detail=msg)
    with LOCK:
        RUN.update(state="failed", error=msg)


def stream(cmd: list[str]) -> int:
    log("$ " + " ".join(c if len(c) < 80 else c[:77] + "..." for c in cmd[1:]))
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in proc.stdout:
        log(line)
    return proc.wait()


def extract_stage(images: Path, rd: Path) -> bool:
    n = len(image_files(images))
    stage_set(0, status="running", total=n)
    code = stream([sys.executable, "-m", "biohack.extract", "--dir", str(images),
                   "--out", str(rd / "extracted"), "--mgf", str(rd / "spectra.mgf")])
    if code:
        fail(0, f"The image reader stopped with an error (exit {code}). The log has the details.")
        return False
    stage_set(0, status="done", done=n)
    return True


def run_real() -> None:
    rd, py = CFG["run_dir"], sys.executable
    if not shutil.which("tesseract"):
        stage_set(0, status="running")
        return fail(0, "Tesseract isn't installed on this account, and the image reader needs it. "
                       "Install it with brew install tesseract, or try the example.")
    if not extract_stage(CFG["images"], rd):
        return
    panels = run_stats()["spectra"]
    stage_set(1, status="running", total=panels)
    if importlib.util.find_spec("biohack.run_library1") is None:
        stage_set(1, status="skipped", detail="Library 1 isn't on this branch")
    else:
        snippet = ("import biohack.run_library1 as m, biohack.match as mm; from pathlib import Path; "
                   f"mm.LIBRARY_PATH = Path({str(CFG['data'] / 'ms_database' / 'library.mgf')!r}); "
                   f"m.INPUT_DIR = Path({str(rd / 'extracted')!r}); m.OUTPUT_FILE = Path({str(rd / 'ids_library1.csv')!r}); "
                   f"m.CHECKPOINT_FILE = Path({str(rd / 'ids_library1.checkpoint.csv')!r}); m.STATE_FILE = Path({str(rd / 'ids_library1.progress.json')!r}); m.main()")
        if stream([py, "-c", snippet]):
            return fail(1, "Library 1 stopped with an error. The log has the details.")
        stage_set(1, status="done", done=panels)
    stage_set(2, status="running", total=panels)
    if importlib.util.find_spec("biohack.library2") is None:
        stage_set(2, status="skipped", detail="Library 2 isn't on this branch")
    else:
        if stream([py, "-m", "biohack.library2", "--extracted", str(rd / "extracted"),
                   "--candidates", str(CFG["data"] / "candidates" / "candidates.csv"),
                   "--output", str(rd / "ids_library2.csv")]):
            return fail(2, "Library 2 stopped with an error. The log has the details.")
        stage_set(2, status="done", done=panels)
    finish_run(rd)
    with LOCK:
        RUN["state"] = "done"


def finish_run(rd: Path) -> None:
    """The pipeline's merge and ligand map (biohack.__main__ stages 4 and 5), pointed at this run.

    Docking needs Modal, so it is not run from here: binders appear once its results are
    gathered with python -m app.assemble."""
    if not (rd / "ids_library1.csv").exists() and not (rd / "ids_library2.csv").exists():
        return
    from app.synth import PIPELINE_PATHS
    log("Merging: Library 1 above the threshold, else Library 2 (biohack.__main__)")
    if stream([sys.executable, "-c", PIPELINE_PATHS.format(run=str(rd)) + "p.stage_merge(p.DEFAULT_THRESHOLD); p.stage_ligands()"]):
        log("The merge stopped with an error; structures.csv was not written.")


def parse_mgf(path: Path) -> list[dict]:
    if not path.exists():
        return []
    blocks, cur = [], None
    for line in path.read_text().splitlines():
        line = line.strip()
        if line == "BEGIN IONS":
            cur = {"header": {}, "peaks": []}
        elif line == "END IONS" and cur is not None:
            blocks.append(cur)
            cur = None
        elif cur is not None and "=" in line:
            k, v = line.split("=", 1)
            if k == "TITLE":
                cur["id"] = v
            elif k in HEADER_ORDER:
                cur["header"][k] = v
        elif cur is not None and line:
            mz, it = line.split()[:2]
            cur["peaks"].append([float(mz), float(it)])
    return blocks


def run_example() -> None:
    """The organisers' invented example. Real extractor when Tesseract is here, else their own peak lists."""
    rd, images = CFG["run_dir"], EXAMPLE / "example_spectra"
    files = image_files(images)
    if shutil.which("tesseract"):
        if not extract_stage(images, rd):
            return
    else:
        stage_set(0, status="running", total=len(files),
                  detail="Tesseract isn't installed, so this replays the example's own peak lists. No detections to draw.")
        log("Replaying spectra.mgf from the example set (Tesseract not installed)")
        blocks = parse_mgf(EXAMPLE / "spectra.mgf")
        for i, f in enumerate(files, 1):
            time.sleep(0.9)
            panels = []
            for b in blocks:
                if b["id"].rstrip("abc") == f.stem:
                    top = max((p[1] for p in b["peaks"]), default=1) or 1
                    panels.append({"spectrum_id": b["id"], "header": b["header"], "notes": "replayed from the example spectra.mgf",
                                   "peaks": [[p[0], round(p[1] / top, 4)] for p in b["peaks"]], "plot_box_px": None, "peak_px": []})
            (rd / "extracted" / f"{f.stem}.json").write_text(json.dumps({"image": f.name, "panels": panels}))
            log(f"{f.name}: {len(panels)} spectra, {sum(len(p['peaks']) for p in panels)} peaks")
            stage_set(0, done=i)
        stage_set(0, status="done")
    for i in (1, 2):
        stage_set(i, status="skipped", detail="Example run. The example set ships with its answers, so no library search runs.")
    shutil.copy(EXAMPLE / "structures.csv", rd / "answers.csv")
    shutil.copy(EXAMPLE / "targets.csv", rd / "targets.csv")
    with LOCK:
        RUN["state"] = "done"


def start(example: bool) -> bool:
    if RUN["state"] == "running":
        return False
    new_run(example)
    threading.Thread(target=run_example if example else run_real, daemon=True).start()
    return True


def stages_from_files() -> list[dict]:
    """A run opened from disk: rebuild what each stage produced from its files."""
    stats = run_stats()
    have = lambda name: bool(run_path(name) and run_path(name).exists())
    skipped = "Example run. The example set ships with its answers, so no library search ran."
    return [
        {**STAGES[0], "status": "done" if stats["spectra"] else "not run", "done": stats["images"], "total": stats["images"], "detail": ""},
        {**STAGES[1], "status": "skipped" if is_example() else "done" if have("ids_library1.csv") else "not run",
         "done": stats["lib1"], "total": stats["spectra"], "detail": skipped if is_example() else ""},
        {**STAGES[2], "status": "skipped" if is_example() else "done" if have("ids_library2.csv") else "not run",
         "done": stats["lib2"], "total": stats["spectra"], "detail": skipped if is_example() else ""},
    ]


def open_run(run_dir: Path) -> None:
    """Point the app at a finished run, and at the images it read."""
    CFG["run_dir"] = run_dir
    meta = run_meta()
    CFG["data"] = Path(meta["data"]) if meta.get("data") else DEFAULTS["data"]
    CFG["cache"] = Path(meta["cache"]) if meta.get("cache") else DEFAULTS["cache"]
    CFG["images"] = Path(meta["images"]) if meta.get("images") else (
        EXAMPLE / "example_spectra" if run_dir.name.endswith("-example") else project_images())
    with LOCK:
        if RUN["state"] != "running":
            RUN.update(state="idle", stage=-1, stages=[], log=[], error="")


def calibration(p: dict) -> dict | None:
    """m/z per pixel for a panel: least-squares fit of each peak's m/z against its bar's x pixel.
    Times the plot box width, that is the panel's axis range. None without two distinct pixel positions."""
    pts = [(px[0], mz) for (mz, _), px in zip(p.get("peaks") or [], p.get("peak_px") or []) if px]
    xs = {x for x, _ in pts}
    if len(xs) < 2:
        return None
    mx = sum(x for x, _ in pts) / len(pts)
    my = sum(y for _, y in pts) / len(pts)
    sxx = sum((x - mx) ** 2 for x, _ in pts)
    slope = sum((x - mx) * (y - my) for x, y in pts) / sxx
    box = p.get("plot_box_px")
    width = (box[2] - box[0]) if box else None
    lo = my + slope * ((box[0] if box else min(xs)) - mx)
    return {"mz_per_px": abs(slope), "plot_width_px": width, "axis_from": lo,
            "axis_to": lo + slope * width if width else None, "n_points": len(pts)}


def decimals(v: float) -> int:
    t = f"{v:.4f}".rstrip("0")
    return len(t.split(".")[1]) if "." in t else 0


def spectrum_detail(sid: str) -> dict | None:
    found = find_panel(sid)
    if not found:
        return None
    image, k, n, p = found
    cal = calibration(p)
    sources = p.get("peak_source") or []            # "label" or "bar" per peak, when the extractor records it
    peaks = peaks_with_px(p)
    for i, pk in enumerate(peaks):
        src = sources[i] if i < len(sources) else None
        pk["source"] = src
        if src == "label":                          # a printed value is good to half its last digit
            pk["error"] = 0.5 * 10 ** -decimals(pk["mz"])
        elif cal:                                   # a bar position is good to about one pixel
            pk["error"] = cal["mz_per_px"]
        else:
            pk["error"] = None
    row = next((r for r in panel_index() if r["id"] == sid), {})
    return {"id": sid, "image": image, "panel": k, "n_panels": n, "plot_box_px": p.get("plot_box_px"),
            "state": row.get("state"), "why": row.get("why"), "review": row.get("review", "not_reviewed"),
            "peaks": peaks, "calibration": cal, "sources_recorded": bool(sources),
            "header": [{"key": h, "value": (p.get("header") or {}).get(h)} for h in HEADER_ORDER],
            "notes": p.get("notes", ""), "has_image": bool(CFG["images"] and (CFG["images"] / image).exists())}


def run_view() -> dict:
    with LOCK:
        r = json.loads(json.dumps(RUN))
    if r["state"] == "idle" and CFG["run_dir"]:
        saved = run_path("log.txt")
        r.update(state="done", stage=2, stages=stages_from_files(),
                 log=saved.read_text().splitlines()[-300:] if saved.exists() else [])
    if r["stage"] == 0 and r["stages"] and r["state"] == "running" and not r["stages"][0]["detail"]:
        r["stages"][0]["done"] = len(panel_files())
    r["stats"] = run_stats()
    r["example"] = is_example()
    r["synthetic"] = is_synthetic()
    r["run_dir"] = str(CFG["run_dir"] or "")
    return r


# --------------------------------------------------------------------------- HTTP

class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def _send(self, body: bytes, ctype: str, code: int = 200):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, code=200):
        self._send(json.dumps(obj).encode(), "application/json", code)

    def do_GET(self):
        url = urlparse(self.path)
        path, qs = unquote(url.path), parse_qs(url.query)
        arg = lambda k: (qs.get(k) or [None])[0]
        if path in ("/", "/index.html"):
            return self._send((STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
        if path.startswith("/static/"):
            f = (STATIC / path[len("/static/"):]).resolve()
            if STATIC.resolve() in f.parents and f.is_file():
                ctype = {".js": "text/javascript", ".css": "text/css", ".html": "text/html", ".txt": "text/plain", ".woff2": "font/woff2"}.get(f.suffix, "application/octet-stream")
                return self._send(f.read_bytes(), ctype + "; charset=utf-8")
        if path.startswith("/img/"):
            f = (CFG["images"] or Path(".")) / Path(path[5:]).name     # basename only: no path escapes
            if f.suffix.lower() in IMAGE_EXT and f.exists():
                return self._send(f.read_bytes(), "image/png" if f.suffix.lower() == ".png" else "image/jpeg")
            return self._send(b"", "text/plain", 404)
        if path == "/api/state":
            imgs = image_files(CFG["images"])
            last = latest_run()
            return self._json({
                "source": CFG["source"], "n_images": len(imgs),
                "project": {"exists": project_images().is_dir(), "n": len(image_files(project_images()))},
                "example": {"n": len(image_files(EXAMPLE / "example_spectra")),
                            "peaks": [b["peaks"] for b in parse_mgf(EXAMPLE / "spectra.mgf")]},
                "last_run": str(last) if last else "", "tesseract": bool(shutil.which("tesseract")),
                "run_state": RUN["state"], "run_dir": str(CFG["run_dir"] or ""), "runs": list_runs(),
            })
        if path == "/api/run":
            return self._json(run_view())
        if path.startswith("/api/stage/"):
            key = path.rsplit("/", 1)[1]
            view = {"read": view_read, "lib1": view_lib1, "lib2": view_lib2}.get(key)
            if not view:
                return self._json({"error": "unknown stage"}, 404)
            try:
                return self._json({**view(arg("id")), "example": is_example()})
            except Exception as exc:                     # a view must never take the app down
                return self._json({"ids": [], "reason": f"Couldn't build this view: {exc!r}"})
        if path.startswith("/api/spectrum/"):
            d = spectrum_detail(path.rsplit("/", 1)[1])
            return self._json(d) if d else self._json({"error": "not found"}, 404)
        if path == "/api/panels":
            return self._json(panel_index())
        if path.startswith("/api/protein/") and path.endswith(".pdb"):
            text = protein_pdb(Path(path).stem)
            return self._send(text.encode(), "text/plain; charset=utf-8") if text else self._send(b"", "text/plain", 404)
        if path.startswith("/api/pose/") and path.endswith(".sdf"):
            text = pose_sdf(Path(path).stem, arg("id") or "")       # one record: the pose for that pick
            return self._send(text.encode(), "text/plain") if text else self._send(b"", "text/plain", 404)
        if path == "/api/ligand.sdf":
            text = ligand_sdf(arg("smiles") or "")
            return self._send((text.rstrip() + "\n$$$$\n").encode(), "text/plain") if text else self._send(b"", "text/plain", 404)
        if path == "/api/hero":
            return self._json(hero())
        if path == "/api/hero/story":
            return self._json(hero_story(int(arg("i") or 0)))
        if path == "/api/hero.pdb":                  # public PDB entries only, so the hero never shows challenge data
            text = hero_pdb(arg("id") or "3PTB")
            return self._send(text.encode(), "text/plain; charset=utf-8") if text else self._send(b"", "text/plain", 404)
        if path.startswith("/api/protein/"):
            t = path.rsplit("/", 1)[1]
            d = protein(t)
            return self._json({**d, "pose": pose(t, arg("id") or "")} if d else {"error": f"No structure for {t} under {CFG['data']}/proteins/."})
        if path == "/api/ligand3d":
            d = ligand3d(arg("smiles") or "")
            return self._json(d or {"error": "Couldn't build 3D coordinates for that SMILES."})
        if path == "/api/structure.svg":
            svg = structure_svg(arg("smiles") or "")
            return self._send(svg.encode(), "image/svg+xml") if svg else self._send(b"", "text/plain", 404)
        if path == "/api/evidence":
            try:
                return self._json(evidence(arg("target") or "", arg("id") or ""))
            except Exception as exc:
                return self._json({"error": f"Couldn't assemble the evidence: {exc!r}"})
        if path == "/api/results":
            return self._json({"example": is_example(), "synthetic": is_synthetic(), "proteins_from": run_meta().get("proteins"), "run_dir": str(CFG["run_dir"] or ""),
                               "stats": run_stats(), "molecules": molecules(), "binding": binding(),
                               "checks": export_checks(), "accuracy": accuracy(), "evaluation": evaluation()})
        self._send(b"not found", "text/plain", 404)

    def do_POST(self):
        url = urlparse(self.path)
        path, qs = url.path, parse_qs(url.query)
        n = int(self.headers.get("Content-Length") or 0)
        raw = self.rfile.read(n) if n else b""
        if path == "/api/upload":
            batch = re.sub(r"[^0-9A-Za-z_-]", "", qs.get("batch", [""])[0])
            name = Path(qs.get("name", [""])[0]).name
            if not batch or Path(name).suffix.lower() not in IMAGE_EXT:
                return self._json({"ok": False, "skipped": name})
            d = UPLOADS / batch
            d.mkdir(parents=True, exist_ok=True)
            (d / name).write_bytes(raw)
            return self._json({"ok": True})
        body = json.loads(raw or b"{}")
        if path == "/api/source":
            kind = body.get("kind")
            if kind == "project":
                CFG.update(source="project", images=project_images())
            elif kind == "example":
                CFG.update(source="example", images=EXAMPLE / "example_spectra")
            elif kind == "upload":
                CFG.update(source="upload", images=UPLOADS / re.sub(r"[^0-9A-Za-z_-]", "", body.get("batch", "")))
            elif kind == "run":
                run = RUNS / Path(body.get("name", "")).name
                if (run / "extracted").is_dir():
                    open_run(run)
                return self._json({"ok": (run / "extracted").is_dir()})
            elif kind == "last":
                last = latest_run()
                if last:
                    open_run(last)
                return self._json({"ok": bool(last)})
            return self._json({"ok": True, "n_images": len(image_files(CFG["images"]))})
        if path == "/api/review":
            try:
                save_review(str(body["id"]), str(body["status"]), str(body.get("note", "")))
            except (KeyError, ValueError):
                return self._json({"error": f"status must be one of {', '.join(REVIEW_STATES)}"}, 400)
            return self._json({"ok": True})
        if path == "/api/run":
            if not image_files(CFG["images"]):
                return self._json({"ok": False, "error": "No PNG or JPG images in that folder."}, 400)
            return self._json({"ok": start(CFG["source"] == "example")})
        self._send(b"not found", "text/plain", 404)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--data", type=Path, default=CFG["data"], help="the challenge data folder")
    ap.add_argument("--cache", type=Path, default=CFG["cache"], help="Library 1 cache from biohack.match")
    ap.add_argument("--scores", type=Path, default=Path("docs/scores.md"), help="score log from biohack.evaluate")
    ap.add_argument("--run", help="run folder name under outputs/runs to open first")
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args(argv)
    CFG.update(data=a.data, cache=a.cache, scores=a.scores)
    DEFAULTS.update(data=a.data, cache=a.cache)
    # open a run straight away: the newest real one, else the synthetic placeholder
    runs = list_runs()
    pick = next((r for r in runs if r["kind"] == "real"), None) or next((r for r in runs if r["kind"] == "synthetic"), None)
    if a.run:
        pick = next((r for r in runs if r["name"] == a.run), pick)
    if pick:
        open_run(RUNS / pick["name"])
        print(f"Opened {pick['kind']} run {pick['name']}")
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    url = f"http://127.0.0.1:{a.port}/"
    print(f"Spectra running at {url}  (Ctrl+C to stop)")
    if not a.no_browser:
        webbrowser.open(url)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
