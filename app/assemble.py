"""Put the team's real outputs into one run folder the app can open, and check them against the contract.

    uv run python -m app.assemble                         # gather from the usual places, then check
    uv run python -m app.assemble --check outputs/runs/<run>   # only check an existing run (synthetic or real)

The synthetic placeholder (python -m app.synth) and a real run share one layout, described in
docs/platform/data_contract.md. Swapping one for the other is choosing which run to open.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

# file: (who makes it, required columns or None for non-CSV, required?)
CONTRACT = {
    "extracted/": ("biohack.extract (Danny)", None, True),
    "spectra.mgf": ("biohack.extract (Danny)", None, False),
    "ids_library1.csv": ("biohack.run_library1 (Milica)", ["spectrum_id", "smiles", "inchikey14", "score", "n_matched_peaks", "runner_up_smiles"], False),
    "ids_library2.csv": ("biohack.library2 (Gerald)", ["spectrum_id", "candidate_id", "smiles", "inchikey14", "score", "n_candidates_in_mass_window"], False),
    "structures.csv": ("biohack.__main__ merge", ["spectrum_id", "smiles", "inchikey14"], False),
    "structures_sources.csv": ("biohack.__main__ merge", ["spectrum_id", "source", "score"], False),
    "docking_handoff/ligand_map.csv": ("biohack.__main__ ligands", ["ligand_id", "spectrum_id", "smiles"], False),
    "docking_handoff/ligands.csv": ("biohack.__main__ ligands", ["ligand_id", "smiles"], False),
    "docking.csv": ("biohack.modal_dock", ["target_id", "spectrum_id", "score"], False),
    "targets.csv": ("biohack.__main__ targets", ["target_id", "spectrum_id", "rank"], False),
    "manual_picks.csv": ("src/biohack/manual_picks.csv", ["target_id", "spectrum_id", "rank"], False),
    "evaluation/binder_handoff_audit.csv": ("biohack.evaluate_submission", ["target_id", "spectrum_id", "status", "reason"], False),
    "poses/": ("biohack.modal_dock", None, False),
}
PANEL_KEYS = {"spectrum_id", "peaks", "header", "plot_box_px", "peak_px", "notes"}
ID_RE = re.compile(r"^\d{4}[a-h]?$")


def check(run: Path) -> list[str]:
    """Problems that would stop the app (or the submission) reading this run. Empty means it fits."""
    problems, ids = [], set()
    ext = run / "extracted"
    files = sorted(ext.glob("*.json")) if ext.is_dir() else []
    if not files:
        problems.append("extracted/: no JSON files")
    for f in files:
        try:
            raw = json.loads(f.read_text())
        except json.JSONDecodeError as e:
            problems.append(f"extracted/{f.name}: not JSON ({e})"); continue
        if "panels" not in raw or "image" not in raw:
            problems.append(f"extracted/{f.name}: needs 'image' and 'panels'"); continue
        for p in raw["panels"]:
            missing = PANEL_KEYS - set(p)
            if missing:
                problems.append(f"extracted/{f.name}: panel missing {sorted(missing)}")
            if p.get("peaks") and p.get("peak_px") and len(p["peaks"]) != len(p["peak_px"]):
                problems.append(f"extracted/{f.name} {p.get('spectrum_id')}: peaks and peak_px differ in length")
            if "peak_source" in p and len(p["peak_source"]) != len(p.get("peaks") or []):
                problems.append(f"extracted/{f.name} {p.get('spectrum_id')}: peak_source and peaks differ in length")
            ids.add(p.get("spectrum_id"))
    bad_ids = [i for i in ids if not ID_RE.match(str(i))]
    if bad_ids:
        problems.append(f"extracted/: {len(bad_ids)} spectrum ids not like 0578 or 0578a, e.g. {bad_ids[:3]}")
    for name, (_, cols, required) in CONTRACT.items():
        if cols is None:
            continue
        path = run / name
        if not path.exists():
            if required:
                problems.append(f"{name}: missing")
            continue
        with path.open(newline="") as fh:
            reader = csv.DictReader(fh)
            missing = [c for c in cols if c not in (reader.fieldnames or [])]
            if missing:
                problems.append(f"{name}: missing columns {missing}")
                continue
            unknown = {r["spectrum_id"] for r in reader if r.get("spectrum_id") and r["spectrum_id"] not in ids
                       and name != "docking_handoff/ligands.csv"}
            if unknown:
                problems.append(f"{name}: {len(unknown)} spectrum ids not in extracted/, e.g. {sorted(unknown)[:3]}")
    t = run / "targets.csv"
    if t.exists():
        per: dict = {}
        for r in csv.DictReader(t.open()):
            per.setdefault(r["target_id"], []).append(r)
        over = [k for k, v in per.items() if len(v) > 3]
        if over:
            problems.append(f"targets.csv: more than three picks for {over}")
    return problems


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", type=Path, help="only check this run folder")
    ap.add_argument("--extracted", type=Path, default=Path("outputs/extracted"))
    ap.add_argument("--mgf", type=Path, default=Path("submission_files/spectra.mgf"))
    ap.add_argument("--ids1", type=Path, default=Path("outputs/ids_library1.csv"))
    ap.add_argument("--ids2", type=Path, default=Path("outputs/ids_library2.csv"))
    ap.add_argument("--structures", type=Path, default=Path("submission_files/structures.csv"))
    ap.add_argument("--sources", type=Path, default=Path("outputs/pipeline/structures_sources.csv"))
    ap.add_argument("--handoff", type=Path, default=Path("outputs/docking_handoff"))
    ap.add_argument("--manual", type=Path, default=Path("src/biohack/manual_picks.csv"))
    ap.add_argument("--evaluation", type=Path, default=Path("outputs/evaluation"))
    ap.add_argument("--targets", type=Path, default=Path("submission_files/targets.csv"))
    ap.add_argument("--docking", type=Path, default=Path("outputs/docking.csv"))
    ap.add_argument("--poses", type=Path, default=Path("submission_files/poses"))
    ap.add_argument("--images", type=Path, default=Path("data/spectra_images"))
    ap.add_argument("--data", type=Path, default=Path("data"))
    a = ap.parse_args(argv)
    if a.check:
        run = a.check
    else:
        run = Path("outputs/runs") / (time.strftime("%Y%m%d-%H%M%S") + "-final")
        run.mkdir(parents=True)
        shutil.copytree(a.extracted, run / "extracted")
        (run / "docking_handoff").mkdir()
        (run / "evaluation").mkdir()
        for src, name in ((a.mgf, "spectra.mgf"), (a.ids1, "ids_library1.csv"), (a.ids2, "ids_library2.csv"),
                          (a.structures, "structures.csv"), (a.sources, "structures_sources.csv"),
                          (a.handoff / "ligand_map.csv", "docking_handoff/ligand_map.csv"),
                          (a.handoff / "ligands.csv", "docking_handoff/ligands.csv"),
                          (a.targets, "targets.csv"), (a.docking, "docking.csv"), (a.manual, "manual_picks.csv"),
                          (a.evaluation / "binder_handoff_audit.csv", "evaluation/binder_handoff_audit.csv")):
            if src.exists() and src.stat().st_size:
                shutil.copy(src, run / name)
                print(f"  {name:18} from {src}")
            else:
                print(f"  {name:18} not found at {src}, left out")
        if a.poses.is_dir() and any(a.poses.glob("*.sdf")):
            shutil.copytree(a.poses, run / "poses", ignore=shutil.ignore_patterns("README*"))
        report = subprocess.run([sys.executable, "-m", "biohack.evaluate_submission", "--extracted", str(run / "extracted"),
                                 "--structures", str(run / "structures.csv"), "--targets", str(run / "targets.csv")],
                                capture_output=True, text=True) if (run / "targets.csv").exists() and (run / "structures.csv").exists() else None
        if report is not None:                # the evaluator's report, so the app can show it
            (run / "evaluation" / "report.txt").write_text(report.stdout + report.stderr)
        (run / "run.json").write_text(json.dumps({"images": str(a.images), "source": "assembled", "data": str(a.data)}, indent=1))
        print(f"assembled {run}")
    problems = check(run)
    print("fits the contract" if not problems else "problems:\n  " + "\n  ".join(problems))


if __name__ == "__main__":
    main()
