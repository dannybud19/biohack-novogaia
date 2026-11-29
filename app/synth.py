"""Build a synthetic placeholder run with the same files, columns and units as the real pipeline.

    uv run python -m app.synth                    # 150 images, seed 0
    uv run python -m app.synth --images 400 --seed 3
    uv run python -m app.synth --downstream outputs/runs/<run>   # redo merge, ligands, docking, picks, evaluation

Nothing here touches the challenge data. It writes:

    outputs/synthetic/data/      proteins (public PDB entries), pockets.csv, candidates.csv, library.mgf
    outputs/synthetic/images/    spectrum charts drawn with Pillow
    outputs/synthetic/truth/     what each chart really contains
    outputs/runs/<time>-synthetic/   the run, in exactly the layout the real pipeline produces

Where the team's own code makes a file, this runs that code on the synthetic inputs, so the
format is theirs, not a copy: Library 1 (biohack.run_library1) and Library 2 (biohack.library2)
are run for real, and so are the pipeline's merge, ligand map, pick layering and
evaluation (biohack.__main__, biohack.evaluate_submission). Spectra are built from the fragments biohack.library2 predicts for each
molecule, so the identities hold together end to end. Docking scores and poses are made up
and labelled as such. Swap in real results with `python -m app.assemble`.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).parent
ROOT = Path("outputs/synthetic")
RUNS = Path("outputs/runs")

# Public, well-known molecules (natural products and food compounds; no antibiotics).
MOLECULES = [
    ("caffeine", "Cn1c(=O)c2c(ncn2C)n(C)c1=O"), ("theobromine", "Cn1cnc2c1c(=O)[nH]c(=O)n2C"),
    ("quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"), ("kaempferol", "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12"),
    ("apigenin", "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12"), ("luteolin", "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
    ("naringenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21"), ("resveratrol", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1"),
    ("ferulic acid", "COc1cc(/C=C/C(=O)O)ccc1O"), ("caffeic acid", "O=C(O)/C=C/c1ccc(O)c(O)c1"),
    ("vanillin", "COc1cc(C=O)ccc1O"), ("eugenol", "C=CCc1ccc(O)c(OC)c1"), ("coumarin", "O=c1ccc2ccccc2o1"),
    ("scopoletin", "COc1cc2ccc(=O)oc2cc1O"), ("piperine", "O=C(/C=C/C=C/c1ccc2c(c1)OCO2)N1CCCCC1"),
    ("capsaicin", "COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O"), ("harmine", "COc1ccc2c(c1)[nH]c1c(C)nccc12"),
    ("berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"), ("emodin", "Cc1cc(O)c2c(c1)C(=O)c1cc(O)cc(O)c1C2=O"),
    ("gingerol", "CCCCCC(O)CC(=O)CCc1ccc(O)c(OC)c1"), ("curcumin", "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O"),
    ("chlorogenic acid", "O=C(/C=C/c1ccc(O)c(O)c1)O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O"),
    ("nicotine", "CN1CCC[C@H]1c1cccnc1"), ("tryptamine", "NCCc1c[nH]c2ccccc12"),
]
# public PDB entries, pocket from a bound ligand or from functional residues
PROTEINS = [
    ("target_1", "1HSG", {"ligand": "MK1"}), ("target_2", "3PTB", {"ligand": "BEN"}),
    ("target_3", "1EMA", {"ligand": "CRO"}), ("target_4", "2LZM", {"residues": [11, 20, 26]}),
    ("target_5", "1UBQ", {"residues": [8, 44, 70]}),
]
PROTON = 1.007276466621


def log(msg: str) -> None:
    print(msg, flush=True)


# --------------------------------------------------------------------------- proteins

def prepare_proteins(out: Path) -> dict:
    """Clean the vendored PDB files (selenomethionine to methionine, waters and ligands out) and find pockets."""
    (out / "proteins").mkdir(parents=True, exist_ok=True)
    pockets = {}
    for target, pdb_id, rule in PROTEINS:
        lines = (HERE / "synthetic" / "proteins" / f"{pdb_id}.pdb").read_text().splitlines()
        keep, pts = [], []
        for l in lines:
            rec = l[:6].strip()
            if rec == "HETATM" and l[17:20] == "MSE":
                l = "ATOM  " + l[6:17] + "MET" + l[20:]
                l = l.replace("SE   MSE", " SD  MET").replace("SE  MSE", "SD  MET")
                rec = "ATOM"
            if rec == "HETATM" and rule.get("ligand") == l[17:20].strip():
                pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
            if rec == "ATOM" and rule.get("residues") and int(l[22:26]) in rule["residues"] and l[12:16].strip() == "CA":
                pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
            if rec in ("HEADER", "HELIX", "SHEET", "ATOM", "TER"):
                keep.append(l)
        (out / "proteins" / f"{target}.pdb").write_text("\n".join(keep) + "\nEND\n")
        c = [round(sum(p[k] for p in pts) / len(pts), 3) for k in range(3)]
        pockets[target] = {"centre": c, "size": [20.0, 20.0, 20.0], "pdb": pdb_id}
    with (out / "proteins" / "pockets.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["target_id", "centre_x", "centre_y", "centre_z", "size_x", "size_y", "size_z"])
        for t, p in pockets.items():
            w.writerow([t.replace("target_", ""), *p["centre"], *p["size"]])
    return pockets


# --------------------------------------------------------------------------- molecules and spectra

def molecule_table(rng: random.Random) -> list[dict]:
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcExactMolWt, CalcMolFormula
    from biohack.library2 import ADDUCTS, FRAGMENT_RULE_VERSION, _fragments
    out = []
    for name, smi in MOLECULES:
        mol = Chem.MolFromSmiles(smi)
        can = Chem.MolToSmiles(mol)
        charged = Chem.GetFormalCharge(mol) == 1
        adduct = "[M]+" if charged else ("[M-H]-" if ("C(=O)O" in smi and rng.random() < 0.6) else "[M+H]+")
        mass = CalcExactMolWt(mol)
        precursor = mass + ADDUCTS[adduct][1]
        try:
            frags = sorted({round(f["mz"], 4) for f in _fragments(can, adduct, FRAGMENT_RULE_VERSION)["peaks"]})
        except Exception:
            frags = []
        # common neutral losses fill out spectra the single-cut rule leaves sparse
        sign = 1 if adduct != "[M-H]-" else -1
        for loss in (18.0106, 28.0313, 43.9898, 46.0055, 15.0235):
            if precursor - loss > 50:
                frags.append(round(precursor - loss, 4))
        frags = sorted({f for f in frags if 40 < f < precursor - 1})
        out.append({"name": name, "smiles": can, "formula": CalcMolFormula(mol), "adduct": adduct,
                    "ionmode": "positive" if sign > 0 else "negative", "precursor": round(precursor, 4),
                    "inchikey14": Chem.MolToInchiKey(mol)[:14], "fragments": frags})
    return out


def spectrum_for(m: dict, rng: random.Random, energy: float) -> list[list[float]]:
    """Peaks for one measurement of molecule m: some of its fragments, the precursor, a little noise."""
    frags = m["fragments"][:]
    rng.shuffle(frags)
    k = max(3, min(len(frags), int(4 + energy / 10 + rng.random() * 4)))
    chosen = frags[:k]
    peaks = [[mz, rng.uniform(0.04, 0.9)] for mz in chosen]
    peaks.append([m["precursor"], rng.uniform(0.15, 1.0) * (1.4 - energy / 60)])
    for _ in range(rng.randint(1, 3)):                      # chemical noise
        peaks.append([round(rng.uniform(50, m["precursor"] - 5), 4), rng.uniform(0.01, 0.06)])
    top = max(p[1] for p in peaks)
    base = rng.randrange(len(peaks))
    peaks[base][1] = top
    return sorted([[round(mz, 4), round(it / top, 4)] for mz, it in peaks])


# --------------------------------------------------------------------------- drawing charts

def nice_step(span: float) -> float:
    raw = span / 6
    p = 10 ** math.floor(math.log10(raw))
    return next(s * p for s in (1, 2, 5, 10) if s * p >= raw)


def draw_image(path: Path, panels: list[dict], rng: random.Random) -> list[dict]:
    """One chart, one to three stacked panels. Returns, per panel, the plot box and each bar's top pixel."""
    W, PH = rng.choice([1200, 1400, 1600]), rng.choice([520, 600])
    H = PH * len(panels) + 40
    img = Image.new("RGB", (W, H), "white")
    g = ImageDraw.Draw(img)
    fs = rng.choice([18, 20, 22])
    font, small = ImageFont.load_default(size=fs), ImageFont.load_default(size=fs - 3)
    colour = rng.choice([(0, 0, 0), (25, 45, 120), (20, 110, 40), (60, 60, 60)])
    header_style = rng.choice(["kv", "colon", "inline"])
    drawn = []
    for k, p in enumerate(panels):
        top = 20 + k * PH
        x0, x1, y0, y1 = 110, W - 50, top + 90, top + PH - 70
        mzs = [q[0] for q in p["peaks"]]
        lo, hi = 0.0, max(mzs) * 1.08
        step = nice_step(hi - lo)
        lo = math.floor(min(mzs) * 0.9 / step) * step
        X = lambda mz: x0 + (mz - lo) / (hi - lo) * (x1 - x0)
        g.line([(x0, y1), (x1, y1)], fill="black", width=2)
        g.line([(x0, y0), (x0, y1)], fill="black", width=2)
        m = lo
        while m <= hi:
            x = X(m)
            g.line([(x, y1), (x, y1 + 8)], fill="black", width=2)
            g.text((x, y1 + 12), f"{m:g}", fill="black", font=small, anchor="mt")
            m += step
        for v in (0, 25, 50, 75, 100):
            y = y1 - v / 100 * (y1 - y0)
            g.line([(x0 - 8, y), (x0, y)], fill="black", width=2)
            g.text((x0 - 12, y), str(v), fill="black", font=small, anchor="rm")
        g.text(((x0 + x1) / 2, y1 + 44), "m/z", fill="black", font=font, anchor="mt")
        if len(panels) > 1:
            g.text((x0 - 80, top + 20), "abc"[k], fill="black", font=ImageFont.load_default(size=fs + 8))
        hdr = p["header"]
        text = {"kv": "  ".join(f"{a}={b}" for a, b in hdr.items()),
                "colon": "  ".join(f"{a.title().replace('_', ' ')}: {b}" for a, b in hdr.items()),
                "inline": ", ".join(str(b) for b in hdr.values())}[header_style]
        g.text((x0 + 4, top + 30), text, fill="black", font=small)
        tops, label_idx = [], sorted(range(len(p["peaks"])), key=lambda i: -p["peaks"][i][1])[:5]
        for i, (mz, it) in enumerate(p["peaks"]):
            x, yt = round(X(mz), 1), round(y1 - it * (y1 - y0), 1)
            g.line([(x, y1), (x, yt)], fill=colour, width=2)
            tops.append([x, yt])
            if i in label_idx:
                g.text((x, yt - 6), f"{mz:.4f}", fill="black", font=small, anchor="mb")
        drawn.append({"plot_box_px": [x0, y0, x1, y1], "peak_px": tops, "labelled": label_idx, "mz_per_px": (hi - lo) / (x1 - x0)})
    if path.suffix == ".jpg":
        img.save(path, quality=rng.choice([70, 85, 95]))
    else:
        img.save(path)
    return drawn


def read_back(truth: dict, d: dict, rng: random.Random) -> dict:
    """What a good but imperfect reader returns: labelled peaks exact, bar peaks within a pixel,
    the smallest bars sometimes missed. Same fields as biohack.extract's Panel, plus peak_source."""
    peaks, px, src = [], [], []
    plot_h = d["plot_box_px"][3] - d["plot_box_px"][1]
    for i, (mz, it) in enumerate(truth["peaks"]):
        if it * plot_h < 2 or rng.random() < 0.04:
            continue
        if i in d["labelled"]:
            peaks.append([mz, it]); src.append("label")
        else:
            peaks.append([round(mz + rng.uniform(-0.5, 0.5) * d["mz_per_px"], 4), it]); src.append("bar")
        px.append(d["peak_px"][i])
    top = max((p[1] for p in peaks), default=1) or 1
    return {"spectrum_id": truth["spectrum_id"], "peaks": [[p[0], round(p[1] / top, 4)] for p in peaks],
            "header": truth["header"], "plot_box_px": d["plot_box_px"], "peak_px": px, "notes": "", "peak_source": src}


# --------------------------------------------------------------------------- the run

# --------------------------------------------------------------------------- after the libraries

PIPELINE_PATHS = """
import biohack.__main__ as p
from pathlib import Path
R = Path({run!r})
p.EXTRACTED, p.SPECTRA = R / "extracted", R / "spectra.mgf"
p.LIBRARY1_CSV, p.LIBRARY2_CSV = R / "ids_library1.csv", R / "ids_library2.csv"
p.STRUCTURES, p.SOURCES = R / "structures.csv", R / "structures_sources.csv"
p.LIGANDS, p.LIGAND_MAP = R / "docking_handoff" / "ligands.csv", R / "docking_handoff" / "ligand_map.csv"
"""


def downstream(run: Path, data: Path, rng: random.Random) -> None:
    """Everything after Library 1 and 2, in the files and formats the real pipeline (python -m biohack) writes.

    The merge (stage 4), the ligand map (stage 5), the pick layering (stage 7) and the evaluation
    (stage 8) are the team's own code, pointed at this run. Only docking (stage 6) is made up: Vina
    needs Modal, so scores are random and poses are the molecule placed at the pocket centre.
    """
    import biohack.__main__ as pipeline
    from biohack import dock
    from rdkit import Chem
    from rdkit.Chem import AllChem

    py = sys.executable
    log("merge and ligand map (biohack.__main__ stages 4 and 5)")
    subprocess.run([py, "-c", PIPELINE_PATHS.format(run=str(run)) + "p.stage_merge(p.DEFAULT_THRESHOLD); p.stage_ligands()"],
                   check=True, stdout=subprocess.DEVNULL)

    log("docking scores and poses (made up, in modal_dock's columns)")
    pockets = {int(r["target_id"]): r for r in csv.DictReader((data / "proteins" / "pockets.csv").open())}
    shortlist = dock.build_shortlist(dock.load_structures(run / "structures.csv"))
    rows, picks = [], {}
    for target_id in sorted(pockets):
        c = [float(pockets[target_id][k]) for k in ("centre_x", "centre_y", "centre_z")]
        scored = []
        for cand in shortlist.kept:
            fast = round(rng.uniform(-9.5, -4.0), 2) if rng.random() > 0.01 else None
            scored.append([cand, fast, None])
        scored.sort(key=lambda x: (x[1] is None, x[1] or 0.0))
        for item in scored[:8]:                                  # the best few are re-docked harder, as modal_dock does
            if item[1] is not None:
                item[2] = round(item[1] - rng.uniform(0.0, 1.4), 2)
        best = lambda x: x[2] if x[2] is not None else x[1]
        scored.sort(key=lambda x: (best(x) is None, best(x) or 0.0))
        top = [x for x in scored if best(x) is not None][: dock.MAX_PICKS_PER_TARGET]
        picks[target_id] = [x[0].spectrum_id for x in top]
        blocks = []
        for cand, fast, refined in top:
            mol = Chem.AddHs(Chem.MolFromSmiles(cand.smiles))
            AllChem.EmbedMolecule(mol, randomSeed=7 + target_id); AllChem.MMFFOptimizeMolecule(mol)
            mol = Chem.RemoveHs(mol)
            conf = mol.GetConformer()
            pos = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
            mid = [sum(q[k] for q in pos) / len(pos) for k in range(3)]
            th = rng.uniform(0, 2 * math.pi)
            for i, q in enumerate(pos):
                x, y, z = q.x - mid[0], q.y - mid[1], q.z - mid[2]
                conf.SetAtomPosition(i, (x * math.cos(th) - z * math.sin(th) + c[0], y + c[1], x * math.sin(th) + z * math.cos(th) + c[2]))
            blocks.append(dock.mol_to_sdf_block(mol, {
                "spectrum_id": cand.spectrum_id, "ligand_id": cand.ligand_id, "target_id": target_id,
                "vina_score_kcal_per_mol": f"{best([cand, fast, refined]):.2f}", "exhaustiveness": 32,
                "smiles": cand.smiles, "note": "synthetic placeholder: placed at the pocket centre, not docked"}))
        dock.write_poses_sdf(run / "docking_results" / "poses" / f"target_{target_id}.sdf", blocks)
        rank_of = {x[0].ligand_id: i for i, x in enumerate(top, 1)}
        for cand, fast, refined in scored:
            b, rank = best([cand, fast, refined]), rank_of.get(cand.ligand_id)
            rows.append({"spectrum_id": cand.spectrum_id, "target_id": target_id,
                         "score": "" if b is None else f"{b:.2f}",
                         "pose_file": f"poses/target_{target_id}.sdf" if rank else "",
                         "ligand_id": cand.ligand_id, "smiles": cand.smiles,
                         "molecular_weight": f"{cand.molecular_weight:.1f}", "rank_in_target": rank or "",
                         "fast_score": "" if fast is None else f"{fast:.2f}",
                         "refined_score": "" if refined is None else f"{refined:.2f}",
                         "exhaustiveness": 32 if refined is not None else 8,
                         "all_spectrum_ids": ";".join(cand.spectrum_ids),
                         "error": "" if b is not None else "ligand prep: synthetic failure"})
    dock.write_docking_csv(run / "docking.csv", rows)
    dock.write_targets_csv(run / "docking_results" / "targets.csv", picks)

    # stage 7: one hand pick on top, to show how manual_picks.csv appears, then the targets and poses
    manual_sid = picks[3][-1] if len(picks.get(3, [])) == 3 else None
    manual = {3: {1: manual_sid}} if manual_sid else None
    if manual:
        with (run / "manual_picks.csv").open("w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["target_id", "spectrum_id", "rank", "reason"])
            w.writerow([3, manual_sid, 1, "Synthetic example of a hand pick: moved up from rank 3"])
    dock.write_targets_csv(run / "targets.csv", pipeline.layer_picks(picks, manual))
    if (run / "poses").exists():
        shutil.rmtree(run / "poses")
    shutil.copytree(run / "docking_results" / "poses", run / "poses")

    log("evaluation (biohack.evaluate_submission)")
    (run / "evaluation").mkdir(exist_ok=True)
    report = subprocess.run([py, "-m", "biohack.evaluate_submission", "--extracted", str(run / "extracted"),
                             "--structures", str(run / "structures.csv"), "--targets", str(run / "targets.csv"),
                             "--ligand-map", str(run / "docking_handoff" / "ligand_map.csv"),
                             "--docking-manifest", str(run / "docking_handoff" / "ligands.csv"),
                             "--docking-results", str(run / "docking.csv"),
                             "--handoff-audit", str(run / "evaluation" / "binder_handoff_audit.csv")],
                            capture_output=True, text=True)
    (run / "evaluation" / "report.txt").write_text(report.stdout + report.stderr)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--images", type=int, default=150)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--downstream", type=Path, metavar="RUN", help="only redo the steps after Library 1 and 2 on an existing synthetic run")
    a = ap.parse_args(argv)
    rng = random.Random(a.seed)
    if a.downstream:
        downstream(a.downstream, Path(json.loads((a.downstream / "run.json").read_text())["data"]), rng)
        log(f"done: {a.downstream}")
        return
    t0 = time.time()
    if ROOT.exists():
        shutil.rmtree(ROOT)
    data, images, truth_dir = ROOT / "data", ROOT / "images", ROOT / "truth"
    for d in (data / "candidates", data / "ms_database", images, truth_dir):
        d.mkdir(parents=True, exist_ok=True)
    run = RUNS / (time.strftime("%Y%m%d-%H%M%S") + "-synthetic")
    (run / "extracted").mkdir(parents=True)
    (run / "poses").mkdir()

    log("proteins")
    pockets = prepare_proteins(data)
    log("molecules")
    mols = molecule_table(rng)
    order = mols[:]
    rng.shuffle(order)
    in_library = {m["name"] for m in order[: int(len(order) * 0.6)]}          # Library 1 can name these
    in_candidates = {m["name"] for m in order[: int(len(order) * 0.9)]}       # Library 2 can screen these

    # Library 2 candidates: the molecules plus close variants, so the mass window has work to do
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    cands, seen = [], set()
    for m in mols:
        base = Chem.MolFromSmiles(m["smiles"])
        if m["name"] in in_candidates:
            cands.append(m["smiles"])
        for _ in range(40):
            rw = Chem.RWMol(base)
            spots = [x.GetIdx() for x in rw.GetAtoms() if x.GetSymbol() == "C" and x.GetTotalNumHs() > 0]
            if not spots:
                break
            i = rng.choice(spots)
            j = rw.AddAtom(Chem.Atom(rng.choice([6, 6, 8, 7])))
            rw.AddBond(i, j, Chem.BondType.SINGLE)
            try:
                Chem.SanitizeMol(rw)
                s = Chem.MolToSmiles(rw)
                if s not in seen:
                    seen.add(s); cands.append(s)
            except Exception:
                pass
    with (data / "candidates" / "candidates.csv").open("w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["candidate_id", "smiles"])
        for i, s in enumerate(cands, 1):
            w.writerow([f"SYN{i:04d}", s])

    # Library 1 reference spectra, in the library.mgf layout biohack.library reads
    blocks = []
    for m in mols:
        if m["name"] not in in_library:
            continue
        for energy in (20, 40):
            peaks = spectrum_for(m, rng, energy)
            blocks.append("\n".join(["BEGIN IONS", f"TITLE=SYN-{m['name']}-{energy}", f"PEPMASS={m['precursor']}", "CHARGE=1",
                                     f"IONMODE={m['ionmode']}", f"SMILES={m['smiles']}", f"INCHIKEY={m['inchikey14']}-SYNTHETIC-N",
                                     f"COMPOUND_NAME={m['name']}", f"COLLISION_ENERGY={energy}"] + [f"{p[0]} {p[1] * 1000:.1f}" for p in peaks] + ["END IONS"]))
    (data / "ms_database" / "library.mgf").write_text("\n\n".join(blocks) + "\n")

    log(f"drawing {a.images} charts")
    truth_all, n_panels = {}, 0
    fields = ["PEPMASS", "CHARGE", "IONMODE", "ADDUCT", "COLLISION_ENERGY"]
    for i in range(1, a.images + 1):
        stem = f"{i:04d}"
        k = rng.choices([1, 2, 3], weights=[78, 12, 10])[0]
        panels = []
        for j in range(k):
            m = rng.choice(mols)
            energy = rng.choice([10.0, 20.0, 30.0, 40.0])
            hdr_all = {"PEPMASS": f"{m['precursor']:.4f}", "CHARGE": "1+" if m["ionmode"] == "positive" else "1-",
                       "IONMODE": m["ionmode"], "ADDUCT": m["adduct"], "COLLISION_ENERGY": f"{energy}"}
            printed = {f: v for f, v in hdr_all.items() if f == "PEPMASS" or rng.random() < 0.7}
            if rng.random() < 0.08:
                printed = {}
            panels.append({"spectrum_id": stem + ("abc"[j] if k > 1 else ""), "molecule": m["name"], "peaks": spectrum_for(m, rng, energy), "header": printed})
        path = images / f"{stem}.{'jpg' if rng.random() < 0.15 else 'png'}"
        drawn = draw_image(path, panels, rng)
        out_panels = []
        for p, d in zip(panels, drawn):
            if rng.random() < 0.03:                      # a chart the reader can't read
                out_panels.append({"spectrum_id": p["spectrum_id"], "peaks": [], "header": {}, "plot_box_px": None, "peak_px": [], "notes": "no bars found", "peak_source": []})
            else:
                out_panels.append(read_back(p, d, rng))
            truth_all[p["spectrum_id"]] = {**p, **{k2: d[k2] for k2 in ("plot_box_px", "peak_px")}}
        (run / "extracted" / f"{stem}.json").write_text(json.dumps({"image": path.name, "panels": out_panels}))
        n_panels += len(panels)
    (truth_dir / "truth.json").write_text(json.dumps(truth_all))

    # spectra.mgf exactly as biohack.extract.write_mgf writes it
    from biohack.extract import Extracted, Panel, write_mgf
    items = []
    for f in sorted((run / "extracted").glob("*.json")):
        raw = json.loads(f.read_text())
        items.append(Extracted(raw["image"], [Panel(**{k2: v for k2, v in pp.items() if k2 != "peak_source"}) for pp in raw["panels"]]))
    write_mgf(items, run / "spectra.mgf")

    py = sys.executable
    log("Library 1 (biohack.run_library1 on the synthetic library)")
    snippet = ("import biohack.run_library1 as m, biohack.match as mm; from pathlib import Path; "
               f"mm.LIBRARY_PATH = Path({str(data / 'ms_database' / 'library.mgf')!r}); mm.CACHE = Path({str(ROOT / 'library_fast.pkl')!r}); "
               f"m.INPUT_DIR = Path({str(run / 'extracted')!r}); m.OUTPUT_FILE = Path({str(run / 'ids_library1.csv')!r}); "
               f"m.CHECKPOINT_FILE = Path({str(run / 'ids_library1.checkpoint.csv')!r}); m.STATE_FILE = Path({str(run / 'ids_library1.progress.json')!r}); m.main()")
    subprocess.run([py, "-c", snippet], check=True, stdout=subprocess.DEVNULL)
    log("Library 2 (biohack.library2 on the synthetic candidates)")
    subprocess.run([py, "-m", "biohack.library2", "--extracted", str(run / "extracted"), "--candidates", str(data / "candidates" / "candidates.csv"),
                    "--output", str(run / "ids_library2.csv")], check=True, stdout=subprocess.DEVNULL)

    downstream(run, data, rng)

    (run / "run.json").write_text(json.dumps({"images": str(images), "source": "synthetic", "synthetic": True,
                                               "data": str(data), "cache": str(ROOT / "library_fast.pkl"),
                                               "proteins": {t: p["pdb"] for t, p in pockets.items()}}, indent=1))
    (run / "log.txt").write_text(f"Synthetic placeholder run, seed {a.seed}, {a.images} images, {n_panels} spectra, built in {time.time() - t0:.0f} s\n")
    log(f"done: {run} ({a.images} images, {n_panels} spectra, {time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
