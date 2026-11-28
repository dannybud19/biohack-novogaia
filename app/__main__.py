"""Spectra: turn pictures of spectra into molecules. A local UI over the team pipeline.

    uv run python -m biohack.app                 # open the app
    uv run python -m biohack.app --port 8765 --no-browser

Flow: add images -> read images -> match Library 1 -> match Library 2 -> results.
Each run writes to outputs/runs/<time>/ (gitignored). Standard library only;
binds to 127.0.0.1, so nothing leaves the machine.

"Try the example" replays the organisers' invented example set
(submission_files/example_submission_files), which is safe to show in the video.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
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
STATUSES = ("not_reviewed", "confirmed", "look_again", "rejected")
TITLE_RE = re.compile(r"^\d{4}[a-c]?$")
EXAMPLE = Path("submission_files/example_submission_files")
PROJECT_IMAGES = Path("data/spectra_images")
RUNS = Path("outputs/runs")
UPLOADS = Path("outputs/uploads")

CFG = {
    "source": "none",                 # project | example | upload | path
    "images": None,                   # Path
    "run_dir": None,                  # Path of the run being shown
    "submission": Path("submission_files"),
    "review": Path("outputs/review"),
}
STAGES = [
    {"key": "read", "name": "Reading images", "unit": "images"},
    {"key": "lib1", "name": "Matching Library 1", "unit": "spectra"},
    {"key": "lib2", "name": "Matching Library 2", "unit": "spectra"},
]
RUN = {"state": "idle", "stage": -1, "stages": [], "log": [], "error": "", "demo": False, "started": 0.0}
LOCK = threading.Lock()


# --------------------------------------------------------------------------- small helpers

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


def log(line: str) -> None:
    with LOCK:
        RUN["log"].append(line.rstrip())
        RUN["log"] = RUN["log"][-300:]


def latest_run() -> Path | None:
    runs = sorted(p for p in RUNS.glob("*") if (p / "extracted").is_dir()) if RUNS.is_dir() else []
    return runs[-1] if runs else None


# --------------------------------------------------------------------------- reading outputs

def confidence(panel: dict) -> tuple[str, str]:
    """Heuristic until the extractor exports its own score."""
    peaks, notes = panel.get("peaks") or [], panel.get("notes") or ""
    if not peaks:
        return "low", notes or "no peaks found"
    if notes.startswith("failed"):
        return "low", notes
    if len(peaks) < 3:
        return "low", f"only {len(peaks)} peaks"
    if "borrowed" in notes:
        return "medium", notes
    if not panel.get("header"):
        return "medium", "no header read"
    return "high", notes


def load_reviews() -> dict[str, dict]:
    return {r["spectrum_id"]: r for r in read_csv(CFG["review"] / "flags.csv")}


def load_panels() -> list[dict]:
    d = run_path("extracted")
    out = []
    if not d or not d.is_dir():
        return out
    reviews = load_reviews()
    for f in sorted(d.glob("*.json"), key=lambda p: p.stat().st_mtime):
        try:
            raw = json.loads(f.read_text())
        except (OSError, json.JSONDecodeError):
            continue
        panels = raw.get("panels", [])
        for k, p in enumerate(panels):
            conf, why = confidence(p)
            sid = p.get("spectrum_id") or f.stem
            out.append({"id": sid, "image": raw.get("image") or f.stem, "panel": k, "n_panels": len(panels),
                        "n_peaks": len(p.get("peaks") or []), "n_header": len(p.get("header") or {}),
                        "confidence": conf, "why": why, "review": reviews.get(sid, {}).get("status", "not_reviewed")})
    return out


def load_panel(sid: str) -> dict | None:
    d = run_path("extracted")
    if not d:
        return None
    for stem in (sid, sid[:-1]):
        f = d / f"{stem}.json"
        if not f.exists():
            continue
        raw = json.loads(f.read_text())
        panels = raw.get("panels", [])
        for k, p in enumerate(panels):
            if p.get("spectrum_id") != sid:
                continue
            conf, why = confidence(p)
            px = p.get("peak_px") or []
            peaks = sorted(((pk, px[i] if i < len(px) else None) for i, pk in enumerate(p.get("peaks") or [])),
                           key=lambda t: -t[0][1])
            return {"id": sid, "image": raw.get("image") or f"{stem}.png", "panel": k, "n_panels": len(panels),
                    "peaks": [{"mz": a[0], "int": a[1], "px": b} for a, b in peaks],
                    "header": [{"key": key, "value": (p.get("header") or {}).get(key)} for key in HEADER_ORDER],
                    "plot_box_px": p.get("plot_box_px"), "notes": p.get("notes", ""),
                    "confidence": conf, "why": why, "review": load_reviews().get(sid, {}),
                    "molecules": [c for r in molecules() if r["id"] == sid for c in r["candidates"]]}
    return None


def save_review(sid: str, status: str, note: str) -> None:
    if status not in STATUSES:
        raise ValueError(status)
    rows = load_reviews()
    rows[sid] = {"spectrum_id": sid, "status": status, "note": note.replace("\n", " ")[:300],
                 "time": time.strftime("%Y-%m-%d %H:%M")}
    CFG["review"].mkdir(parents=True, exist_ok=True)
    with (CFG["review"] / "flags.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["spectrum_id", "status", "note", "time"])
        w.writeheader()
        w.writerows(sorted(rows.values(), key=lambda r: r["spectrum_id"]))


_formula_cache: dict[str, str] = {}


def formula(smiles: str) -> str:
    if not smiles:
        return ""
    if smiles not in _formula_cache:
        try:
            from rdkit import Chem, RDLogger
            from rdkit.Chem.rdMolDescriptors import CalcMolFormula
            RDLogger.DisableLog("rdApp.*")
            m = Chem.MolFromSmiles(smiles)
            _formula_cache[smiles] = CalcMolFormula(m) if m else ""
        except ImportError:
            _formula_cache[smiles] = ""
    return _formula_cache[smiles]


def molecules() -> list[dict]:
    groups: dict[str, list] = {}
    for lib, name in (("Library 1", "ids_library1.csv"), ("Library 2", "ids_library2.csv")):
        for r in read_csv(run_path(name)):
            if not (r.get("smiles") or r.get("inchikey14")):
                continue
            try:
                score = float(r["score"]) if r.get("score") not in (None, "") else None
            except ValueError:
                score = None
            groups.setdefault(r["spectrum_id"], []).append({
                "library": lib, "smiles": r.get("smiles", ""), "inchikey14": r.get("inchikey14", ""),
                "score": score, "formula": formula(r.get("smiles", "")),
                "detail": (f"{r['n_matched_peaks']} matched peaks" if r.get("n_matched_peaks")
                           else f"{r['n_candidates_in_mass_window']} in mass window"
                           if r.get("n_candidates_in_mass_window") else ""),
            })
    rows = []
    for sid, cands in groups.items():
        cands.sort(key=lambda c: -(c["score"] or 0))
        rows.append({"id": sid, "candidates": cands, "best": cands[0]["score"]})
    rows.sort(key=lambda r: (-(r["best"] or 0), r["id"]))
    return rows


def binding() -> dict:
    src = run_path("targets.csv")
    if not (src and src.exists()):
        src = CFG["submission"] / "targets.csv"
    targets = {f"target_{n}": [] for n in range(1, 6)}
    for r in read_csv(src):
        t = str(r.get("target_id", ""))
        t = t if t.startswith("target_") else f"target_{t}"
        targets.setdefault(t, []).append({"spectrum_id": r.get("spectrum_id", ""), "rank": r.get("rank", "")})
    for v in targets.values():
        v.sort(key=lambda r: str(r["rank"]))
    return {"source": str(src), "targets": [{"id": k, "picks": v} for k, v in targets.items()]}


def export_checks() -> list[dict]:
    sub, checks = CFG["submission"], []

    def add(name, ok, detail):
        checks.append({"name": name, "ok": ok, "detail": detail})

    mgf = sub / "spectra.mgf"
    if mgf.exists():
        titles = [l[6:].strip() for l in mgf.read_text().splitlines() if l.startswith("TITLE=")]
        bad = [t for t in titles if not TITLE_RE.match(t)]
        add("spectra.mgf", bool(titles) and not bad,
            f"{len(titles)} spectra" + (f", {len(bad)} titles not like 0578 / 0578a" if bad else ""))
    else:
        add("spectra.mgf", False, "missing")
    s = read_csv(sub / "structures.csv")
    add("structures.csv", bool(s), f"{len(s)} rows, {sum(bool(r.get('smiles')) for r in s)} with SMILES" if s else "no rows yet")
    t = read_csv(sub / "targets.csv")
    per: dict = {}
    for r in t:
        per.setdefault(r.get("target_id"), []).append(r)
    over = [k for k, v in per.items() if len(v) > 3]
    add("targets.csv", bool(t) and not over, f"{len(per)} proteins, {len(t)} picks" + (f"; >3 for {', '.join(over)}" if over else "") if t else "no picks yet")
    return checks


# --------------------------------------------------------------------------- pipeline

def new_run(demo: bool) -> None:
    run_dir = RUNS / (time.strftime("%Y%m%d-%H%M%S") + ("-example" if demo else ""))
    (run_dir / "extracted").mkdir(parents=True, exist_ok=True)
    CFG["run_dir"] = run_dir
    with LOCK:
        RUN.update(state="running", stage=0, log=[], error="", demo=demo, started=time.time(),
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


def run_real() -> None:
    py, rd, images = sys.executable, CFG["run_dir"], CFG["images"]
    n = len(image_files(images))
    # 1. read images
    stage_set(0, status="running", total=n)
    if not shutil.which("tesseract"):
        return fail(0, "Tesseract isn't installed on this account, and the image reader needs it. "
                       "Install it with `brew install tesseract`, or try the example.")
    code = stream([py, "-m", "biohack.extract", "--dir", str(images), "--out", str(rd / "extracted"),
                   "--mgf", str(rd / "spectra.mgf")])
    if code:
        return fail(0, f"The image reader stopped with an error (exit {code}). See the process log.")
    stage_set(0, status="done", done=n)
    # 2. Library 1
    panels = len(load_panels())
    stage_set(1, status="running", total=panels)
    if importlib.util.find_spec("biohack.run_library1") is None:
        stage_set(1, status="skipped", detail="Library 1 isn't merged into this branch yet")
    else:
        snippet = ("import biohack.run_library1 as m; from pathlib import Path; "
                   f"m.INPUT_DIR = Path({str(rd / 'extracted')!r}); m.OUTPUT_FILE = Path({str(rd / 'ids_library1.csv')!r}); m.main()")
        code = stream([py, "-c", snippet])
        if code:
            return fail(1, f"Library 1 stopped with an error (exit {code}). See the process log.")
        stage_set(1, status="done", done=panels)
    # 3. Library 2
    stage_set(2, status="running", total=panels)
    if importlib.util.find_spec("biohack.library2") is None:
        stage_set(2, status="skipped", detail="Library 2 isn't on this branch")
    else:
        code = stream([py, "-m", "biohack.library2", "--extracted", str(rd / "extracted"),
                       "--output", str(rd / "ids_library2.csv")])
        if code:
            return fail(2, f"Library 2 stopped with an error (exit {code}). See the process log.")
        stage_set(2, status="done", done=panels)
    with LOCK:
        RUN["state"] = "done"


def parse_mgf(path: Path) -> list[dict]:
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
    """Replay the organisers' invented example through the same screens."""
    rd, images = CFG["run_dir"], EXAMPLE / "example_spectra"
    files = image_files(images)
    blocks = parse_mgf(EXAMPLE / "spectra.mgf")
    stage_set(0, status="running", total=len(files))
    log("Example replay: reading the invented example spectra")
    for i, f in enumerate(files, 1):
        time.sleep(0.9)
        panels = []
        for b in blocks:
            if b["id"].rstrip("abc") == f.stem:
                top = max((p[1] for p in b["peaks"]), default=1) or 1
                panels.append({"spectrum_id": b["id"], "header": b["header"], "notes": "",
                               "peaks": [[p[0], round(p[1] / top, 4)] for p in b["peaks"]],
                               "plot_box_px": None, "peak_px": []})
        (rd / "extracted" / f"{f.stem}.json").write_text(json.dumps({"image": f.name, "panels": panels}))
        log(f"{f.name}: {len(panels)} spectra, {sum(len(p['peaks']) for p in panels)} peaks")
        stage_set(0, done=i)
    stage_set(0, status="done")
    answers = [r for r in read_csv(EXAMPLE / "structures.csv") if r.get("smiles")]
    cols = ["spectrum_id", "smiles", "inchikey14", "score"]
    for stage, name, rows in ((1, "ids_library1.csv", answers[0::2]), (2, "ids_library2.csv", answers[1::2])):
        stage_set(stage, status="running", total=len(rows))
        for i in range(1, len(rows) + 1):
            time.sleep(0.8)
            with (rd / name).open("w", newline="") as fh:          # rewrite so counts update live
                w = csv.DictWriter(fh, fieldnames=cols)
                w.writeheader()
                w.writerows({**{c: r.get(c, "") for c in cols}, "score": ""} for r in rows[:i])
            log(f"{STAGES[stage]['name']}: {rows[i - 1]['spectrum_id']} matched (example answer)")
            stage_set(stage, done=i)
        stage_set(stage, status="done")
    shutil.copy(EXAMPLE / "targets.csv", rd / "targets.csv")
    with LOCK:
        RUN["state"] = "done"


def start(demo: bool) -> bool:
    if RUN["state"] == "running":
        return False
    new_run(demo)
    threading.Thread(target=run_example if demo else run_real, daemon=True).start()
    return True


def run_view() -> dict:
    with LOCK:
        r = json.loads(json.dumps(RUN))
    if r["stage"] == 0 and r["stages"] and not r["demo"]:      # live count of images read so far
        d = run_path("extracted")
        if d and d.is_dir():
            r["stages"][0]["done"] = sum(1 for _ in d.glob("*.json"))
    panels = load_panels()
    r["stats"] = {
        "spectra": len(panels),
        "images": len({p["image"] for p in panels}),
        "stacked": len({p["image"] for p in panels if p["n_panels"] > 1}),
        "peaks": sum(p["n_peaks"] for p in panels),
        "confidence": {c: sum(p["confidence"] == c for p in panels) for c in ("high", "medium", "low")},
        "recent": [p["image"] for p in panels[-8:]][::-1],
        "lib1": len(read_csv(run_path("ids_library1.csv"))),
        "lib2": len(read_csv(run_path("ids_library2.csv"))),
    }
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
        path = unquote(url.path)
        if path in ("/", "/index.html"):
            return self._send((STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
        if path.startswith("/static/"):
            f = (STATIC / path[len("/static/"):]).resolve()
            if f.parent == STATIC.resolve() and f.exists():
                ctype = {".js": "text/javascript", ".css": "text/css"}.get(f.suffix, "application/octet-stream")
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
                "source": CFG["source"], "images_dir": str(CFG["images"] or ""), "n_images": len(imgs),
                "n_jpg": sum(f.suffix.lower() != ".png" for f in imgs),
                "project": {"exists": PROJECT_IMAGES.is_dir(), "n": len(image_files(PROJECT_IMAGES))},
                "example": {"n": len(image_files(EXAMPLE / "example_spectra"))},
                "last_run": str(last) if last else "", "tesseract": bool(shutil.which("tesseract")),
                "run_state": RUN["state"],
            })
        if path == "/api/run":
            return self._json(run_view())
        if path == "/api/results":
            return self._json({"demo": RUN["demo"] or (CFG["run_dir"] and CFG["run_dir"].name.endswith("-example")),
                               "run_dir": str(CFG["run_dir"] or ""), "stats": run_view()["stats"],
                               "spectra": load_panels(), "molecules": molecules(), "binding": binding(),
                               "checks": export_checks()})
        if path.startswith("/api/spectrum/"):
            p = load_panel(path.rsplit("/", 1)[1])
            return self._json(p) if p else self._json({"error": "not found"}, 404)
        self._send(b"not found", "text/plain", 404)

    def do_POST(self):
        url = urlparse(self.path)
        path, qs = url.path, parse_qs(url.query)
        n = int(self.headers.get("Content-Length") or 0)
        raw = self.rfile.read(n) if n else b""
        if path == "/api/upload":
            # one image per request, into outputs/uploads/<batch>/ (gitignored)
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
                CFG.update(source="project", images=PROJECT_IMAGES)
            elif kind == "example":
                CFG.update(source="example", images=EXAMPLE / "example_spectra")
            elif kind == "upload":
                CFG.update(source="upload", images=UPLOADS / re.sub(r"[^0-9A-Za-z_-]", "", body.get("batch", "")))
            elif kind == "path":
                CFG.update(source="path", images=Path(body.get("path", "")).expanduser())
            elif kind == "last":
                last = latest_run()
                if last:
                    CFG["run_dir"] = last
                    if last.name.endswith("-example"):
                        CFG["images"] = EXAMPLE / "example_spectra"
                return self._json({"ok": bool(last)})
            return self._json({"ok": True, "n_images": len(image_files(CFG["images"]))})
        if path == "/api/run":
            if not image_files(CFG["images"]):
                return self._json({"ok": False, "error": "No images in that folder."}, 400)
            return self._json({"ok": start(CFG["source"] == "example")})
        if path == "/api/review":
            try:
                save_review(str(body["id"]), str(body["status"]), str(body.get("note", "")))
            except (KeyError, ValueError):
                return self._json({"error": f"status must be one of {', '.join(STATUSES)}"}, 400)
            return self._json({"ok": True})
        self._send(b"not found", "text/plain", 404)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args(argv)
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
