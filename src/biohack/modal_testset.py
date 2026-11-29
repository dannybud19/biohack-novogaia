"""Modal workers for the nightly labelled test set (see biohack.nightly_testset).

Two kinds of work, both run with the pipeline's own code so the numbers describe it:

    l1_chunk   Library 1 search (biohack.match.cosine, same windows and ion-mode rule as
               biohack.match.search), scored three ways in one pass over the library:
               full library, minus the source spectrum, minus every spectrum of the molecule.
    l2_group   biohack.library2.run_csv on one group of panels against its own candidate list.

The library cache is uploaded once to a private Modal Volume; nothing here is public.
"""
from __future__ import annotations

import contextlib
import csv
import io
import json
import pickle
import tempfile
import time
from pathlib import Path

import modal

IMAGE = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("numpy==2.5.5", "rdkit==2026.9.2")
    .add_local_python_source("biohack")
)
app = modal.App("biohack-testset", image=IMAGE)
LIB_VOLUME = modal.Volume.from_name("biohack-testset-lib", create_if_missing=True)
LIB_FILE = "/lib/library_fast.pkl"


_LIB = None


def _library():
    global _LIB
    if _LIB is None:
        import numpy as np
        lib = pickle.loads(Path(LIB_FILE).read_bytes())
        precursors = np.fromiter((r[0] for r in lib), dtype=np.float64, count=len(lib))
        _LIB = (lib, precursors)
    return _LIB


def scan(lib, precursors, item, prec_tol=0.02, frag_tol=0.07):
    """One pass of biohack.match.search, keeping the best hit three ways."""
    import numpy as np
    from biohack.match import cosine

    precursor, ionmode = item["precursor"], item["ionmode"]
    source, truth = item["source_index"], item["true_ik"]
    if precursor is None:
        lo, hi = 0, len(lib)
    else:   # identical to match.search: both bounds with side="left"
        lo = int(np.searchsorted(precursors, precursor - prec_tol))
        hi = int(np.searchsorted(precursors, precursor + prec_tol))
    mz, intensity = item["mz"], item["intensity"]
    full, loso = {}, {}
    n = 0
    for idx in range(lo, hi):
        record = lib[idx]
        if ionmode and record[1] and record[1] != ionmode.lower():
            continue
        n += 1
        score, _ = cosine(mz, intensity, record[5], record[6], record[7], tol=frag_tol)
        molecule = record[3] or record[2] or record[4]
        current = full.get(molecule)
        if current is None or score > current:
            full[molecule] = score
        if idx != source:
            current = loso.get(molecule)
            if current is None or score > current:
                loso[molecule] = score

    def best(d, exclude=None):
        # max() keeps the first maximum in insertion order, as the stable sort in search() does
        items = [(k, v) for k, v in d.items() if k != exclude]
        if not items:
            return "", ""
        k, v = max(items, key=lambda kv: kv[1])
        return k, round(float(v), 6)

    full_ik, full_score = best(full)
    loso_ik, loso_score = best(loso)
    lmo_ik, lmo_score = best(full, exclude=truth)
    return {
        "spectrum_id": item["spectrum_id"], "n_compared": n,
        "full_ik": full_ik, "full_score": full_score,
        "loso_ik": loso_ik, "loso_score": loso_score,
        "lmo_ik": lmo_ik, "lmo_score": lmo_score,
    }


def run_l1(items: list[dict]) -> dict:
    started = time.monotonic()
    lib, precursors = _library()
    rows = [scan(lib, precursors, item) for item in items]
    return {"kind": "l1", "rows": rows, "seconds": time.monotonic() - started}


def run_l2(group: dict) -> dict:
    from biohack import library2

    started = time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        candidates = tmp / "candidates.csv"
        with candidates.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["candidate_id", "smiles"])
            writer.writerows(group["candidates"])
        folder = tmp / "extracted"
        folder.mkdir()
        for image in group["images"]:
            (folder / image["image"].replace(".png", ".json")).write_text(json.dumps(image))
        output = tmp / "out.csv"
        log = io.StringIO()
        with contextlib.redirect_stderr(log):
            panels, no_calls = library2.run_csv(candidates, folder, output)
        with output.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        rejected = log.getvalue().count("rejected candidate")
    return {"kind": "l2", "group": group["group"], "rows": rows, "panels": panels,
            "no_calls": no_calls, "rejected": rejected, "seconds": time.monotonic() - started}


def _run_task(task: dict) -> dict:
    return run_l1(task["items"]) if task["kind"] == "l1" else run_l2(task["group"])


# The workspace shares a container cap with other jobs, so the work goes to a few fat
# containers, each running a forked pool that shares one copy of the library.
WORKER_CPU, WORKER_MEM = 16, 32768


@app.function(cpu=WORKER_CPU, memory=WORKER_MEM, timeout=3 * 3600, retries=1,
              volumes={"/lib": LIB_VOLUME})
def fat_worker(tasks: list[dict]) -> dict:
    import multiprocessing

    started = time.monotonic()
    _library()                       # loaded before the fork, shared copy-on-write
    with multiprocessing.get_context("fork").Pool(WORKER_CPU) as pool:
        results = list(pool.imap_unordered(_run_task, tasks, chunksize=1))
    return {"results": results, "wall": time.monotonic() - started, "cpu": WORKER_CPU,
            "mem_gib": WORKER_MEM / 1024}


def upload_library(local_cache: Path) -> None:
    """Put the library cache on the volume once (skipped if already there, same size)."""
    try:
        entries = {e.path.lstrip("/"): e for e in LIB_VOLUME.listdir("/")}
    except Exception:
        entries = {}
    entry = entries.get("library_fast.pkl")
    if entry is not None and getattr(entry, "size", None) == local_cache.stat().st_size:
        return
    with LIB_VOLUME.batch_upload(force=True) as batch:
        batch.put_file(str(local_cache), "/library_fast.pkl")


SOLO_CPU, SOLO_MEM = 1.0, 2048


@app.function(cpu=SOLO_CPU, memory=SOLO_MEM, timeout=3 * 3600, retries=1,
              volumes={"/lib": LIB_VOLUME})
def solo_worker(tasks: list[dict]) -> dict:
    """One very slow search (a dense spectrum with no precursor) in a small container."""
    started = time.monotonic()
    results = [_run_task(task) for task in tasks]
    return {"results": results, "wall": time.monotonic() - started, "cpu": SOLO_CPU,
            "mem_gib": SOLO_MEM / 1024}


@app.function(cpu=WORKER_CPU, memory=WORKER_MEM, timeout=1800, volumes={"/lib": LIB_VOLUME})
def diag(item: dict) -> dict:
    """Timing probe: library load, one scan alone, then 16 copies in the forked pool."""
    import multiprocessing
    import os
    t0 = time.monotonic()
    lib, precursors = _library()
    t1 = time.monotonic()
    scan(lib, precursors, item)
    t2 = time.monotonic()
    with multiprocessing.get_context("fork").Pool(WORKER_CPU) as pool:
        list(pool.imap_unordered(_run_task, [{"kind": "l1", "items": [item]}] * WORKER_CPU))
    t3 = time.monotonic()
    return {"load": t1 - t0, "one_scan": t2 - t1, "pool_16": t3 - t2, "cpus": os.cpu_count(),
            "affinity": len(os.sched_getaffinity(0))}
