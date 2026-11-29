"""Functions the pipeline runs in worker processes.

They live outside biohack/__main__.py on purpose. On macOS, workers are started
fresh and look functions up by module name, and multiprocessing never imports a
package's __main__ in a worker, so a function defined there cannot be found
under `python -m biohack`.
"""
from __future__ import annotations

import contextlib
from pathlib import Path

from biohack import library2


def run_library2_chunk(folder: str) -> tuple[str, int, int]:
    """Run Library 2 on one folder of extracted JSON.

    Writes <folder>.csv and sends the matcher's per-spectrum notes to <folder>.log.
    Returns (CSV path, spectra searched, no-calls).
    """
    folder = Path(folder)
    output = folder.with_suffix(".csv")
    with open(folder.with_suffix(".log"), "w") as log, contextlib.redirect_stderr(log):
        panels, no_calls = library2.run_csv(library2.CANDIDATES_PATH, folder, output)
    return str(output), panels, no_calls
