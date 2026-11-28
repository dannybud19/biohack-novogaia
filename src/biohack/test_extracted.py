
import json
import sys
from pathlib import Path

sys.path.insert(0, "src")

from biohack.match import load_library, search


# Read one extracted spectrum.
file = Path("outputs/extracted/0009.json")
data = json.loads(file.read_text())

panel = data["panels"][0]
header = panel.get("header", {})

# Read precursor mass.
precursor_text = header.get("PEPMASS")
precursor = float(precursor_text.split()[0]) if precursor_text else None

# Read ion mode.
ionmode = header.get("IONMODE")

# Read peaks.
peaks = panel.get("peaks", [])
mz = [peak[0] for peak in peaks]
intensity = [peak[1] for peak in peaks]

print("Spectrum:", panel.get("spectrum_id"))
print("Precursor:", precursor)
print("Ion mode:", ionmode)
print("Number of peaks:", len(peaks))

# Load library and search.
print("\nLoading reference library...")
library = load_library()

print("Searching...")
hits, candidate_count = search(
    library,
    precursor,
    mz,
    intensity,
    ionmode=ionmode,
    top=5
)

print("\nCandidates compared:", candidate_count)
print("\nRANK | SCORE | MATCHED PEAKS | INCHIKEY | NAME")

for rank, (score, matched_peaks, record) in enumerate(hits, start=1):
    print(
        rank,
        round(score, 4),
        matched_peaks,
        record[3],
        record[4][:65],
        sep=" | "
    )
