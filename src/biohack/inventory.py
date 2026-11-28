"""Quick look at the challenge data. Writes a summary to outputs/inventory.txt."""
from collections import Counter

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Descriptors import ExactMolWt

from biohack.library import LIBRARY_PATH, read_mgf

RDLogger.DisableLog("rdApp.*")


def main() -> None:
    ionmode, adduct, inst, keys = Counter(), Counter(), Counter(), set()
    npeaks, prec = [], []
    for s in read_mgf(LIBRARY_PATH):
        ionmode[s.meta.get("IONMODE")] += 1
        adduct[s.meta.get("ADDUCT")] += 1
        inst[s.meta.get("INSTRUMENT_TYPE")] += 1
        keys.add(s.meta.get("INCHIKEY", "")[:14])
        npeaks.append(len(s.mz))
        if s.precursor_mz:
            prec.append(s.precursor_mz)
    n = len(npeaks)
    lines = [
        f"library spectra: {n}",
        f"unique structures (inchikey14): {len(keys)}",
        f"ionmode: {dict(ionmode)}",
        f"top adducts: {adduct.most_common(8)}",
        f"instruments: {inst.most_common(8)}",
        f"peaks/spectrum: median {pd.Series(npeaks).median():.0f}, max {max(npeaks)}",
        f"precursor m/z: {pd.Series(prec).describe().round(1).to_dict()}",
    ]
    cand = pd.read_csv("data/candidates/candidates.csv")
    mols = [Chem.MolFromSmiles(s) for s in cand.smiles]
    ok = [m for m in mols if m is not None]
    ck = {Chem.MolToInchiKey(m)[:14] for m in ok}
    masses = pd.Series([ExactMolWt(m) for m in ok])
    lines += [
        f"candidates: {len(cand)}, parsed {len(ok)}",
        f"candidate mass: {masses.describe().round(1).to_dict()}",
        f"candidates also in library: {len(ck & keys)}",
    ]
    out = "\n".join(lines)
    print(out)
    open("outputs/inventory.txt", "w").write(out + "\n")


if __name__ == "__main__":
    main()
