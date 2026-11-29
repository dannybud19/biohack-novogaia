# Stand-in protein structures

Used by `python -m app.synth` for the synthetic placeholder run, and by the start page's illustration (3PTB, 1STP, 3HS4, 1HSG, each with its crystal ligand). None of them is a challenge target.

| File | PDB entry | Protein | Pocket used |
|---|---|---|---|
| 1HSG.pdb | [1HSG](https://www.rcsb.org/structure/1HSG) | HIV-1 protease with indinavir | bound ligand MK1 |
| 3PTB.pdb | [3PTB](https://www.rcsb.org/structure/3PTB) | Bovine trypsin with benzamidine | bound ligand BEN |
| 1STP.pdb | [1STP](https://www.rcsb.org/structure/1STP) | Streptavidin with biotin | bound ligand BTN (start page only) |
| 3HS4.pdb | [3HS4](https://www.rcsb.org/structure/3HS4) | Human carbonic anhydrase II with acetazolamide | bound ligand AZM (start page only) |
| 1EMA.pdb | [1EMA](https://www.rcsb.org/structure/1EMA) | Green fluorescent protein | chromophore CRO |
| 2LZM.pdb | [2LZM](https://www.rcsb.org/structure/2LZM) | T4 lysozyme | residues 11, 20, 26 |
| 1UBQ.pdb | [1UBQ](https://www.rcsb.org/structure/1UBQ) | Ubiquitin | residues 8, 44, 70 |

Downloaded unmodified from the RCSB Protein Data Bank, whose data is public domain (CC0 1.0). `app/synth.py` strips waters and ligands and converts selenomethionine to methionine when it builds the synthetic data.
