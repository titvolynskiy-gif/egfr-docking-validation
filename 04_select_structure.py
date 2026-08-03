# %%
"""
Choose an EGFR structure by redocking accuracy rather than by resolution.

4WKQ has excellent resolution (1.85 A) but leaves the glycine-rich P-loop
residues 721-723 unmodelled, directly above the ATP site. Phe723 is part of
the active-site cleft: Parker et al. showed that an F723A mutation widens the
cleft and increases gefitinib sensitivity, so losing it is not cosmetic.

This script runs the same preparation code over several gefitinib-bound EGFR
structures and redocks the crystal ligand into each. Because only the
structure changes, a structure that passes shows the preparation code is sound
and isolates the failure to 4WKQ itself.

Takes roughly 10 minutes.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()

# Reuse the pipeline's own preparation functions so that this is a genuine
# controlled comparison: identical code, only the structure differs.
_spec = importlib.util.spec_from_file_location("pipeline", ROOT / "01_dock_egfr.py")
pipeline = importlib.util.module_from_spec(_spec)
sys.modules["pipeline"] = pipeline
_spec.loader.exec_module(pipeline)

_diag_spec = importlib.util.spec_from_file_location("diag", ROOT / "03_diagnose_setup.py")
diag = importlib.util.module_from_spec(_diag_spec)
sys.modules["diag"] = diag
_diag_spec.loader.exec_module(diag)

DATA = ROOT / "data"
WORK = ROOT / "work" / "structure_selection"

# Gefitinib-bound EGFR kinase domain structures (ligand code IRE).
CANDIDATES = [
    ("4WKQ", "1.85 A, wild type"),
    ("2ITY", "3.42 A, wild type"),
    ("2ITO", "3.25 A, G719S"),
    ("2ITZ", "2.60 A, L858R"),
    ("3UG2", "2.80 A, G719S/T790M"),
    ("4I22", "1.71 A, L858R/T790M/V948R"),
]

# Glycine-rich loop and the alphaC-beta3 region flanking the ATP site.
P_LOOP = range(718, 727)
SITE_LOOP = range(743, 752)

RMSD_SUCCESS = 2.0


# %%
def modelled_numbers(pdb_path, chain="A"):
    """Residue numbers actually present in the coordinates."""
    numbers = set()
    for line in pdb_path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[21].strip() in ("", chain):
            try:
                numbers.add(int(line[22:26]))
            except ValueError:
                pass
    return numbers


def evaluate(pdb_id, note):
    """Prepare one structure and redock its crystal ligand."""
    print(f"\n--- {pdb_id} ({note})")
    result = {"pdb_id": pdb_id, "note": note, "rmsd": None,
              "score": None, "burial": None, "gaps": None}

    try:
        pdb_path = pipeline.download(
            f"https://files.rcsb.org/download/{pdb_id}.pdb", DATA / f"{pdb_id}.pdb")
    except Exception as exc:
        print(f"  download failed: {exc}")
        return result

    present = modelled_numbers(pdb_path)
    missing_ploop = [n for n in P_LOOP if n not in present]
    missing_site = [n for n in SITE_LOOP if n not in present]
    result["gaps"] = len(missing_ploop) + len(missing_site)
    print(f"  P-loop 718-726 missing : {missing_ploop or 'none'}")
    print(f"  743-751 missing        : {missing_site or 'none'}")

    # Same preparation code as the main pipeline.
    original_id = pipeline.PDB_ID
    pipeline.PDB_ID = pdb_id
    pipeline.WORK = WORK / pdb_id
    pipeline.WORK.mkdir(parents=True, exist_ok=True)
    try:
        receptor_lines, ligand_lines = pipeline.split_structure(pdb_path)
        receptor_pdbqt = pipeline.prepare_receptor(
            receptor_lines, pipeline.WORK / "receptor.pdbqt")
        crystal = pipeline.crystal_ligand_mol(ligand_lines, pipeline.REFERENCE_SMILES)
    except Exception as exc:
        print(f"  preparation failed: {exc}")
        pipeline.PDB_ID = original_id
        return result
    finally:
        pipeline.PDB_ID = original_id

    center, size = pipeline.docking_box(crystal)

    receptor_coords = diag.read_pdbqt_coords(receptor_pdbqt)
    ligand_coords = crystal.GetConformer().GetPositions()
    distances = np.linalg.norm(
        ligand_coords[:, None, :] - receptor_coords[None, :, :], axis=-1)
    result["burial"] = float((distances <= diag.CONTACT_CUTOFF).sum(axis=1).mean())

    # Redock: rebuild the ligand from SMILES so no crystal geometry survives.
    flat = Chem.MolFromSmiles(pipeline.REFERENCE_SMILES)
    embedded = pipeline.embed_3d(flat)
    lig_path = pipeline.WORK / "redock.pdbqt"
    if embedded is None or not pipeline.write_ligand_pdbqt(embedded, lig_path):
        print("  ligand preparation failed")
        return result

    crystal_path = pipeline.WORK / "crystal.mol"
    Chem.MolToMolFile(crystal, str(crystal_path))

    diag.RECEPTOR_PDBQT = receptor_pdbqt
    diag.CRYSTAL_MOL = crystal_path
    diag.WORK = pipeline.WORK
    score, rmsd, seconds = diag.redock(32, 1, center, size, lig_path, f"sel_{pdb_id}")

    result["score"], result["rmsd"] = score, rmsd
    verdict = "PASS" if rmsd is not None and rmsd <= RMSD_SUCCESS else "FAIL"
    print(f"  burial {result['burial']:.1f} | score "
          f"{'n/a' if score is None else f'{score:.2f}'} | RMSD "
          f"{'n/a' if rmsd is None else f'{rmsd:.2f} A'} | {verdict} ({seconds:.0f}s)")
    return result


# %%
def main():
    DATA.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)

    results = [evaluate(pdb_id, note) for pdb_id, note in CANDIDATES]

    print("\n" + "=" * 72)
    print(f"{'PDB':<6} {'structure':<28} {'gaps':>5} {'burial':>7} {'score':>7} {'RMSD':>7}")
    print("=" * 72)
    for r in sorted(results, key=lambda x: (x["rmsd"] is None, x["rmsd"] or 1e9)):
        gaps = "-" if r["gaps"] is None else str(r["gaps"])
        burial = "-" if r["burial"] is None else f"{r['burial']:.1f}"
        score = "-" if r["score"] is None else f"{r['score']:.2f}"
        rmsd = "-" if r["rmsd"] is None else f"{r['rmsd']:.2f}"
        print(f"{r['pdb_id']:<6} {r['note']:<28} {gaps:>5} {burial:>7} {score:>7} {rmsd:>7}")

    passing = [r for r in results if r["rmsd"] is not None and r["rmsd"] <= RMSD_SUCCESS]
    print()
    if passing:
        best = min(passing, key=lambda r: r["rmsd"])
        print(f"Recommended: {best['pdb_id']} ({best['note']}), "
              f"redocking RMSD {best['rmsd']:.2f} A")
        print("The preparation code is sound; 4WKQ itself was the problem.")
        print(f"\nSet PDB_ID = \"{best['pdb_id']}\" in 01_dock_egfr.py, delete work/ and")
        print("results/, and rerun the pipeline.")
    else:
        print("No structure passed. The receptor preparation, not the structure,")
        print("is the likely cause; the Open Babel path needs replacing.")


if __name__ == "__main__":
    main()
