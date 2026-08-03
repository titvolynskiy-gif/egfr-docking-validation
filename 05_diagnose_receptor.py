# %%
"""
Decide whether docking fails because the search misses the native pose or
because the scoring function does not recognise it.

The test scores the crystallographic pose directly:

  --score_only   what does the receptor think of the true answer?
  --local_only   is the true answer even a local minimum?

Interpretation:

  native score much better than the docked best -> the search missed it
     (box too large, exhaustiveness too low)
  native score no better than the docked best   -> the receptor is wrong
     (atom typing, protonation, missing side chains)
  native pose drifts far under local minimisation -> the receptor is wrong

Also prints the receptor atom-type histogram, since a receptor without OA/HD
types cannot form hydrogen bonds at all and will not recognise the hinge
contact that anchors quinazoline inhibitors to Met793.

Takes under a minute.
"""

import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
DATA = ROOT / "data"
WORK = ROOT / "work"
OUT = ROOT / "results"

RECEPTOR_PDBQT = WORK / "receptor.pdbqt"
CRYSTAL_MOL = OUT / "crystal_ligand.mol"
VINA_BIN = DATA / "vina"

# Atom types a correctly prepared AutoDock receptor must contain.
# Reference histogram from a receptor that redocks its ligand at 0.65 A RMSD:
# C 1217, HD 509, OA 414, N 331, A 218, NA 31, S 18.
REQUIRED_TYPES = {"OA", "HD", "A", "N"}

SCORE_RE = re.compile(r"(?:Estimated Free Energy of Binding|Affinity)\s*[:=]?\s*(-?\d+\.?\d*)")
MODE_RE = re.compile(r"^\s+1\s+(-?\d+\.?\d*)", re.M)


# %%
def receptor_atom_types(path):
    """Histogram of AutoDock atom types in a receptor PDBQT."""
    types = Counter()
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            types[line[77:79].strip()] += 1
    return types


def report_atom_types(path):
    types = receptor_atom_types(path)
    print("receptor atom types:")
    for name, count in types.most_common():
        print(f"  {name:>3}: {count}")

    missing = REQUIRED_TYPES - set(types)
    if missing:
        print(f"\n  MISSING TYPES: {sorted(missing)}")
        print("  Without OA and HD the scoring function cannot form hydrogen")
        print("  bonds, so the hinge contact that anchors quinazolines is invisible.")
        return False
    print("\n  all hydrogen-bonding types present")
    return True


# %%
def crystal_pose_pdbqt(crystal, out_path):
    """Write the crystallographic pose to PDBQT, keeping its coordinates."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol = Chem.AddHs(crystal, addCoords=True)
    setups = MoleculePreparation().prepare(mol)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"could not write crystal pose: {err}")
    out_path.write_text(pdbqt)
    return out_path


def run_vina(extra_args, ligand, out_path=None):
    """Run Vina and return (stdout, best score)."""
    cmd = [str(VINA_BIN), "--receptor", str(RECEPTOR_PDBQT), "--ligand", str(ligand)]
    cmd += extra_args
    if out_path is not None:
        cmd += ["--out", str(out_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    text = proc.stdout
    match = SCORE_RE.search(text) or MODE_RE.search(text)
    return text, (float(match.group(1)) if match else None)


def pose_from_pdbqt(path):
    from meeko import PDBQTMolecule, RDKitMolCreate

    docked = RDKitMolCreate.from_pdbqt_mol(
        PDBQTMolecule.from_file(str(path), skip_typing=True))[0]
    pose = Chem.Mol(docked)
    pose.RemoveAllConformers()
    pose.AddConformer(docked.GetConformer(0), assignId=True)
    return Chem.RemoveHs(pose)


# %%
def main():
    for path in (RECEPTOR_PDBQT, CRYSTAL_MOL, VINA_BIN):
        if not path.exists():
            print(f"missing: {path}")
            return

    print("=" * 64)
    print("1. receptor atom typing")
    print("=" * 64)
    types_ok = report_atom_types(RECEPTOR_PDBQT)

    crystal = Chem.MolFromMolFile(str(CRYSTAL_MOL), removeHs=False)
    crystal_heavy = Chem.RemoveHs(crystal)
    coords = crystal_heavy.GetConformer().GetPositions()
    center = coords.mean(axis=0)
    extent = coords.max(axis=0) - coords.min(axis=0)
    size = np.maximum(extent + 10.0, 22.5)
    box = [
        "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.1f}", "--size_y", f"{size[1]:.1f}",
        "--size_z", f"{size[2]:.1f}",
    ]

    native = crystal_pose_pdbqt(crystal, WORK / "native_pose.pdbqt")

    print("\n" + "=" * 64)
    print("2. score of the crystallographic pose")
    print("=" * 64)
    _, native_score = run_vina(["--score_only"] + box, native)
    print(f"  native pose score      : "
          f"{'n/a' if native_score is None else f'{native_score:.2f} kcal/mol'}")

    _, local_score = run_vina(
        ["--local_only"] + box, native, WORK / "native_local.pdbqt")
    drift = None
    if (WORK / "native_local.pdbqt").exists():
        try:
            drift = rdMolAlign.CalcRMS(
                pose_from_pdbqt(WORK / "native_local.pdbqt"), crystal_heavy)
        except RuntimeError:
            drift = float("nan")
    print(f"  after local minimisation: "
          f"{'n/a' if local_score is None else f'{local_score:.2f} kcal/mol'}, "
          f"drift {'n/a' if drift is None else f'{drift:.2f} A'}")

    print("\n" + "=" * 64)
    print("3. free docking for comparison")
    print("=" * 64)
    flat = Chem.MolFromSmiles(Chem.MolToSmiles(crystal_heavy))
    mol = Chem.AddHs(flat)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)

    from meeko import MoleculePreparation, PDBQTWriterLegacy
    pdbqt, ok, _ = PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(mol)[0])
    lig = WORK / "diag_free.pdbqt"
    lig.write_text(pdbqt)

    _, docked_score = run_vina(
        ["--exhaustiveness", "32", "--seed", "1", "--num_modes", "9"] + box,
        lig, WORK / "diag_free_out.pdbqt")
    docked_rmsd = None
    if (WORK / "diag_free_out.pdbqt").exists():
        try:
            docked_rmsd = rdMolAlign.CalcRMS(
                pose_from_pdbqt(WORK / "diag_free_out.pdbqt"), crystal_heavy)
        except RuntimeError:
            docked_rmsd = float("nan")
    print(f"  best docked score      : "
          f"{'n/a' if docked_score is None else f'{docked_score:.2f} kcal/mol'}, "
          f"RMSD {'n/a' if docked_rmsd is None else f'{docked_rmsd:.2f} A'}")

    print("\n" + "=" * 64)
    print("verdict")
    print("=" * 64)
    if native_score is None or docked_score is None:
        print("  Vina did not return a score; check the output above.")
        return

    if native_score < docked_score - 0.5:
        print(f"  The native pose scores better ({native_score:.2f}) than anything")
        print(f"  docking found ({docked_score:.2f}), so the search is missing it.")
        print("  Shrink the box and raise exhaustiveness.")
    else:
        print(f"  The native pose ({native_score:.2f}) is no better than the docked")
        print(f"  pose ({docked_score:.2f}): the receptor does not reward the true")
        print("  binding mode. This is a receptor preparation problem, not search.")
        if not types_ok:
            print("  The missing atom types above are the direct cause.")
        else:
            print("  Atom types look correct, so suspect protonation or the")
            print("  incomplete side chains listed in REMARK 470.")

    if drift is not None and not np.isnan(drift) and drift > 2.0:
        print(f"\n  The native pose also drifts {drift:.2f} A under local minimisation,")
        print("  meaning it is not even a local minimum of this receptor.")


if __name__ == "__main__":
    main()
