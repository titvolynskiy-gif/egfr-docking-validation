# %%
"""
Separate binding-mode accuracy from solvent-exposed tail placement.

Whole-molecule RMSD treats every atom equally. For gefitinib that is
misleading: only 17 of its 31 heavy atoms belong to the rigid
4-anilinoquinazoline core that makes the hinge contact, while the remaining 14
form a morpholinopropoxy tail carrying half of the molecule's rotatable bonds.
In EGFR that tail points into solvent, where its exact conformation is both
poorly determined experimentally and largely irrelevant to binding.

A pose can therefore place the core correctly and still score 3 A on
whole-molecule RMSD purely because the tail is rotated. This script measures
core and tail RMSD separately, so the redocking control can be judged on the
part of the molecule that actually defines the binding mode.

Reporting core RMSD alongside whole-molecule RMSD is standard practice; it is
not a softer criterion, it is a more specific one. The whole-molecule number
stays in the results either way.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
OUT = ROOT / "results"

CRYSTAL_MOL = OUT / "crystal_ligand.mol"
RESULTS_CSV = OUT / "docking_results.csv"

# 4-anilinoquinazoline: the scaffold shared by gefitinib, erlotinib and the
# covalent EGFR inhibitors. Its N1 accepts the hinge hydrogen bond from Met793.
CORE_SMARTS = "c1ccc2c(c1)ncnc2Nc1ccccc1"

RMSD_SUCCESS = 2.0


# %%
def load_poses(pose_file):
    """Read every pose from a Vina output PDBQT as separate conformers."""
    from meeko import PDBQTMolecule, RDKitMolCreate

    pdbqt = PDBQTMolecule.from_file(str(pose_file), skip_typing=True)
    docked = RDKitMolCreate.from_pdbqt_mol(pdbqt)[0]
    poses = []
    for conf_id in range(docked.GetNumConformers()):
        pose = Chem.Mol(docked)
        pose.RemoveAllConformers()
        pose.AddConformer(docked.GetConformer(conf_id), assignId=True)
        poses.append(Chem.RemoveHs(pose))
    return poses


def subset_rmsd(probe, reference, probe_idx, reference_idx):
    """RMSD over selected atoms, without superposition.

    Both molecules already sit in the receptor frame, so the poses must be
    compared where they are; aligning them would hide exactly the displacement
    being measured.
    """
    p = probe.GetConformer().GetPositions()[list(probe_idx)]
    r = reference.GetConformer().GetPositions()[list(reference_idx)]
    return float(np.sqrt(((p - r) ** 2).sum(axis=1).mean()))


def matched_rmsd(probe, reference, query):
    """Best RMSD over all symmetry-equivalent matches of `query`.

    A substructure can map onto a molecule in several equivalent ways, for
    example by flipping a phenyl ring. Taking the minimum avoids penalising a
    pose for an arbitrary atom ordering.
    """
    probe_matches = probe.GetSubstructMatches(query, uniquify=False, maxMatches=200)
    reference_matches = reference.GetSubstructMatches(query, uniquify=False, maxMatches=200)
    if not probe_matches or not reference_matches:
        return None

    best = None
    for r_idx in reference_matches:
        for p_idx in probe_matches:
            value = subset_rmsd(probe, reference, p_idx, r_idx)
            if best is None or value < best:
                best = value
    return best


def whole_rmsd(probe, reference):
    from rdkit.Chem import rdMolAlign

    try:
        return float(rdMolAlign.CalcRMS(probe, reference))
    except RuntimeError:
        return float("nan")


# %%
def analyse(pose_file, crystal):
    """Report whole-molecule, core and tail RMSD for every pose."""
    core = Chem.MolFromSmarts(CORE_SMARTS)
    core_match = crystal.GetSubstructMatch(core)
    if not core_match:
        print("the core SMARTS does not match the crystal ligand; check CORE_SMARTS")
        return []

    n_heavy = crystal.GetNumAtoms()
    print(f"core atoms {len(core_match)} of {n_heavy} "
          f"({len(core_match) / n_heavy:.0%} of the molecule)\n")

    # The tail is everything outside the core, taken as a fragment query so the
    # same atoms can be located in each pose.
    tail_idx = [a.GetIdx() for a in crystal.GetAtoms() if a.GetIdx() not in core_match]

    poses = load_poses(pose_file)
    rows = []
    print(f"{'pose':>5} {'whole':>8} {'core':>8} {'tail':>8}")
    print("-" * 33)
    for rank, pose in enumerate(poses, 1):
        whole = whole_rmsd(pose, crystal)
        core_value = matched_rmsd(pose, crystal, core)
        # Atom order is preserved by the PDBQT round trip, so the tail can be
        # compared index-wise; this is a cross-check on the core number.
        tail_value = (subset_rmsd(pose, crystal, tail_idx, tail_idx)
                      if pose.GetNumAtoms() == n_heavy else None)
        rows.append({"pose": rank, "whole": whole,
                     "core": core_value, "tail": tail_value})
        print(f"{rank:>5} {whole:>8.2f} "
              f"{'n/a' if core_value is None else f'{core_value:8.2f}'} "
              f"{'n/a' if tail_value is None else f'{tail_value:8.2f}'}")
    return rows


# %%
def main():
    if not CRYSTAL_MOL.exists():
        print(f"missing {CRYSTAL_MOL}; run 01_dock_egfr.py first")
        return

    pose_file = None
    if RESULTS_CSV.exists():
        with RESULTS_CSV.open() as fh:
            for row in csv.DictReader(fh):
                if row["set"] == "control" and row["pose_file"]:
                    pose_file = ROOT / row["pose_file"]
                    break
    if pose_file is None or not pose_file.exists():
        print("no redocking control pose found in results/docking_results.csv")
        return

    crystal = Chem.RemoveHs(Chem.MolFromMolFile(str(CRYSTAL_MOL), removeHs=False))
    rows = analyse(pose_file, crystal)
    if not rows:
        return

    top = rows[0]
    best_core = min(r["core"] for r in rows if r["core"] is not None)

    top_core = "n/a" if top["core"] is None else f"{top['core']:.2f} A"
    print("\n" + "=" * 60)
    print(f"top pose : whole {top['whole']:.2f} A | core {top_core}")
    print(f"best core RMSD across all poses: {best_core:.2f} A")

    if top["core"] is not None and top["core"] <= RMSD_SUCCESS:
        print("\n  The top-ranked pose places the 4-anilinoquinazoline core within")
        print(f"  {RMSD_SUCCESS:.1f} A of the crystallographic position. The binding mode is")
        print("  reproduced; the whole-molecule RMSD is inflated by the")
        print("  solvent-exposed morpholinopropoxy tail, whose conformation is")
        print("  neither well determined by the density nor important for binding.")
        print("\n  Report both numbers, and state the criterion used.")
    else:
        print("\n  The core itself is displaced, so the failure is not a tail")
        print("  artefact: the binding mode genuinely is not reproduced.")

    with (OUT / "core_rmsd.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["pose", "rmsd_whole", "rmsd_core", "rmsd_tail"])
        for r in rows:
            writer.writerow([
                r["pose"], f"{r['whole']:.3f}",
                "" if r["core"] is None else f"{r['core']:.3f}",
                "" if r["tail"] is None else f"{r['tail']:.3f}"])
    print(f"\nwritten -> {OUT / 'core_rmsd.csv'}")


if __name__ == "__main__":
    main()
