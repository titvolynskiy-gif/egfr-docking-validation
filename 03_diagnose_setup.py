# %%
"""
Diagnose a failing docking setup.

Run this when the redocking control in 02_analyze_docking.py reports FAIL. It
separates the three usual causes:

  A. insufficient sampling      -> higher exhaustiveness fixes it
  B. an incomplete binding site -> the structure has unmodelled residues
  C. bad receptor preparation   -> the PDBQT itself is wrong

Nothing here changes the pipeline; it only measures.
"""

import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
DATA = ROOT / "data"
WORK = ROOT / "work"
OUT = ROOT / "results"

# Read the structure id from the pipeline configuration so that this script
# follows whichever target 01_dock_egfr.py is currently set to.
def _configured_pdb_id(default="4WKQ"):
    source = (ROOT / "01_dock_egfr.py")
    if source.exists():
        match = re.search(r'^PDB_ID\s*=\s*"([^"]+)"', source.read_text(), re.M)
        if match:
            return match.group(1)
    return default


PDB_ID = _configured_pdb_id()
PDB_FILE = DATA / f"{PDB_ID}.pdb"
RECEPTOR_PDBQT = WORK / "receptor.pdbqt"
CRYSTAL_MOL = OUT / "crystal_ligand.mol"
VINA_BIN = DATA / "vina"

CONTACT_CUTOFF = 4.5      # A, heavy-atom contact distance
EXPOSED_MAX_CONTACTS = 2  # ligand atoms with fewer contacts count as exposed
NEAR_SITE_CUTOFF = 10.0   # A, how close to the ligand a gap must be to matter

# Burial reference measured on PDB 1IEP (Abl + imatinib), a setup whose
# redocking control reproduces the crystal pose at 0.65 A RMSD.
REFERENCE_BURIAL = 7.5
LOW_BURIAL = 6.0


# %%
# ------------------------------------------------------- A. structural gaps

def missing_residues(pdb_path):
    """Parse REMARK 465 records: residues present in the sequence but not modelled."""
    missing = []
    in_block = False
    for line in pdb_path.read_text().splitlines():
        if line.startswith("REMARK 465"):
            body = line[10:].strip()
            if body.startswith("M RES C SSSEQI"):
                in_block = True
                continue
            if in_block:
                parts = body.split()
                if len(parts) >= 3 and parts[-1].lstrip("-").isdigit():
                    missing.append((parts[-3], parts[-2], int(parts[-1])))
        elif in_block and not line.startswith("REMARK 465"):
            in_block = False
    return missing


def modelled_residue_coords(pdb_path, chain="A"):
    """Map residue number -> array of heavy-atom coordinates."""
    residues = {}
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21].strip() not in ("", chain):
            continue
        if line[76:78].strip() == "H":
            continue
        try:
            number = int(line[22:26])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        except ValueError:
            continue
        residues.setdefault(number, []).append(xyz)
    return {k: np.array(v) for k, v in residues.items()}


def report_gaps(pdb_path, ligand_coords):
    """Flag unmodelled residues whose sequence neighbours sit near the ligand.

    A missing residue has no coordinates, so proximity is judged through the
    nearest modelled residue on either side of the gap.
    """
    missing = missing_residues(pdb_path)
    if not missing:
        print("no REMARK 465 records: the model is complete")
        return []

    residues = modelled_residue_coords(pdb_path)
    numbers = sorted(residues)
    print(f"\nunmodelled residues in the deposited structure: {len(missing)}")

    flagged = []
    for resname, chain, number in missing:
        before = max((n for n in numbers if n < number), default=None)
        after = min((n for n in numbers if n > number), default=None)
        distances = []
        for neighbour in (before, after):
            if neighbour is None:
                continue
            d = np.linalg.norm(
                residues[neighbour][:, None, :] - ligand_coords[None, :, :], axis=-1)
            distances.append(float(d.min()))
        if distances and min(distances) <= NEAR_SITE_CUTOFF:
            flagged.append((resname, number, min(distances)))

    if flagged:
        print(f"\n  {len(flagged)} of them sit within {NEAR_SITE_CUTOFF} A of the ligand:")
        for resname, number, distance in flagged:
            print(f"    {resname} {number}: flanking residue {distance:.1f} A from the ligand")
        print("\n  A gap this close to the pocket removes real contacts and")
        print("  leaves the site more open than it is in reality.")
    else:
        print("  none of them are near the binding site")
    return flagged


# %%
# ------------------------------------------------------- B. pocket burial

def read_pdbqt_coords(path):
    """Heavy-atom coordinates from a PDBQT file."""
    coords = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atom_type = line[77:79].strip()
            if atom_type.startswith("H") and atom_type != "HD":
                continue
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords)


def report_burial(receptor_coords, ligand_mol):
    """Count receptor contacts per ligand atom.

    A ligand bound in a well-formed cleft is surrounded on most sides. Many
    weakly contacted atoms mean the pocket is open, which both weakens the
    score and lets docking drift away from the crystallographic pose.
    """
    ligand_coords = ligand_mol.GetConformer().GetPositions()
    distances = np.linalg.norm(
        ligand_coords[:, None, :] - receptor_coords[None, :, :], axis=-1)
    contacts = (distances <= CONTACT_CUTOFF).sum(axis=1)

    exposed = int((contacts <= EXPOSED_MAX_CONTACTS).sum())
    print(f"\nligand burial in the prepared receptor (cutoff {CONTACT_CUTOFF} A):")
    print(f"  mean contacts per ligand heavy atom : {contacts.mean():.1f}")
    print(f"  atoms with <= {EXPOSED_MAX_CONTACTS} contacts        : "
          f"{exposed}/{len(contacts)} ({exposed/len(contacts):.0%})")
    print(f"  minimum receptor distance           : {distances.min():.2f} A")
    print(f"  reference: {REFERENCE_BURIAL} on PDB 1IEP, a setup that redocks at 0.65 A")

    if contacts.mean() < LOW_BURIAL:
        print("\n  Low burial. The pocket as prepared is shallower than a working")
        print("  reference, which points at missing residues or over-cleaning.")
    else:
        print("\n  Burial is comparable to the working reference.")

    worst = np.argsort(contacts)[:5]
    symbols = [ligand_mol.GetAtomWithIdx(int(i)).GetSymbol() for i in worst]
    print(f"  least buried atoms: "
          + ", ".join(f"{s}{i}({contacts[i]})" for s, i in zip(symbols, worst)))
    return contacts


# %%
# ------------------------------------------------------- C. sampling test

SCORE_RE = re.compile(r"^\s+1\s+(-?\d+\.?\d*)", re.M)


def redock(exhaustiveness, seed, center, size, ligand_pdbqt, tag):
    """Redock the crystal ligand once and return (score, rmsd, seconds)."""
    from meeko import PDBQTMolecule, RDKitMolCreate
    from rdkit.Chem import rdMolAlign

    out_path = WORK / f"diag_{tag}.pdbqt"
    cmd = [
        str(VINA_BIN),
        "--receptor", str(RECEPTOR_PDBQT),
        "--ligand", str(ligand_pdbqt),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.1f}",
        "--size_y", f"{size[1]:.1f}",
        "--size_z", f"{size[2]:.1f}",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "9",
        "--seed", str(seed),
        "--out", str(out_path),
    ]
    started = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    seconds = time.time() - started
    match = SCORE_RE.search(proc.stdout)
    if match is None:
        return None, None, seconds

    crystal = Chem.RemoveHs(Chem.MolFromMolFile(str(CRYSTAL_MOL), removeHs=False))
    docked = RDKitMolCreate.from_pdbqt_mol(
        PDBQTMolecule.from_file(str(out_path), skip_typing=True))[0]
    pose = Chem.Mol(docked)
    pose.RemoveAllConformers()
    pose.AddConformer(docked.GetConformer(0), assignId=True)
    try:
        rmsd = rdMolAlign.CalcRMS(Chem.RemoveHs(pose), crystal)
    except RuntimeError:
        rmsd = float("nan")
    return float(match.group(1)), rmsd, seconds


def report_sampling(center, size, ligand_pdbqt):
    """Test whether more search effort recovers the crystallographic pose.

    If RMSD stays high as exhaustiveness rises, the problem is the receptor or
    the scoring function, not the search.
    """
    print("\nsampling test (crystal ligand redocked at increasing effort):")
    print(f"{'exhaust':>8} {'seed':>5} {'score':>8} {'RMSD':>7} {'time':>7}")
    results = []
    for exhaustiveness, seed in [(8, 1), (32, 1), (32, 2), (64, 1)]:
        score, rmsd, seconds = redock(
            exhaustiveness, seed, center, size, ligand_pdbqt, f"e{exhaustiveness}s{seed}")
        results.append((exhaustiveness, score, rmsd))
        score_text = "fail" if score is None else f"{score:8.2f}"
        rmsd_text = "  -  " if rmsd is None else f"{rmsd:7.2f}"
        print(f"{exhaustiveness:>8} {seed:>5} {score_text} {rmsd_text} {seconds:6.0f}s")

    best = min((r for _, _, r in results if r is not None and not np.isnan(r)), default=None)
    if best is None:
        print("\n  redocking produced no usable pose")
    elif best <= 2.0:
        print(f"\n  More search effort recovers the pose (best {best:.2f} A).")
        print("  Cause A: exhaustiveness was too low. Raise it and rerun.")
    else:
        print(f"\n  More search effort does not help (best {best:.2f} A).")
        print("  Cause B or C: the receptor, not the search, is the problem.")
    return results


# %%
# ------------------------------------------------------- main

def main():
    for path in (PDB_FILE, RECEPTOR_PDBQT, CRYSTAL_MOL, VINA_BIN):
        if not path.exists():
            print(f"missing: {path}")
            return

    crystal = Chem.MolFromMolFile(str(CRYSTAL_MOL), removeHs=False)
    ligand_coords = crystal.GetConformer().GetPositions()

    print("=" * 64)
    print("A. structural completeness")
    print("=" * 64)
    report_gaps(PDB_FILE, ligand_coords)

    print("\n" + "=" * 64)
    print("B. pocket burial")
    print("=" * 64)
    receptor_coords = read_pdbqt_coords(RECEPTOR_PDBQT)
    print(f"receptor heavy atoms in PDBQT: {len(receptor_coords)}")
    report_burial(receptor_coords, crystal)

    print("\n" + "=" * 64)
    print("C. sampling adequacy")
    print("=" * 64)
    control = WORK / "control" / "redock_control.pdbqt"
    if not control.exists():
        print(f"missing prepared control ligand: {control}")
        return
    center = ligand_coords.mean(axis=0)
    extent = ligand_coords.max(axis=0) - ligand_coords.min(axis=0)
    size = np.maximum(extent + 2 * 5.0, 22.5)
    report_sampling(center, size, control)


if __name__ == "__main__":
    main()
