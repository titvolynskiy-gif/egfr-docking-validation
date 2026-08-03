# %%
"""
Tune the docking setup against the redocking control.

Earlier diagnostics eliminated the obvious explanations for the failed control:
search effort (03), structural completeness (04) and receptor atom typing (05).
Two levers remain untested, and both are cheap to sweep:

  box size          a large box gives displaced poses more room to compete
  structural waters quinazoline binding to EGFR involves water-mediated
                    contacts near Thr790 and Thr854, and stripping every water
                    removes them

Each configuration redocks the crystal ligand and is scored on whether the
top-ranked pose lands within 2 A of the crystallographic pose. Roughly five
minutes in total.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()

_spec = importlib.util.spec_from_file_location("pipeline", ROOT / "01_dock_egfr.py")
pipeline = importlib.util.module_from_spec(_spec)
sys.modules["pipeline"] = pipeline
_spec.loader.exec_module(pipeline)

_dspec = importlib.util.spec_from_file_location("diag", ROOT / "05_diagnose_receptor.py")
diag = importlib.util.module_from_spec(_dspec)
sys.modules["diag"] = diag
_dspec.loader.exec_module(diag)

DATA = ROOT / "data"
WORK = ROOT / "work" / "tuning"

PDB_ID = pipeline.PDB_ID
PDB_FILE = DATA / f"{PDB_ID}.pdb"

# Sweep grid.
BOX_PADDINGS = [3.0, 5.0, 8.0]      # A added to the crystal ligand extent
WATER_SHELLS = [None, 3.5, 5.0]     # keep waters within this distance, or none
SEEDS = [1, 2]
EXHAUSTIVENESS = 32

RMSD_SUCCESS = 2.0


# %%
def split_with_waters(pdb_path, water_shell):
    """Split the structure, optionally retaining waters close to the ligand.

    The main pipeline discards every water. Here a shell of waters around the
    co-crystallised ligand can be kept, since bridging waters are part of the
    real binding site for this ligand class.
    """
    lines = pdb_path.read_text().splitlines()
    keep_het = pipeline.parse_modres(lines)

    receptor, ligand, waters = [], [], []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:20].strip()
        chain = line[21].strip()
        if line[16] not in (" ", "A"):
            continue
        if chain and chain != pipeline.RECEPTOR_CHAIN:
            continue

        if resname == pipeline.LIGAND_RESNAME:
            ligand.append(line)
        elif resname == "HOH":
            waters.append(line)
        elif line.startswith("ATOM") or resname in keep_het:
            receptor.append(line)

    if water_shell is not None and waters:
        ligand_xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                               for l in ligand])
        kept = []
        for line in waters:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if np.linalg.norm(ligand_xyz - xyz, axis=1).min() <= water_shell:
                kept.append(line)
        receptor.extend(kept)
        return receptor, ligand, len(kept)

    return receptor, ligand, 0


# %%
def run_configuration(padding, water_shell, seed, crystal_cache):
    """Prepare a receptor for one configuration and redock the crystal ligand."""
    shell_tag = "none" if water_shell is None else f"{water_shell:g}"
    tag = f"pad{padding:g}_wat{shell_tag}"
    work = WORK / tag
    work.mkdir(parents=True, exist_ok=True)

    if tag not in crystal_cache:
        receptor_lines, ligand_lines, n_waters = split_with_waters(PDB_FILE, water_shell)
        receptor_pdbqt = pipeline.prepare_receptor(receptor_lines, work / "receptor.pdbqt")
        crystal = pipeline.crystal_ligand_mol(ligand_lines, pipeline.REFERENCE_SMILES)
        Chem.MolToMolFile(crystal, str(work / "crystal.mol"))
        crystal_cache[tag] = (receptor_pdbqt, crystal, n_waters)
    receptor_pdbqt, crystal, n_waters = crystal_cache[tag]

    coords = crystal.GetConformer().GetPositions()
    center = coords.mean(axis=0)
    size = (coords.max(axis=0) - coords.min(axis=0)) + 2 * padding

    # Rebuild the ligand from SMILES so that no crystal geometry survives.
    embedded = pipeline.embed_3d(
        Chem.MolFromSmiles(pipeline.REFERENCE_SMILES), seed=0xF00D + seed)
    lig_path = work / f"redock_s{seed}.pdbqt"
    if embedded is None or not pipeline.write_ligand_pdbqt(embedded, lig_path):
        return None

    diag.RECEPTOR_PDBQT = receptor_pdbqt
    diag.WORK = work
    out_path = work / f"out_s{seed}.pdbqt"
    box = [
        "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.1f}", "--size_y", f"{size[1]:.1f}",
        "--size_z", f"{size[2]:.1f}",
    ]
    _, score = diag.run_vina(
        ["--exhaustiveness", str(EXHAUSTIVENESS), "--seed", str(seed),
         "--num_modes", "9"] + box, lig_path, out_path)
    if score is None or not out_path.exists():
        return None

    from meeko import PDBQTMolecule, RDKitMolCreate

    reference = Chem.RemoveHs(crystal)
    docked = RDKitMolCreate.from_pdbqt_mol(
        PDBQTMolecule.from_file(str(out_path), skip_typing=True))[0]
    rmsds = []
    for conf_id in range(docked.GetNumConformers()):
        pose = Chem.Mol(docked)
        pose.RemoveAllConformers()
        pose.AddConformer(docked.GetConformer(conf_id), assignId=True)
        try:
            rmsds.append(rdMolAlign.CalcRMS(Chem.RemoveHs(pose), reference))
        except RuntimeError:
            rmsds.append(float("nan"))

    return {
        "padding": padding, "water_shell": water_shell, "seed": seed,
        "n_waters": n_waters, "score": score,
        "top_rmsd": rmsds[0], "best_rmsd": float(np.nanmin(rmsds)),
        "size": size,
    }


# %%
def main():
    if not PDB_FILE.exists():
        print(f"missing {PDB_FILE}; run 01_dock_egfr.py first")
        return
    WORK.mkdir(parents=True, exist_ok=True)
    diag.VINA_BIN = pipeline.DATA / "vina"

    crystal_cache = {}
    results = []
    print(f"target {PDB_ID}, exhaustiveness {EXHAUSTIVENESS}\n")
    print(f"{'padding':>8} {'waters':>7} {'kept':>5} {'seed':>5} "
          f"{'box':>16} {'score':>8} {'top':>7} {'best':>7}")
    print("-" * 70)

    for padding in BOX_PADDINGS:
        for shell in WATER_SHELLS:
            for seed in SEEDS:
                result = run_configuration(padding, shell, seed, crystal_cache)
                if result is None:
                    print(f"{padding:>8g} {'none' if shell is None else shell:>7} "
                          f"{'-':>5} {seed:>5}   failed")
                    continue
                results.append(result)
                box_text = "x".join(f"{v:.0f}" for v in result["size"])
                print(f"{padding:>8g} {'none' if shell is None else shell:>7} "
                      f"{result['n_waters']:>5} {seed:>5} {box_text:>16} "
                      f"{result['score']:>8.2f} {result['top_rmsd']:>7.2f} "
                      f"{result['best_rmsd']:>7.2f}")

    if not results:
        print("\nno configuration produced a result")
        return

    print("\n" + "=" * 70)
    passing = [r for r in results if r["top_rmsd"] <= RMSD_SUCCESS]
    if passing:
        # Prefer a configuration that passes on both seeds, not one lucky run.
        by_config = {}
        for r in results:
            by_config.setdefault((r["padding"], r["water_shell"]), []).append(r)
        robust = {k: v for k, v in by_config.items()
                  if all(x["top_rmsd"] <= RMSD_SUCCESS for x in v)}
        if robust:
            key = min(robust, key=lambda k: np.mean([x["top_rmsd"] for x in robust[k]]))
            padding, shell = key
            mean_rmsd = np.mean([x["top_rmsd"] for x in robust[key]])
            print(f"PASS on every seed: padding {padding:g} A, waters "
                  f"{'none' if shell is None else f'{shell:g} A shell'}, "
                  f"mean top RMSD {mean_rmsd:.2f} A")
            print("\nApply in 01_dock_egfr.py:")
            print(f"  BOX_PADDING = {padding}")
            print(f"  BOX_MIN_SIZE = 0        # let the ligand extent set the size")
            if shell is not None:
                print(f"  keep waters within {shell:g} A of the crystal ligand")
                print("  (port split_with_waters from this script into the pipeline)")
        else:
            best = min(passing, key=lambda r: r["top_rmsd"])
            print(f"PASS on one seed only (padding {best['padding']:g}, "
                  f"top RMSD {best['top_rmsd']:.2f} A): not robust, treat with caution")
    else:
        best = min(results, key=lambda r: r["top_rmsd"])
        near = [r for r in results if r["best_rmsd"] <= RMSD_SUCCESS]
        print(f"No configuration ranks the crystal pose first "
              f"(best top RMSD {best['top_rmsd']:.2f} A).")
        if near:
            print(f"{len(near)}/{len(results)} configurations do contain a near-native")
            print("pose among the nine returned, so sampling reaches it but the")
            print("scoring function does not rank it first. That is a documented")
            print("limitation of empirical scoring functions rather than a setup bug.")


if __name__ == "__main__":
    main()
