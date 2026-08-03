# %%
"""
Structure-based virtual screening of EGFR inhibitor candidates with AutoDock Vina.

Docks a shortlist of ligand-based screening hits into the ATP site of the EGFR
kinase domain (PDB 4WKQ, 1.85 A, co-crystallised with gefitinib), together with
a DUD-E actives/decoys benchmark set used to validate the docking setup.

Runs identically from a terminal (`python 01_dock_egfr.py`) and from the
VS Code Interactive Window (cells are marked with `# %%`).
"""

import csv
import os
import random
import re
import shutil
import stat
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

# %%
# ---------------------------------------------------------------- configuration

# All paths are relative to this file, so the project is portable.
ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
DATA = ROOT / "data"          # inputs downloaded or copied here
WORK = ROOT / "work"          # intermediate PDBQT files
OUT = ROOT / "results"        # final results

# Input shortlist produced by the preceding ligand-based screening project.
TOP_HITS_SDF = DATA / "top_hits.sdf"

# Target structure. 4WKQ is wild-type EGFR kinase domain with gefitinib (ligand
# code IRE) at 1.85 A. The lower-resolution 2ITY (3.42 A) is the same complex and
# was the molecular-replacement starting model for 4WKQ, so 4WKQ is preferred.
PDB_ID = "4WKQ"
LIGAND_RESNAME = "IRE"
RECEPTOR_CHAIN = "A"

# Reference compound of the ligand-based screen (gefitinib).
REFERENCE_SMILES = "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"

# Docking box: cube centred on the co-crystallised ligand centroid. The box is
# sized from the crystal ligand extent plus padding, with a floor of 22.5 A so
# that flexible candidates are not clipped.
BOX_PADDING = 5.0
BOX_MIN_SIZE = 22.5

# Vina settings. exhaustiveness=8 is the Vina default and the usual compromise
# for screening; raise it for final rescoring of a handful of compounds.
EXHAUSTIVENESS = 8
NUM_MODES = 9
SEED = 42

# Benchmark set size. The full DUD-E EGFR set is 407 actives / 35,050 decoys,
# which is far beyond what a laptop can dock. A property-matched subsample keeps
# enrichment statistics meaningful while staying within a few hours of compute.
N_ACTIVES = 100
DECOY_RATIO = 15
BENCHMARK_SEED = 0xC0FFEE

# Parallelism. Unlike the memory-bound ligand-based screen, docking is
# per-ligand independent and small in RAM, so it is embarrassingly parallel.
# Each Vina process is pinned to a single core (`--cpu 1`) and several ligands
# run concurrently, which scales better than one ligand on many cores. Two cores
# are deliberately left free: the MacBook Air M2 is fanless and saturating all
# eight cores causes thermal throttling that makes the run slower overall.
N_WORKERS = max(1, (os.cpu_count() or 4) - 2)

# Threads rather than processes: the actual work happens inside an external Vina
# binary, so the GIL is released during subprocess.run. This avoids the
# spawn-based process pickling that breaks interactive sessions on macOS.

# Calibration: dock this many ligands first and extrapolate before committing.
N_CALIBRATION = 5

VINA_VERSION = "1.2.7"
DUDE_BASE = "https://dude.docking.org/targets/egfr"
RCSB_PDB_URL = f"https://files.rcsb.org/download/{PDB_ID}.pdb"


# %%
# ---------------------------------------------------------------- vina binary

def platform_vina_asset():
    """Map the current platform to an official Vina release asset name."""
    import platform

    system, machine = platform.system(), platform.machine().lower()
    arch = "aarch64" if machine in ("arm64", "aarch64") else "x86_64"
    if system == "Darwin":
        return f"vina_{VINA_VERSION}_mac_{arch}"
    if system == "Linux":
        return f"vina_{VINA_VERSION}_linux_{arch}"
    raise RuntimeError(f"Unsupported platform: {system} {machine}")


def ensure_vina():
    """Return a path to a working Vina executable, downloading it if needed.

    The `vina` PyPI package only ships Linux x86_64 wheels, so on Apple Silicon
    pip would try to build Boost.Python from source. The official prebuilt
    binary is used instead and driven through subprocess.
    """
    found = shutil.which("vina")
    if found:
        return found

    DATA.mkdir(parents=True, exist_ok=True)
    local = DATA / "vina"
    if not local.exists():
        asset = platform_vina_asset()
        url = (
            "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/"
            f"v{VINA_VERSION}/{asset}"
        )
        print(f"downloading Vina: {asset}")
        urllib.request.urlretrieve(url, local)
        local.chmod(local.stat().st_mode | stat.S_IEXEC)

    subprocess.run([str(local), "--version"], check=True, capture_output=True)
    return str(local)


# %%
# ---------------------------------------------------------------- receptor prep

def download(url, dest):
    """Download `url` to `dest` unless it already exists."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    print(f"downloading {url}")
    urllib.request.urlretrieve(url, dest)
    return dest


# Modified residues are stored as HETATM but are covalently part of the protein
# chain. In 4WKQ, CSX 797 (S-oxy cysteine) is a modified Cys797 that lines the
# ATP pocket, so deleting all HETATM records would cut a residue out of the
# binding site. Modified residues are read from the MODRES records and kept.
def parse_modres(pdb_lines):
    """Return residue names listed in MODRES records (part of the polymer)."""
    return {line[12:15].strip() for line in pdb_lines if line.startswith("MODRES")}


def split_structure(pdb_path):
    """Split a PDB file into receptor lines and co-crystallised ligand lines.

    Waters and crystallisation additives (buffer molecules, ions) are discarded;
    modified residues belonging to the chain are retained. Only the first
    altloc of each atom is kept, since Vina cannot represent alternates.
    """
    lines = pdb_path.read_text().splitlines()
    keep_het = parse_modres(lines)

    receptor, ligand = [], []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:20].strip()
        chain = line[21].strip()
        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        if chain and chain != RECEPTOR_CHAIN:
            continue

        if resname == LIGAND_RESNAME:
            ligand.append(line)
        elif line.startswith("ATOM") or resname in keep_het:
            receptor.append(line)
        # everything else (HOH, MES, NA, ...) is dropped

    if not ligand:
        raise RuntimeError(f"ligand {LIGAND_RESNAME} not found in {pdb_path}")
    return receptor, ligand


def prepare_receptor(receptor_lines, out_pdbqt):
    """Protonate the receptor and write a rigid PDBQT via Open Babel.

    Existing hydrogens are stripped and polar hydrogens re-added at pH 7.4 so
    that the protonation state is consistent regardless of what the depositors
    modelled. `-xr` writes a rigid receptor (no torsion tree).
    """
    from openbabel import pybel

    tmp_pdb = WORK / "receptor_clean.pdb"
    tmp_pdb.write_text("\n".join(receptor_lines) + "\nEND\n")

    mol = next(pybel.readfile("pdb", str(tmp_pdb)))
    mol.OBMol.DeleteHydrogens()
    mol.OBMol.CorrectForPH(7.4)
    mol.OBMol.AddPolarHydrogens()
    mol.write("pdbqt", str(out_pdbqt), overwrite=True, opt={"r": None, "x": None})
    return out_pdbqt


def crystal_ligand_mol(ligand_lines, template_smiles):
    """Rebuild the co-crystallised ligand with correct bond orders.

    PDB files carry no bond orders, so connectivity perceived from coordinates
    is matched against a SMILES template to recover the real chemistry. The
    result is the reference pose for the redocking control.
    """
    block = "\n".join(ligand_lines) + "\nEND\n"
    raw = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
    if raw is None:
        raise RuntimeError("could not parse crystal ligand")
    template = Chem.MolFromSmiles(template_smiles)
    return AllChem.AssignBondOrdersFromTemplate(template, raw)


def docking_box(ligand_mol):
    """Centre the box on the crystal ligand and size it to cover flexible poses."""
    coords = ligand_mol.GetConformer().GetPositions()
    center = coords.mean(axis=0)
    extent = coords.max(axis=0) - coords.min(axis=0)
    size = np.maximum(extent + 2 * BOX_PADDING, BOX_MIN_SIZE)
    return center, size


# %%
# ---------------------------------------------------------------- ligand prep

def embed_3d(mol, seed=0xF00D):
    """Generate and minimise a single 3D conformer.

    The shortlist from the ligand-based screen is 2D, and docking needs
    reasonable starting geometry, so ETKDGv3 embedding plus MMFF relaxation is
    applied to every ligand.
    """
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    return mol


def write_ligand_pdbqt(mol, out_path):
    """Convert an embedded RDKit molecule to PDBQT with Meeko."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    setups = MoleculePreparation().prepare(mol)
    if not setups:
        return False
    pdbqt, ok, _ = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        return False
    out_path.write_text(pdbqt)
    return True


def prepare_ligand_set(records, subdir):
    """Embed and convert a list of (ligand_id, mol) records to PDBQT files."""
    target = WORK / subdir
    target.mkdir(parents=True, exist_ok=True)

    prepared, failed = [], 0
    for lig_id, mol in records:
        path = target / f"{lig_id}.pdbqt"
        if path.exists() and path.stat().st_size > 0:
            prepared.append((lig_id, path))
            continue
        embedded = embed_3d(mol)
        if embedded is None or not write_ligand_pdbqt(embedded, path):
            failed += 1
            continue
        prepared.append((lig_id, path))

    print(f"  {subdir}: {len(prepared)} prepared, {failed} failed")
    return prepared


# %%
# ---------------------------------------------------------------- input sets

def load_candidates():
    """Load the shortlist and separate out the reference compound.

    The collection contains an exact duplicate of the reference (gefitinib),
    which the similarity search returned at Tanimoto 1.0. It is not a screening
    hit, so it is excluded from the candidate set and reused as the redocking
    control instead.
    """
    if not TOP_HITS_SDF.exists():
        raise FileNotFoundError(
            f"{TOP_HITS_SDF} not found - copy the shortlist from the "
            "ligand-based screening project into data/"
        )

    ref_canonical = Chem.MolToSmiles(Chem.MolFromSmiles(REFERENCE_SMILES))
    candidates, reference_hit = [], None

    for mol in Chem.SDMolSupplier(str(TOP_HITS_SDF)):
        if mol is None:
            continue
        idx = mol.GetProp("record_index") if mol.HasProp("record_index") else str(len(candidates))
        tanimoto = float(mol.GetProp("tanimoto_to_ref")) if mol.HasProp("tanimoto_to_ref") else float("nan")
        mol.SetDoubleProp("tanimoto", tanimoto)
        if Chem.MolToSmiles(mol) == ref_canonical:
            reference_hit = mol
            continue
        candidates.append((f"cand_{idx}", mol))

    print(f"candidates: {len(candidates)} (reference duplicate excluded: {reference_hit is not None})")
    return candidates, reference_hit


def read_ism(text):
    """Parse a DUD-E .ism file (whitespace separated: SMILES ID [extra])."""
    out = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 2:
            out.append((parts[0], parts[1]))
    return out


def load_benchmark():
    """Download and subsample the DUD-E EGFR actives and decoys.

    DUD-E decoys are property-matched but topologically dissimilar to the
    actives, so enrichment measured against them is optimistic compared with a
    real screening library. It is still the standard sanity check that the
    docking setup separates known binders from non-binders at all.
    """
    actives_path = DATA / "dude_egfr_actives.ism"
    decoys_path = DATA / "dude_egfr_decoys.ism"
    download(f"{DUDE_BASE}/actives_final.ism", actives_path)
    download(f"{DUDE_BASE}/decoys_final.ism", decoys_path)

    actives = read_ism(actives_path.read_text())
    decoys = read_ism(decoys_path.read_text())
    print(f"DUD-E EGFR: {len(actives)} actives, {len(decoys)} decoys available")

    rng = random.Random(BENCHMARK_SEED)
    actives_sample = rng.sample(actives, min(N_ACTIVES, len(actives)))
    n_decoys = min(len(actives_sample) * DECOY_RATIO, len(decoys))
    decoys_sample = rng.sample(decoys, n_decoys)

    records, labels = [], {}
    for smiles, zinc_id in actives_sample:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        lig_id = f"active_{zinc_id}"
        records.append((lig_id, mol))
        labels[lig_id] = 1
    for smiles, zinc_id in decoys_sample:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        lig_id = f"decoy_{zinc_id}"
        records.append((lig_id, mol))
        labels[lig_id] = 0

    print(f"benchmark subsample: {sum(labels.values())} actives, "
          f"{len(labels) - sum(labels.values())} decoys")
    return records, labels


# %%
# ---------------------------------------------------------------- docking

SCORE_RE = re.compile(r"^\s+1\s+(-?\d+\.?\d*)", re.M)


def dock_one(vina_bin, receptor, lig_id, lig_path, center, size, out_dir):
    """Dock a single ligand and return (lig_id, best_score, seconds, pose_path)."""
    out_path = out_dir / f"{lig_id}_out.pdbqt"
    cmd = [
        vina_bin,
        "--receptor", str(receptor),
        "--ligand", str(lig_path),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.1f}",
        "--size_y", f"{size[1]:.1f}",
        "--size_z", f"{size[2]:.1f}",
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--seed", str(SEED),
        "--cpu", "1",
        "--out", str(out_path),
    ]
    started = time.time()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        return lig_id, None, time.time() - started, None

    match = SCORE_RE.search(proc.stdout)
    if match is None:
        return lig_id, None, time.time() - started, None
    # Paths are stored relative to the project root so that results stay
    # portable and contain no absolute paths from the machine that ran them.
    relative = out_path.resolve().relative_to(ROOT)
    return lig_id, float(match.group(1)), time.time() - started, str(relative)


RESULT_FIELDS = ["ligand_id", "set", "score", "seconds", "pose_file"]


def load_done(results_csv):
    """Return ligand ids already present in the results file (resume support)."""
    if not results_csv.exists():
        return set()
    with results_csv.open() as fh:
        return {row["ligand_id"] for row in csv.DictReader(fh)}


def run_docking(vina_bin, receptor, jobs, center, size, results_csv, pose_dir):
    """Dock all jobs in parallel, appending each result as it completes.

    Results are flushed per ligand so that an interrupted overnight run can be
    resumed without repeating completed work.
    """
    pose_dir.mkdir(parents=True, exist_ok=True)
    done = load_done(results_csv)
    pending = [j for j in jobs if j[0] not in done]
    if done:
        print(f"resuming: {len(done)} already done, {len(pending)} remaining")
    if not pending:
        return

    new_file = not results_csv.exists()
    with results_csv.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=RESULT_FIELDS)
        if new_file:
            writer.writeheader()
            fh.flush()

        started = time.time()
        completed = 0
        with ThreadPoolExecutor(max_workers=N_WORKERS) as pool:
            futures = {
                pool.submit(dock_one, vina_bin, receptor, lig_id, lig_path,
                            center, size, pose_dir): (lig_id, set_name)
                for lig_id, lig_path, set_name in pending
            }
            for future in as_completed(futures):
                lig_id, set_name = futures[future]
                # A single bad ligand must not abort a multi-hour run, so
                # failures are recorded with an empty score and skipped.
                try:
                    _, score, seconds, pose = future.result()
                except Exception as exc:
                    print(f"  {lig_id} failed: {exc}")
                    score, seconds, pose = None, 0.0, None
                writer.writerow({
                    "ligand_id": lig_id,
                    "set": set_name,
                    "score": "" if score is None else f"{score:.3f}",
                    "seconds": f"{seconds:.1f}",
                    "pose_file": pose or "",
                })
                fh.flush()
                completed += 1
                if completed % 25 == 0 or completed == len(pending):
                    elapsed = time.time() - started
                    rate = elapsed / completed
                    remaining = rate * (len(pending) - completed)
                    print(f"  {completed}/{len(pending)} done, "
                          f"{elapsed/60:.1f} min elapsed, "
                          f"~{remaining/60:.1f} min remaining")


def calibrate(vina_bin, receptor, jobs, center, size):
    """Dock a small sample and extrapolate the full runtime before committing."""
    sample = random.Random(SEED).sample(jobs, min(N_CALIBRATION, len(jobs)))
    print(f"\ncalibrating on {len(sample)} ligands ({N_WORKERS} workers)...")

    tmp = WORK / "calibration"
    tmp.mkdir(parents=True, exist_ok=True)
    times = []
    with ThreadPoolExecutor(max_workers=N_WORKERS) as pool:
        futures = [
            pool.submit(dock_one, vina_bin, receptor, lig_id, lig_path, center, size, tmp)
            for lig_id, lig_path, _ in sample
        ]
        for future in as_completed(futures):
            _, score, seconds, _ = future.result()
            times.append(seconds)
            print(f"  {seconds:6.1f}s  score={score}")

    mean = sum(times) / len(times)
    estimate = mean * len(jobs) / N_WORKERS / 3600
    print(f"\nmean {mean:.1f}s per ligand; {len(jobs)} ligands on {N_WORKERS} "
          f"workers -> approximately {estimate:.1f} h")
    return estimate


# %%
# ---------------------------------------------------------------- main

def main(auto_confirm=False):
    for directory in (DATA, WORK, OUT):
        directory.mkdir(parents=True, exist_ok=True)

    vina_bin = ensure_vina()
    print(f"vina: {vina_bin}")

    # --- receptor and box
    pdb_path = download(RCSB_PDB_URL, DATA / f"{PDB_ID}.pdb")
    receptor_lines, ligand_lines = split_structure(pdb_path)
    print(f"receptor atoms: {len(receptor_lines)}, crystal ligand atoms: {len(ligand_lines)}")

    receptor_pdbqt = prepare_receptor(receptor_lines, WORK / "receptor.pdbqt")
    crystal = crystal_ligand_mol(ligand_lines, REFERENCE_SMILES)
    Chem.MolToMolFile(crystal, str(OUT / "crystal_ligand.mol"))

    center, size = docking_box(crystal)
    print(f"box centre: {np.round(center, 2)}  size: {np.round(size, 1)}")

    # --- ligand sets
    print("\npreparing ligands...")
    candidates, reference_hit = load_candidates()
    benchmark_records, labels = load_benchmark()

    jobs = []
    for lig_id, path in prepare_ligand_set(candidates, "candidates"):
        jobs.append((lig_id, path, "candidate"))
    for lig_id, path in prepare_ligand_set(benchmark_records, "benchmark"):
        jobs.append((lig_id, path, "active" if labels[lig_id] else "decoy"))

    # Redocking control: the crystal ligand is re-embedded from scratch so that
    # docking cannot simply reproduce the deposited coordinates.
    if reference_hit is not None:
        control = prepare_ligand_set([("redock_control", reference_hit)], "control")
        for lig_id, path in control:
            jobs.append((lig_id, path, "control"))

    with (OUT / "benchmark_labels.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["ligand_id", "label"])
        writer.writerows(sorted(labels.items()))

    print(f"\ntotal ligands to dock: {len(jobs)}")

    # --- calibrate, then run
    estimate = calibrate(vina_bin, receptor_pdbqt, jobs, center, size)
    if not auto_confirm and sys.stdin.isatty():
        if input(f"proceed with the full run (~{estimate:.1f} h)? [y/N] ").strip().lower() != "y":
            print("aborted before the full run")
            return

    run_docking(vina_bin, receptor_pdbqt, jobs, center, size,
                OUT / "docking_results.csv", OUT / "poses")
    print(f"\ndone -> {OUT / 'docking_results.csv'}")


if __name__ == "__main__":
    main(auto_confirm="--yes" in sys.argv)
