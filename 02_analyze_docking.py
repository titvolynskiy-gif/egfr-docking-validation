# %%
"""
Analysis of the EGFR docking run.

Reads the results written by 01_dock_egfr.py and produces the three things that
decide whether the screen is trustworthy:

  1. a redocking control (can the setup reproduce the crystallographic pose?)
  2. enrichment of DUD-E actives over decoys (ROC-AUC, EF at 1/5/10%)
  3. the ranked candidate shortlist

Runs from a terminal or from the VS Code Interactive Window. Figures are written
as SVG: some RDKit/matplotlib builds on macOS ship without Cairo, and SVG
avoids that failure mode entirely.
"""

import csv
import sys
from pathlib import Path

import matplotlib
import numpy as np

# Select a non-interactive backend when there is no attached terminal session,
# so that the script never blocks on a plot window during an unattended run.
INTERACTIVE = hasattr(sys, "ps1") or "ipykernel" in sys.modules
if not INTERACTIVE:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import Draw, rdMolAlign  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
OUT = ROOT / "results"
FIGS = ROOT / "figures"

RESULTS_CSV = OUT / "docking_results.csv"
LABELS_CSV = OUT / "benchmark_labels.csv"
CRYSTAL_MOL = OUT / "crystal_ligand.mol"

# A redocked pose within this RMSD of the crystallographic pose is the
# conventional criterion for a successful docking setup.
RMSD_SUCCESS = 2.0

TOP_N_CANDIDATES = 20


# %%
# ---------------------------------------------------------------- loading

def load_results():
    """Read docking results, dropping ligands that failed to score."""
    if not RESULTS_CSV.exists():
        raise FileNotFoundError(f"{RESULTS_CSV} not found - run 01_dock_egfr.py first")

    rows = []
    failed = 0
    with RESULTS_CSV.open() as fh:
        for row in csv.DictReader(fh):
            if not row["score"]:
                failed += 1
                continue
            row["score"] = float(row["score"])
            row["seconds"] = float(row["seconds"] or 0.0)
            rows.append(row)
    print(f"loaded {len(rows)} scored ligands ({failed} failed)")
    return rows


def by_set(rows, name):
    return [r for r in rows if r["set"] == name]


# %%
# ---------------------------------------------------------------- redocking

def redocking_rmsd(pose_file, crystal_file):
    """Symmetry-aware RMSD between the best docked pose and the crystal pose.

    CalcRMS accounts for molecular automorphisms, so chemically equivalent
    atoms (for example the two morpholine branches) are not penalised by an
    arbitrary atom ordering.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate

    crystal = Chem.MolFromMolFile(str(crystal_file), removeHs=False)
    if crystal is None:
        raise RuntimeError("could not read the crystal ligand")
    crystal = Chem.RemoveHs(crystal)

    pdbqt = PDBQTMolecule.from_file(str(pose_file), skip_typing=True)
    docked = RDKitMolCreate.from_pdbqt_mol(pdbqt)[0]

    rmsds = []
    for conf_id in range(docked.GetNumConformers()):
        pose = Chem.Mol(docked)
        pose.RemoveAllConformers()
        pose.AddConformer(docked.GetConformer(conf_id), assignId=True)
        pose = Chem.RemoveHs(pose)
        try:
            rmsds.append(rdMolAlign.CalcRMS(pose, crystal))
        except RuntimeError:
            rmsds.append(float("nan"))
    return rmsds


def report_redocking(rows):
    """Print the redocking control result, which gates everything downstream."""
    control = by_set(rows, "control")
    if not control or not CRYSTAL_MOL.exists():
        print("\nno redocking control available")
        return None

    # Pose paths are stored relative to the project root by 01_dock_egfr.py.
    pose_file = ROOT / control[0]["pose_file"]
    if not pose_file.exists():
        print(f"\nredocking pose missing: {pose_file}")
        return None

    rmsds = redocking_rmsd(pose_file, CRYSTAL_MOL)
    top = rmsds[0]
    best = float(np.nanmin(rmsds))

    print("\n=== redocking control (crystal ligand re-embedded and re-docked) ===")
    print(f"  score of top pose : {control[0]['score']:.2f} kcal/mol")
    print(f"  RMSD of top pose  : {top:.2f} A")
    print(f"  best RMSD in {len(rmsds)} poses: {best:.2f} A")
    verdict = "PASS" if top <= RMSD_SUCCESS else "FAIL"
    print(f"  criterion (top pose <= {RMSD_SUCCESS} A): {verdict}")
    return {"top_rmsd": top, "best_rmsd": best, "rmsds": rmsds, "verdict": verdict}


# %%
# ---------------------------------------------------------------- enrichment

def roc_curve(scores, labels):
    """ROC curve for docking scores, where more negative is better."""
    order = np.argsort(scores)              # ascending: best binders first
    labels = np.asarray(labels)[order]
    tps = np.cumsum(labels)
    fps = np.cumsum(1 - labels)
    tpr = np.concatenate([[0.0], tps / max(tps[-1], 1)])
    fpr = np.concatenate([[0.0], fps / max(fps[-1], 1)])
    return fpr, tpr


def auc(x, y):
    """Trapezoidal area under a monotonically increasing curve."""
    return float(np.trapezoid(y, x)) if hasattr(np, "trapezoid") else float(np.trapz(y, x))


def enrichment_factor(scores, labels, fraction):
    """EF at a given fraction of the ranked database.

    EF = (hit rate in the top fraction) / (hit rate in the whole set); EF = 1
    means the ranking is no better than random.
    """
    n = len(scores)
    cut = max(1, int(round(n * fraction)))
    order = np.argsort(scores)
    labels = np.asarray(labels)
    found = labels[order][:cut].sum()
    total = labels.sum()
    if total == 0:
        return float("nan")
    return float((found / cut) / (total / n))


def report_enrichment(rows):
    """Evaluate whether the docking setup separates known actives from decoys."""
    actives = by_set(rows, "active")
    decoys = by_set(rows, "decoy")
    if not actives or not decoys:
        print("\nno benchmark set available - skipping enrichment")
        return None

    scores = np.array([r["score"] for r in actives + decoys])
    labels = np.array([1] * len(actives) + [0] * len(decoys))

    fpr, tpr = roc_curve(scores, labels)
    roc_auc = auc(fpr, tpr)
    efs = {f: enrichment_factor(scores, labels, f) for f in (0.01, 0.05, 0.10)}

    print("\n=== benchmark: DUD-E EGFR actives vs decoys ===")
    print(f"  actives: {len(actives)}   decoys: {len(decoys)}")
    print(f"  mean score  actives {np.mean([r['score'] for r in actives]):.2f} | "
          f"decoys {np.mean([r['score'] for r in decoys]):.2f} kcal/mol")
    print(f"  ROC-AUC : {roc_auc:.3f}   (0.5 = random)")
    for fraction, value in efs.items():
        print(f"  EF {fraction:>5.0%} : {value:.2f}")

    return {"fpr": fpr, "tpr": tpr, "auc": roc_auc, "efs": efs,
            "actives": actives, "decoys": decoys}


# %%
# ---------------------------------------------------------------- candidates

def report_candidates(rows, benchmark):
    """Rank the screening candidates and place them against the benchmark."""
    candidates = sorted(by_set(rows, "candidate"), key=lambda r: r["score"])
    if not candidates:
        print("\nno candidates in the results")
        return []

    print(f"\n=== top {min(TOP_N_CANDIDATES, len(candidates))} candidates ===")
    print(f"{'rank':>4}  {'ligand_id':<20} {'score':>8}")
    for rank, row in enumerate(candidates[:TOP_N_CANDIDATES], 1):
        print(f"{rank:>4}  {row['ligand_id']:<20} {row['score']:>8.2f}")

    if benchmark:
        active_scores = np.array([r["score"] for r in benchmark["actives"]])
        cand_scores = np.array([r["score"] for r in candidates])
        # Fraction of candidates scoring at least as well as the median known
        # active: a coarse but honest way to say how the shortlist compares.
        median_active = float(np.median(active_scores))
        share = float((cand_scores <= median_active).mean())
        print(f"\n  median known active: {median_active:.2f} kcal/mol")
        print(f"  candidates scoring at or below it: {share:.0%}")

    with (OUT / "candidates_ranked.csv").open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["rank", "ligand_id", "score", "pose_file"])
        for rank, row in enumerate(candidates, 1):
            writer.writerow([rank, row["ligand_id"], f"{row['score']:.3f}", row["pose_file"]])
    return candidates


# %%
# ---------------------------------------------------------------- figures

def make_figures(rows, benchmark, redock):
    """Write ROC, score-distribution and timing figures as SVG."""
    FIGS.mkdir(parents=True, exist_ok=True)

    if benchmark:
        fig, ax = plt.subplots(figsize=(5, 5))
        ax.plot(benchmark["fpr"], benchmark["tpr"], lw=2,
                label=f"docking (AUC = {benchmark['auc']:.3f})")
        ax.plot([0, 1], [0, 1], "k--", lw=1, label="random")
        ax.set_xlabel("false positive rate")
        ax.set_ylabel("true positive rate")
        ax.set_title("DUD-E EGFR: actives vs decoys")
        ax.legend(loc="lower right")
        fig.tight_layout()
        fig.savefig(FIGS / "roc_curve.svg")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(6, 4))
        bins = np.linspace(
            min(r["score"] for r in rows), max(r["score"] for r in rows), 40)
        ax.hist([r["score"] for r in benchmark["decoys"]], bins=bins, alpha=0.6,
                density=True, label="DUD-E decoys")
        ax.hist([r["score"] for r in benchmark["actives"]], bins=bins, alpha=0.6,
                density=True, label="DUD-E actives")
        candidates = by_set(rows, "candidate")
        if candidates:
            ax.hist([r["score"] for r in candidates], bins=bins, alpha=0.6,
                    density=True, label="candidates")
        ax.set_xlabel("Vina score (kcal/mol)")
        ax.set_ylabel("density")
        ax.set_title("Score distributions")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIGS / "score_distributions.svg")
        plt.close(fig)

    if redock:
        fig, ax = plt.subplots(figsize=(5, 4))
        ax.bar(range(1, len(redock["rmsds"]) + 1), redock["rmsds"])
        ax.axhline(RMSD_SUCCESS, color="k", ls="--", lw=1,
                   label=f"{RMSD_SUCCESS} A success criterion")
        ax.set_xlabel("pose rank")
        ax.set_ylabel("RMSD to crystal pose (A)")
        ax.set_title("Redocking control")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIGS / "redocking_rmsd.svg")
        plt.close(fig)

    times = [r["seconds"] for r in rows if r["seconds"] > 0]
    if times:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.hist(times, bins=40)
        ax.set_xlabel("wall time per ligand (s)")
        ax.set_ylabel("ligands")
        ax.set_title(f"Docking time (median {np.median(times):.0f} s)")
        fig.tight_layout()
        fig.savefig(FIGS / "timing.svg")
        plt.close(fig)

    print(f"\nfigures -> {FIGS}")


def draw_top_candidates(candidates, sdf_path, n=9):
    """Draw the best-scoring candidates as an SVG grid.

    useSVG=True is deliberate: several RDKit pip builds on macOS lack Cairo and
    the default raster path raises RuntimeError.
    """
    if not candidates or not sdf_path.exists():
        return
    wanted = {r["ligand_id"]: r["score"] for r in candidates[:n]}
    mols, legends = [], []
    for mol in Chem.SDMolSupplier(str(sdf_path)):
        if mol is None or not mol.HasProp("record_index"):
            continue
        lig_id = f"cand_{mol.GetProp('record_index')}"
        if lig_id in wanted:
            mols.append(mol)
            legends.append(f"{lig_id}\n{wanted[lig_id]:.2f} kcal/mol")
    if not mols:
        return
    svg = Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(280, 220),
                               legends=legends, useSVG=True)
    text = svg.data if hasattr(svg, "data") else svg
    (FIGS / "top_candidates.svg").write_text(text)
    print(f"structures -> {FIGS / 'top_candidates.svg'}")


# %%
# ---------------------------------------------------------------- summary

def write_summary(rows, benchmark, redock, candidates):
    """Emit a markdown block of the measured numbers, ready to paste into the README."""
    times = [r["seconds"] for r in rows if r["seconds"] > 0]
    lines = ["## Results", "",
             f"Ligands docked: **{len(rows)}** "
             f"(median {np.median(times):.0f} s per ligand)" if times else
             f"Ligands docked: **{len(rows)}**", ""]

    if redock:
        lines += ["### Redocking control", "",
                  "| metric | value |", "| --- | --- |",
                  f"| top pose RMSD to crystal | {redock['top_rmsd']:.2f} A |",
                  f"| best pose RMSD | {redock['best_rmsd']:.2f} A |",
                  f"| criterion (top pose <= {RMSD_SUCCESS} A) | {redock['verdict']} |", ""]

    if benchmark:
        lines += ["### DUD-E EGFR benchmark", "",
                  "| metric | value |", "| --- | --- |",
                  f"| actives / decoys | {len(benchmark['actives'])} / {len(benchmark['decoys'])} |",
                  f"| ROC-AUC | {benchmark['auc']:.3f} |"]
        for fraction, value in benchmark["efs"].items():
            lines.append(f"| EF {fraction:.0%} | {value:.2f} |")
        lines.append("")

    if candidates:
        lines += ["### Top candidates", "",
                  "| rank | ligand | Vina score (kcal/mol) |", "| --- | --- | --- |"]
        for rank, row in enumerate(candidates[:10], 1):
            lines.append(f"| {rank} | {row['ligand_id']} | {row['score']:.2f} |")
        lines.append("")

    (OUT / "summary.md").write_text("\n".join(lines))
    print(f"summary -> {OUT / 'summary.md'}")


# %%
# ---------------------------------------------------------------- main

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = load_results()

    redock = report_redocking(rows)
    benchmark = report_enrichment(rows)
    candidates = report_candidates(rows, benchmark)

    make_figures(rows, benchmark, redock)
    draw_top_candidates(candidates, ROOT / "data" / "top_hits.sdf")
    write_summary(rows, benchmark, redock, candidates)

    if INTERACTIVE:
        plt.show()


if __name__ == "__main__":
    main()
