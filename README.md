# Structure-based virtual screening of EGFR inhibitor candidates

Molecular docking of a ligand-based screening shortlist into the ATP site of
the EGFR kinase domain, with a redocking control and a DUD-E benchmark that
test whether the docking setup can be trusted.

**The setup reproduces binding poses but does not rank actives.** The
redocking control places the 4-anilinoquinazoline core 0.52 A from its
crystallographic position, so the binding mode is reproduced; the
whole-molecule RMSD of 3.58 A comes almost entirely from the solvent-exposed
morpholinopropoxy tail. Enrichment over DUD-E decoys is nonetheless weak
(ROC-AUC 0.646, EF 1% = 0.00). Reaching that conclusion took five falsified
hypotheses, and the candidate ranking is reported but not used to prioritise
compounds.

This is the second project in a series. The first ran a ligand-based
similarity screen over the Enamine Screening Collection (~4.7M compounds,
13 GB SDF) against gefitinib and produced the 200-compound shortlist docked
here.

Everything runs on a fanless MacBook Air M2 (8 GB RAM, no discrete GPU).

---

## Motivation

A similarity search answers "which compounds resemble a known inhibitor?". It
says nothing about whether those compounds can occupy the binding site.
Docking adds an orthogonal, structural filter.

The harder question is whether a docking setup deserves to be trusted at all.
A pipeline that runs cleanly can still rank molecules no better than chance,
and a docking score is easy to mistake for evidence. This project therefore
treats validation as the deliverable rather than the scores: the setup has to
reproduce a known crystallographic pose and show enrichment over decoys before
any candidate ranking means anything.

That framing turned out to matter, because the setup failed both tests.

---

## Target

| | |
| --- | --- |
| Target | EGFR kinase domain (UniProt P00533) |
| Structure | PDB 4WKQ, 1.85 A, wild type, ligand `IRE` (gefitinib) |
| Docking box | centre (1.46, 194.21, 20.41), 22.5 x 22.5 x 22.7 A |

4WKQ was chosen over the more frequently cited 2ITY (same complex, 3.42 A)
because it is the same protein with the same co-crystallised ligand at much
higher resolution; 4WKQ lists 2ITY as its molecular-replacement starting
model. Using the gefitinib complex keeps the target consistent with the
reference compound of the ligand-based screen.

---

## Two findings from the input data

### The reference compound leaked into its own hit list

The shortlist contains an exact duplicate of gefitinib at Tanimoto 1.0
(`record_index` 1839964): the Enamine collection contains the reference
compound itself, and the similarity search never excluded the query from its
own results.

Rather than hide it, the duplicate is removed from the candidate set and
reused as the redocking control, which is the natural first validation step
anyway. The best genuine hit is at Tanimoto 0.70, an acrylamide-bearing
quinazoline whose warhead resembles the covalent inhibitor series (afatinib,
osimertinib).

### A modified residue sits inside the binding site

4WKQ contains `CSX A 797`, an S-oxidised Cys797. It is stored as a `HETATM`
record but is covalently part of the chain and appears in the `SITE AC1`
definition of the gefitinib site. The common "delete every HETATM" cleaning
idiom would cut a residue out of the pocket. The pipeline reads `MODRES`
records and keeps anything listed there, discarding waters, the MES buffer
molecule and the sodium ion.

Receptor and ligand atom counts after splitting (2317 and 31) match the
`REMARK 3` and `HET` records of the deposited file exactly.

---

## Results

Run on a MacBook Air M2 (8 GB, fanless), 6 concurrent Vina processes:
**1799 ligands in 254 minutes**. Ligand preparation succeeded for 199/199
candidates and 1599/1600 benchmark compounds; 1797 of 1799 produced a score.

### Redocking control

The crystal ligand was rebuilt from SMILES with its crystallographic geometry
discarded, re-embedded and docked back into its own structure.

| metric | value |
| --- | --- |
| score of top pose | -8.15 kcal/mol |
| whole-molecule RMSD, top pose | 3.58 A |
| **core RMSD, top pose** | **0.52 A** |
| tail RMSD, top pose | 8.54 A |
| best core RMSD among 9 poses | 0.49 A |
| whole-molecule criterion (<= 2.0 A) | FAIL |
| core criterion (<= 2.0 A) | **PASS** |

The two criteria disagree, and the disagreement is the informative part.
Gefitinib has 31 heavy atoms, of which only 17 form the rigid
4-anilinoquinazoline core that makes the hinge hydrogen bond to Met793. The
other 14 form a morpholinopropoxy tail carrying half the molecule's eight
rotatable bonds, which points into solvent in EGFR. Whole-molecule RMSD
weights that tail at 45% of the total while its conformation is neither well
determined by the density nor important for binding.

The top four poses place the core at 0.52, 1.30, 0.49 and 0.56 A. The binding
mode is reproduced; the whole-molecule number was measuring tail entropy.
Both numbers are reported here deliberately: switching metrics after seeing a
result is only defensible if the original stays visible and the criterion is
stated in advance of the claim. Per-pose values are in `results/core_rmsd.csv`.

### DUD-E EGFR benchmark — weak

| metric | value |
| --- | --- |
| actives / decoys | 100 / 1499 |
| mean score, actives | -8.25 kcal/mol |
| mean score, decoys | -7.85 kcal/mol |
| ROC-AUC | 0.646 |
| EF 1% | 0.00 |
| EF 5% | 0.80 |
| EF 10% | 1.00 |

An EF of 0.00 at 1% means not one known active appeared in the top 1% of the
ranking. The two failures are consistent: a setup that cannot reproduce a
known pose has no reason to rank actives correctly.

### Candidate ranking — reported, not used for prioritisation

The best-scoring candidate reached -9.36 kcal/mol, and 15% of candidates scored
at or below the median known active (-8.33). Because the enrichment benchmark
failed, these scores cannot be used to decide which compounds are worth
following up: ranking across different molecules is precisely the task the
benchmark shows is unreliable here. The full ranking is in
`results/candidates_ranked.csv`.

---

## Locating the cause

Five experiments, each designed to eliminate a hypothesis rather than support
one. Four hypotheses were falsified before the actual explanation appeared, and
they are kept here because the eliminations are what make the final conclusion
credible.

### 1. Sampling is not the problem

`03_diagnose_setup.py` redocked the crystal ligand at increasing search effort:

| exhaustiveness | score | RMSD |
| --- | --- | --- |
| 8 | -8.20 | 3.06 A |
| 32 | -8.14 | 3.55 A |
| 32 (different seed) | -8.18 | 3.34 A |
| 64 | -8.14 | 3.55 A |

An eightfold increase in search effort changes nothing. Vina reliably finds
its optimum; that optimum is simply not the crystallographic pose.

### 2. Incomplete structure is not the problem either

4WKQ leaves P-loop residues 721-723 (Gly-Ala-Phe) unmodelled, directly above
the ATP site, plus 747-751. This looked like a strong explanation: Parker et
al. showed that an F723A mutation widens the active-site cleft and increases
gefitinib sensitivity, so Phe723 is a real part of the pocket.

`04_select_structure.py` tested it by running the *same preparation code* over
six gefitinib-bound EGFR structures, so that only the structure varied:

| PDB | structure | gaps near site | burial | score | RMSD |
| --- | --- | --- | --- | --- | --- |
| 2ITZ | 2.60 A, L858R | 0 | 5.7 | -8.05 | 2.84 A |
| 2ITY | 3.42 A, wild type | 0 | 5.1 | -7.91 | 3.53 A |
| 4WKQ | 1.85 A, wild type | 8 | 5.9 | -8.14 | 3.55 A |
| 4I22 | 1.71 A, L858R/T790M/V948R | 3 | 6.3 | -9.14 | 3.68 A |
| 2ITO | 3.25 A, G719S | 0 | 5.9 | -7.92 | 4.13 A |
| 3UG2 | 2.80 A, G719S/T790M | 8 | 4.9 | -7.17 | 7.85 A |

Structures with a fully modelled P-loop (2ITY, 2ITO, 2ITZ) fail as badly as
those without. The hypothesis is refuted. Ligand burial also sits at 4.9-6.3
regardless of structural completeness, which points at the code that processes
all six rather than at any one structure.

### 3. The receptor does not reward the true pose

`05_diagnose_receptor.py` scored the crystallographic pose directly, against a
reference system (PDB 1IEP, Abl kinase with imatinib) prepared by the same
code, whose redocking control reproduces the crystal pose at 0.65 A RMSD:

| | EGFR 4WKQ | reference 1IEP |
| --- | --- | --- |
| native pose, `--score_only` | -7.34 | -12.51 |
| after `--local_only` | -7.37 | -13.25 |
| drift under minimisation | 0.20 A | 0.21 A |
| best freely docked pose | -8.14 at 3.55 A | -12.66 at 0.65 A |

Receptor atom typing is correct in both cases: `OA`, `HD`, `A` and `NA` are all
present, so hydrogen bonding is representable.

The native pose is a stable local minimum in both receptors, but in 4WKQ it is
a *weak* one that free docking beats by 0.8 kcal/mol. The scoring function, on
this receptor, genuinely prefers a displaced pose. This is a receptor
preparation or scoring problem, not a search problem.

A caveat on the burial comparison: imatinib is a type II inhibitor buried in a
DFG-out pocket, while gefitinib is type I with a solvent-exposed
morpholinopropoxy tail. Lower burial for gefitinib is expected, so the 5.9
versus 7.5 gap is suggestive rather than conclusive.

### 4. Two more hypotheses, also eliminated

**Receptor preparation software makes no difference here.** The pipeline uses
Open Babel; the AutoDock project ships its own `mk_prepare_receptor` in Meeko.
Preparing the 1IEP reference both ways and scoring the native pose gives an
identical -12.513 kcal/mol. Vina's scoring function ignores partial charges and
both tools assign equivalent atom types, so swapping the tool cannot move the
result.

**Incomplete side chains matter enormously, but not in this structure.** A
controlled experiment on 1IEP removed every side-chain heavy atom beyond CB
from the 32 residues lining the pocket, simulating what `REMARK 470` describes:

| receptor | native pose score |
| --- | --- |
| intact | -12.51 |
| pocket side chains removed | -6.86 |
| rebuilt with `pdb2pqr` | +15.03 |

The collapse from -12.51 to -6.86 closely matches the magnitude of the EGFR
anomaly, which made this a promising explanation. It does not apply, however:
the residues listed in `REMARK 470` for 4WKQ (713, 716, 720, 734, 736, 737,
754, 756, 757, 758, 784, 785, 804, 867, 872, 875) have **no overlap** with the
`SITE AC1` pocket residues. Every side chain lining the gefitinib site is
fully modelled.

The third row is a warning worth recording: `pdb2pqr` rebuilds side chains
without knowing about the ligand, so it packs them into the empty pocket and
produces a steric clash. Naive repair is worse than the damage.

### 5. Box size and waters: a stable answer, and the clue in it

`06_tune_docking_setup.py` swept box padding (3, 5, 8 A) against water
retention (none, 3.5 A shell, 5.0 A shell) over two seeds, 18 runs in total.

Whole-molecule RMSD of the top pose landed between **3.06 and 3.69 A in every
one of the 18 configurations**. Two secondary effects were clear: retaining
waters improved scores systematically (-7.92 to -8.12 with none, -8.35 to -8.72
with a shell), while box size barely moved the RMSD at all.

That stability was the clue. A setup failing for a structural reason gives
scattered results; a setup returning the same displaced pose every time is
returning something systematic. Combined with the observation that gefitinib
carries a large flexible tail, this motivated decomposing the RMSD by
substructure, which is what `07_core_rmsd.py` does and what resolved the
question.

### Conclusion: docking power, not screening power

The setup has **docking power**: given the right molecule, it reproduces the
crystallographic binding mode to 0.52 A on the core. It lacks **screening
power**: it cannot separate known actives from decoys (ROC-AUC 0.646, EF 1% =
0.00).

These are distinct capabilities and are benchmarked separately in the field,
for instance by the CASF scoring-function benchmarks. Empirical scoring
functions such as Vina's are generally far better at the first than the second,
because ranking one molecule's poses against each other is an easier problem
than comparing scores across chemically different molecules. Nothing about the
pipeline is broken; the limitation sits in the scoring function.

The practical consequence is unchanged: the candidate ranking should not be
used to prioritise compounds for purchase, because prioritisation is exactly
the screening-power task that failed. Poses for individual compounds of
independent interest are worth looking at.

---

## Architecture

```
01_dock_egfr.py         download -> receptor prep -> box -> ligand prep
                        -> timing calibration -> parallel docking (resumable)
02_analyze_docking.py   redocking RMSD -> ROC/EF -> ranked candidates -> figures
03_diagnose_setup.py    structural gaps, pocket burial, sampling adequacy
04_select_structure.py  same prep code over several structures, ranked by RMSD
05_diagnose_receptor.py atom typing, native-pose scoring, local minimisation
06_tune_docking_setup.py sweep of box size and structural water retention
07_core_rmsd.py          core versus solvent-exposed tail RMSD
```

Scripts 01 and 02 are the pipeline. Scripts 03-07 exist because the validation
failed; each isolates, sweeps or re-measures one hypothesis.

### Pipeline detail

1. **Vina binary.** Downloads the official AutoDock Vina 1.2.7 release binary
   for the host platform and drives it through `subprocess`.
2. **Receptor.** Downloads the structure, splits protein from ligand (keeping
   `MODRES` residues, dropping solvent and additives, keeping the first altloc
   only), re-protonates at pH 7.4 and writes a rigid PDBQT.
3. **Box.** Centred on the co-crystallised ligand centroid, sized from its
   extent plus 5 A padding with a 22.5 A floor, derived at runtime rather than
   hard-coded.
4. **Ligands.** The shortlist is 2D, so every molecule gets an ETKDGv3
   conformer with MMFF relaxation before Meeko converts it to PDBQT.
5. **Benchmark.** Downloads the DUD-E EGFR set (542 actives and 35,050 decoys
   in the `*_final.ism` files) and takes a seeded subsample, by default 100
   actives at a 1:15 decoy ratio.
6. **Calibration.** Docks a small sample, measures the real rate and prints an
   extrapolated total before the full run starts.
7. **Docking.** Runs in parallel, appending each result to CSV as it lands.

---

## Design decisions

**Parallelism, unlike project 1.** The ligand-based screen was deliberately
single-threaded and streaming because a 13 GB SDF and an O(n^2) clustering step
made memory the binding constraint. Docking is the opposite: each ligand is
independent and small in RAM, so it is embarrassingly parallel. Each Vina
process is pinned to one core (`--cpu 1`) and several ligands run at once,
which scales better than giving one ligand many cores.

**Two cores are left idle on purpose.** The M2 Air is fanless; saturating all
eight cores triggers throttling that makes the whole run slower. The default is
`cpu_count() - 2`.

**Threads, not processes.** The work happens inside an external binary, which
releases the GIL during `subprocess.run`. A `ThreadPoolExecutor` gets full
parallelism while avoiding the macOS spawn-based pickling that breaks
`multiprocessing` in interactive sessions.

**Resumable.** Each result is flushed to CSV immediately and completed ligand
IDs are skipped on restart. A ligand that fails is recorded with an empty score
rather than killing a multi-hour run.

**SVG figures.** Some RDKit pip builds on macOS ship without Cairo and raise
`RuntimeError` from the default raster path. `useSVG=True` sidesteps it.

**Relative paths in outputs.** Pose paths are stored relative to the project
root, so committed CSVs carry no absolute paths from the machine that ran them.

### Calibration underestimated the run by threefold

Calibration on 5 ligands predicted 1.3 h; the run took 4.2 h. Two causes, both
visible in the log. First, a 5-ligand sample is far too small when per-ligand
time varies by an order of magnitude with rotatable-bond count: measured times
on a single core ranged from 16 s at 3 rotatable bonds to 71 s at 8. Second,
sustained load on a fanless chassis throttles: throughput held near 3 min per
25 ligands for the first 90 minutes, then one 25-ligand block took 12.9 min
around the two-hour mark before partially recovering.

The fix is to stratify the calibration sample by ligand flexibility rather than
drawing it uniformly, and to add a sustained-load margin on any
thermally-limited machine.

---

## Practical constraints

- **`pip install vina` does not work on Apple Silicon.** The PyPI `vina`
  package ships only Linux x86_64 wheels, so pip falls back to building
  Boost.Python from source. The official prebuilt `vina_1.2.7_mac_aarch64`
  binary is used instead. It may need `xattr -cr` and an ad-hoc `codesign`
  before macOS will run it.
- **Meeko does not declare its dependencies.** `meeko` 0.7.1 publishes no
  `requires_dist` metadata, so `pip install meeko` succeeds and then fails at
  import with `ModuleNotFoundError: gemmi`.
- **`conda install openbabel` fails on Python 3.13**; no conda-forge build
  exists above 3.12. `pip install openbabel-wheel` works, but its macOS wheels
  target macOS 14+.
- **RCSB deprecated SDF ligand coordinates** from the ModelServer API, so the
  co-crystallised ligand is parsed directly out of the PDB file.
- **The full DUD-E EGFR set is not laptop-scale.** 35,050 decoys would take
  days; subsampling is what makes the benchmark finish in hours.

---

## Limitations

- **Rigid receptor.** Induced fit is not modelled, and EGFR adopts distinct
  active and inactive kinase conformations.
- **Scoring function accuracy.** Vina scores correlate loosely with measured
  affinity; they are triage signals, not binding free energies.
- **DUD-E decoys are optimistic.** They are property-matched but deliberately
  topologically dissimilar to the actives, so good enrichment would be a
  necessary check rather than proof of prospective performance. DUD-E also
  built its EGFR set around different structures (2rgp, 3bel, 1xkk).
- **Single conformer per ligand.** Vina explores torsions but not ring
  conformations.
- **Protonation is approximate.** One state at pH 7.4; no tautomer or
  charge-state enumeration.
- **No covalent docking.** Several top hits carry acrylamide warheads that
  would react with Cys797 in reality; they are docked non-covalently.

---

## Usage

```bash
pip install -r requirements.txt

# place the shortlist from the ligand-based screening project here
cp /path/to/top_hits.sdf data/

python 01_dock_egfr.py          # asks for confirmation after calibration
python 01_dock_egfr.py --yes    # unattended
python 02_analyze_docking.py

# only needed if the redocking control reports FAIL
python 03_diagnose_setup.py      # sampling, gaps, burial
python 04_select_structure.py    # same prep code over six structures
python 05_diagnose_receptor.py   # atom typing and native-pose scoring
python 06_tune_docking_setup.py  # box size and water sweep
python 07_core_rmsd.py           # core vs tail RMSD decomposition
```

Both pipeline scripts are cell-partitioned with `# %%` for the VS Code
Interactive Window and never block on a plot window in terminal mode.

Key settings sit at the top of `01_dock_egfr.py`: `PDB_ID` selects the target
structure, `N_ACTIVES` and `DECOY_RATIO` control benchmark size,
`EXHAUSTIVENESS` trades accuracy against time, and `N_WORKERS` controls
parallelism. Changing `PDB_ID` requires deleting `work/` and `results/`, since
resume would otherwise reuse results from the previous target.

## Output

```
results/docking_results.csv    every ligand: set, score, wall time, pose file
results/candidates_ranked.csv  candidates sorted by score
results/summary.md             measured metrics as markdown
results/poses/                 docked poses (PDBQT, multi-model)
figures/roc_curve.svg          benchmark ROC
figures/score_distributions.svg
figures/redocking_rmsd.svg
figures/top_candidates.svg
figures/timing.svg
```

---

## What I would do next

Screening power is the gap, so the next steps target ranking rather than pose
generation:

1. **Rescore retained poses with a second function** and keep only compounds
   that rank well under both. Consensus scoring is the standard first response
   to weak enrichment and needs no new docking.
2. **Re-run the benchmark with the water shell**, which improved scores by
   0.4-0.6 kcal/mol in the sweep but was never tested for its effect on
   enrichment, only on pose accuracy.
3. **Ensemble docking** across several EGFR conformations, since a rigid
   receptor cannot represent a kinase that moves between active and inactive
   states.

Each would need its own validation run; none should be assumed to help.

## References

- Trott & Olson, *J. Comput. Chem.* 2010 — AutoDock Vina
- Eberhardt et al., *J. Chem. Inf. Model.* 2021 — Vina 1.2 and Meeko
- Mysinger et al., *J. Med. Chem.* 2012 — DUD-E
- Yun et al., *Cancer Cell* 2007 — EGFR kinase inhibitor complexes (2ITY, 2ITO, 2ITZ)
- Parker et al., *PLoS One* 2012 — EGFR G719S/T790M and the F723A cleft effect

## License

MIT
