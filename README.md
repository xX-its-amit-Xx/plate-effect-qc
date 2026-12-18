# plate-effect-qc

**Fix the invisible mistakes in a drug-screening plate before you trust a single "hit".**

> Built from public data only. A public reimplementation of a *kind* of analysis (primary-screen quality control).
> Not affiliated with or endorsed by any employer; no proprietary data, targets, compounds or code are included.

## Why this exists (the purpose, in plain words)
Testing a molecule in the lab is slow and expensive. Computing on the results we already have is cheap. So the
aim of this whole portfolio is **generalisable analytics that squeeze the most learning out of sparse
experimental data, so fewer experiments are needed.** This is the first and most basic step of that chain:
before any model or any hit-picking, make sure the numbers coming off the robot are not lying to you.

## The 60-second version
A screening plate is a tray of 384 tiny wells (16 rows x 24 columns). Each well gets one chemical and a
reading. You want to know which chemicals *do* something. But trays are not perfect: the outer wells
evaporate faster, a pipette channel can be slightly off, one side of the plate can be warmer. These errors
shift **whole rows, whole columns, edges or smooth patches** and look exactly like real hits.

We took **24 real public plates in which every well holds the same harmless control (DMSO, the solvent)**.
On such a plate nothing is a real hit, so *any* pattern is an error. Then we compared 16 correction methods.

| What we found | Number (real data) |
|---|---|
| Raw plates have strong spatial structure (Moran's I, 0 = none) | **0.38** [0.35, 0.41] |
| Row/column polishing (the standard "B-score") cuts it to | **0.07** [0.06, 0.09] |
| Polish, then smooth-surface fit, cuts it to | **0.03** [0.02, 0.04] |
| Plate-readouts still showing significant structure (permutation p < 0.05): raw / B-score / polish+LOESS | **96 % / 55 % / 29 %** of 168 |
| Finding injected hits (AUROC, hits scattered, 2.5 sd): raw / B-score / LOESS | **0.916 / 0.961 / 0.960** |
| **...but if many hits share one column** (AUROC): raw / B-score / LOESS | **0.918 / 0.501 / 0.953** |

The last row is the headline. The most popular correction **deletes real hits** when they cluster in a
row or column (for example a chemical series laid out by column). With 12 of 16 wells in a column being hits,
B-score ranks them at 0.68 AUROC (0.5 is a coin flip); with all 16, 0.57. Smooth-surface (LOESS) correction
keeps 0.95. *Why:* the method estimates "the column's normal level" with the median, and a median can only
ignore up to half of the values being unusual. Past that, the hits *become* the column's normal and are
subtracted away (full explanation: [docs/METHODS.md](docs/METHODS.md)).

![what each method does to one real plate](results/figures/example_plate.png)

## What is in the box
| Path | What |
|---|---|
| `src/plateqc/methods.py` | 16 correction methods (raw, z, robust z, mean/median/trimmed centring, rank-normal, row, column, row+column, median polish / B-score, conditional polish, LOESS, cosine-surface, low-rank SVD, polish+LOESS, well-position stack) |
| `src/plateqc/diagnostics.py` | Moran's I (with permutation test), row+column variance share, edge effect |
| `src/plateqc/synth.py` | generator of plates with a *known* artefact (rows, columns, edge, gradient, blob...) |
| `scripts/` | fetch data with checksums, run benchmarks, analyse, column-dose experiment |
| `cookbook/` | four runnable recipes (diagnose, compare, your own screen, the failure) |
| `results/` | every table (`tables/`) and figure (`figures/`) the README quotes |
| `docs/` | [METHODS](docs/METHODS.md) (mechanism of each method), [PIPELINE](docs/PIPELINE.md) (every stage of a primary screen), [LITERATURE](docs/LITERATURE.md), [FINDINGS](docs/FINDINGS.md) |
| `DATA.md`, `HELD-BACK.md` | where the data comes from; what was deliberately left out |

## Reproduce it (one command)
```bash
pip install -r requirements.txt   # Python 3.14 used; 3.11+ should work
make all                          # fetch (≈310 MB), test, benchmark (≈3 min), analyse
```
Everything is seeded; reruns give identical numbers. Data are fetched by script and checked against the
SHA-256 sums in `data/MANIFEST.tsv`.

## Cookbook (real examples)
```bash
python cookbook/01_diagnose_a_plate.py             # Is there an effect? Moran's I, p-value
python cookbook/02_correct_and_compare.py          # every method on one real plate
python cookbook/03_your_own_plates.py screen.csv   # your CSV: plate, well, value -> advice + corrected scores
python cookbook/04_when_polish_fails.py            # the headline failure in 20 lines
```

## How the evaluation works (rigour, briefly)
* **Three kinds of truth.** (A) real all-control plates: any structure left is error; (B) the same real plates
  plus *injected* hits of known size and position, so we know which wells are hits; (C) synthetic plates with a
  known artefact of known strength, for failure modes the public plates do not happen to show.
* **Declared before looking:** 7 readouts (listed in `src/plateqc/data.py`), log-transformed; metrics AUROC
  (can the method rank true hits above non-hits?) and Moran's I; 3 effect sizes; 2 hit placements.
* **Intervals** are percentile bootstraps over plate-readouts (never over wells, which are not independent).
* **Negative controls:** the clean synthetic plate (a correction should not hurt) and rank-normalisation
  (should not fix spatial structure, and does not: Moran's I 0.40).

## Limits, stated plainly
* **Real artefacts, injected hits.** Real hit biology is not reproduced; hit sizes and fractions are our choice.
* **One assay type.** Image-based (Cell Painting) well averages from three public sources, not a biochemical
  absorbance assay; conclusions about *which* method wins were checked on synthetic artefacts too, but other
  assay types may differ. Public single-readout screens with plate coordinates are scarce; adding one is the
  best next step.
* **Not every method is in here.** Methods we reimplemented are described in the literature in more detail than
  we replicated; ours are *in the spirit of* the cited ideas, not the authors' code. See [LITERATURE](docs/LITERATURE.md).
* **No method reaches zero structure:** even the best leaves significant Moran's I on 29 % of plate-readouts.
* A rule-of-thumb chooser (`plateqc.advise`) encodes the findings, and is deliberately simple.

## Dashboard
Browse the results, the mechanisms and the "what if" without installing anything: see `dashboard/` (open
`dashboard/index.html`) — deployed link in [DASHBOARD.md](DASHBOARD.md).

## Licence and credit
Code: MIT. Data: JUMP-Cell Painting consortium (public, CC0 per the dataset's licence; see DATA.md);
please cite Chandrasekaran et al. 2024, [10.1038/s41592-024-02241-6](https://doi.org/10.1038/s41592-024-02241-6).
