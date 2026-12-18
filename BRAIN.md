# BRAIN: plate-effect-qc (durable why and how; written so a stranger or another model could take over)

## What this is, in three lines
A public, fully reproducible comparison of 16 plate-effect correction methods for high-throughput screening plates.
Ground truth comes from 24 real public all-control (DMSO) plates, plus injected hits and synthetic known artefacts.
Headline: row/column polishing (B-score) is best when hits are scattered but is at chance when many hits share a column.

## Map
```mermaid
flowchart LR
  S3[(JUMP Cell Painting Gallery, CC0)] -->|fetch_data.py + SHA-256| P[data/profiles 24 plates]
  P --> D[data.py: 7 log readouts, 16x24]
  D --> A[A: residual structure]
  D --> B[B: + injected hits]
  Y[synth.py] --> C[C: known artefacts]
  D --> E[D: hits-in-one-column dose]
  A & B & C & E --> R[results/*.csv] --> T[analyze.py tables+figs] --> W[dashboard/build.py]
```

## Decisions (dated, with what was rejected)
- 2026-12-17: ground truth = all-DMSO plates (rejected: PubChem AIDs, because deposited screens rarely carry plate coordinates;
  checked one assay only, so "not found by that check", not "absent").
- 2026-12-17: log-transform readouts first (rejected: raw scale; artefacts are multiplicative).
- 2026-12-17: one_column hits share one sign. First draft used random signs, which cancel in a column mean and made mean-polish
  look robust; caught by reading the table, fixed, everything rerun. Lesson: a scenario can hide the failure it tests.
- 2026-12-17: dropped duplicate `median_polish` (identical to B-score by construction).
- Neutral repo name `plate-effect-qc`; no internal platform names; no colleague names (see HELD-BACK.md and BRIEF.md in the portfolio folder).

## Believed, and on what evidence
- Polish breaks near half a column of same-direction hits (`results/tables/D_column_dose.md`; median breakdown point).
- Correcting a clean plate costs ~0.026 AUROC (synthetic); testing first recovers it (consistent with Dragiev 2011, abstract read).
- Not established: behaviour on biochemical (non-image) assays; real biological hits; why lowrank_svd falls below 0.5 in one case.

## Open questions
Public biochemical screens with plate coordinates (IDR? BBBC? PubChem scan); recent-methods literature sweep at full-text depth;
whether instrument source predicts artefact shape (dashboard by-source card hints yes).

## Vocabulary, pointers
Glossary lives in dashboard/build.py (21 terms). Numbers: results/tables. Method mechanisms: docs/METHODS.md. Run: `make all`.
