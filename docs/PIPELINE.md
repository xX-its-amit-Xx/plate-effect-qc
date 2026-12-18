# Every stage of a primary screen, and where plate-effect QC sits

A **primary screen** tests a large library of chemicals (often 10^5 - 10^6) once each, to find a few hundred
"hits" worth following up. For each stage: what goes in, what comes out, how it is usually done, the best
current practice, and where it is heading. Items marked *(not benchmarked here)* are described from general
knowledge of the field, not from experiments in this repo, and carry no citation until a source is opened.

| # | Stage | Input | Output | Typical | Better / newer | Future |
|---|---|---|---|---|---|---|
| 1 | Assay design | biology question | a readout that separates positive from negative controls | single-readout plate assays | image-based profiling (Cell Painting) keeps thousands of features (Chandrasekaran 2024) | readouts rich enough to infer mechanism, not just activity |
| 2 | Plate layout | library, controls | which compound/control goes in which well | controls in outer columns | scatter controls across the plate so the artefact is *estimable* | layouts optimised for artefact estimation (our `run_column_dose` shows why: a fitted surface needs controls everywhere) |
| 3 | Acquisition | plates | raw reads / images | one reader | randomised plate order | closed-loop QC while the screen runs |
| 4 | Feature extraction *(not benchmarked)* | images | per-well numbers | CellProfiler | learned embeddings | see the segmentation repo in this portfolio |
| 5 | **Plate-effect QC (this repo)** | per-well numbers | corrected scores | B-score, or nothing | test first (Dragiev 2011), then choose by failure mode; smooth-surface when hits may cluster | learn the artefact from many plates + controls jointly (our `well_stack` is a first step; it helped only partly here) |
| 6 | Control QC | control wells | Z' factor, signal window per plate | Z' > 0.5 gate *(not benchmarked)* | per-plate drift plots | automatic plate rejection |
| 7 | Normalisation to controls | scores + controls | percent-of-control values | (value - neg)/(pos - neg) | robust versions | |
| 8 | Hit calling | scores | hit list | threshold at 3 MAD | rank-based with false-discovery control | model-based with prior hit rates |
| 9 | Toxicity / nuisance filtering | hits | hits without promiscuous, cytotoxic or assay-interfering compounds | filters, counter-screens | learned liability models | see the diverse-selection repo |
| 10 | Confirmation, dose-response | hits | potency per hit | re-test | | |

**Why this stage first.** Every later stage inherits its errors. A row artefact that survives into hit
calling becomes false leads in stage 10; a correction that deletes a real hit series (this repo's headline)
never gets a second chance, because nobody re-tests what was never called.
