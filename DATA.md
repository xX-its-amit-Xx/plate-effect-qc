# Data

All data are public and fetched by `python scripts/fetch_data.py` (no sign-in, no credentials).

| What | Where | Licence | Size | Fetched by |
|---|---|---|---|---|
| 24 well-level profile files of all-DMSO 384-well plates (8 each from JUMP `source_3`, `source_5`, `source_10`) | `s3://cellpainting-gallery/cpg0016-jump/<source>/workspace/profiles/...` (public bucket `https://cellpainting-gallery.s3.amazonaws.com`) | CC0 1.0 (AWS Open Data registry entry for the Cell Painting Gallery; the JUMP repo asks that the publication be cited) | ≈ 13 MB each, 309 MB | `scripts/fetch_data.py` |
| Plate map metadata (`plate.csv.gz`, `well.csv.gz`, `perturbation_control.csv`) | https://github.com/jump-cellpainting/datasets (`metadata/`) | as above | ≈ 6 MB | same script |
| Checksums | `data/MANIFEST.tsv` (plate, bytes, SHA-256, URL) | — | tiny | committed; the fetch script refuses a file whose SHA-256 differs |

**Why these plates.** The JUMP metadata marks plates of type `DMSO`: every one of the 384 wells holds the same
negative control, so structure in a readout is error by construction. Plates were chosen deterministically
(evenly spaced through the sorted list per source), not by looking at their artefacts.

**Readouts (declared up front):** `Cells_AreaShape_Area`, `Nuclei_AreaShape_Area`,
`Cells_Intensity_MeanIntensity_{DNA,AGP,ER,Mito,RNA}`, natural log.

**Where else public data live (searched; not used here).**
| Place | Result of this search |
|---|---|
| PubChem BioAssay (REST) | reachable; deposited screens rarely carry plate/row/column coordinates — **not found by** a check of one assay description (AID 1030) only; a systematic scan was not done |
| ChEMBL, BindingDB | hold activity values, not plate positions |
| IDR / BioImage Archive, BBBC | image screens with plate layouts exist; not fetched in this version |
| Cell Painting Gallery, other JUMP plates (compound/ORF/CRISPR plate types) | available; only DMSO plates used because they give assumption-free truth |

**Pick this up from nothing:** `pip install -r requirements.txt && make all`. Data regenerate from the sources
above; nothing in this repo needs a private store.
