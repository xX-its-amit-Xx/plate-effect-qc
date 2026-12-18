"""Load the fetched public all-DMSO plates as 16x24 arrays of declared readouts."""
from __future__ import annotations
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# Declared BEFORE looking at any result. Seven well-level means, log-transformed:
READOUTS = [
    "Cells_AreaShape_Area",
    "Nuclei_AreaShape_Area",
    "Cells_Intensity_MeanIntensity_DNA",
    "Cells_Intensity_MeanIntensity_AGP",
    "Cells_Intensity_MeanIntensity_ER",
    "Cells_Intensity_MeanIntensity_Mito",
    "Cells_Intensity_MeanIntensity_RNA",
]


def well_rc(w):
    return ord(w[0]) - 65, int(w[1:]) - 1


def load_plate(path, readouts=READOUTS):
    d = pd.read_parquet(path, columns=["Metadata_Plate", "Metadata_Well"] + readouts)
    rc = d.Metadata_Well.map(well_rc)
    r = np.array([a for a, _ in rc]); c = np.array([b for _, b in rc])
    out = {}
    for k in readouts:
        a = np.full((16, 24), np.nan)
        a[r, c] = np.log(d[k].to_numpy(float).clip(min=1e-9))
        out[k] = a
    return d.Metadata_Plate.iloc[0], out


def load_all(profile_dir=None):
    profile_dir = Path(profile_dir or ROOT / "data" / "profiles")
    man = pd.read_csv(ROOT / "data" / "MANIFEST.tsv", sep="\t").set_index("plate")
    plates = {}
    for f in sorted(profile_dir.glob("*.parquet")):
        name, arrs = load_plate(f)
        plates[name] = {"source": man.loc[name, "source"], "arrays": arrs}
    return plates
