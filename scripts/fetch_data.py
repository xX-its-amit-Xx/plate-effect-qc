"""Fetch public JUMP Cell Painting (cpg0016) all-DMSO plates + plate-map metadata.

All data are public (Cell Painting Gallery on AWS S3, no sign-in; JUMP metadata on GitHub).
Every plate in a DMSO-only plate holds the SAME negative control in all 384 wells, so any
spatial pattern in a readout is a plate artefact, not biology. That gives a real-data
ground truth for plate-effect correction that needs no proprietary screen.

Usage: python scripts/fetch_data.py [--per-source 8] [--sources source_3 source_5 source_10]
Writes data/profiles/<plate>.parquet and data/MANIFEST.tsv (plate, bytes, sha256, url).
"""
import argparse, hashlib, re, sys, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

BUCKET = "https://cellpainting-gallery.s3.amazonaws.com"
UA = {"User-Agent": "plate-effect-qc-research-client"}
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
META = "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/"


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()


def find_key(source, plate):
    """Locate profiles/<batch>/<plate>/<plate>.parquet under the source prefix."""
    for base in (f"cpg0016-jump/{source}/workspace/profiles/",):
        # list recursively by plate name (key suffix search over batches)
        r = get(f"{BUCKET}/?list-type=2&prefix={base}&delimiter=/")
        ns = {"s": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for cp in ET.fromstring(r).findall("s:CommonPrefixes/s:Prefix", ns):
            k = f"{cp.text}{plate}/{plate}.parquet"
            r2 = get(f"{BUCKET}/?list-type=2&prefix={k}")
            if "<Key>" in r2.decode():
                return k
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-source", type=int, default=8)
    ap.add_argument("--sources", nargs="+", default=["source_3", "source_5", "source_10"])
    a = ap.parse_args()
    (DATA / "profiles").mkdir(parents=True, exist_ok=True)
    for f in ("plate.csv.gz", "well.csv.gz", "perturbation_control.csv"):
        if not (DATA / f).exists():
            (DATA / f).write_bytes(get(META + f))
    plates = pd.read_csv(DATA / "plate.csv.gz")
    dm = plates[plates.Metadata_PlateType == "DMSO"].sort_values(["Metadata_Source", "Metadata_Plate"])
    rows = []
    pinned = {}
    if (DATA / "MANIFEST.tsv").exists():   # committed checksums: refuse silently-changed data
        pinned = pd.read_csv(DATA / "MANIFEST.tsv", sep="\t").set_index("plate").sha256.to_dict()
    for s in a.sources:
        # spread picks across batches rather than taking the first N (deterministic)
        d = dm[dm.Metadata_Source == s]
        step = max(1, len(d) // a.per_source)
        for _, r in d.iloc[::step].head(a.per_source).iterrows():
            p = r.Metadata_Plate
            out = DATA / "profiles" / f"{p}.parquet"
            key = find_key(s, p)
            if key is None:
                print("not found", s, p, file=sys.stderr); continue
            if not out.exists():
                out.write_bytes(get(f"{BUCKET}/{key}"))
            h = hashlib.sha256(out.read_bytes()).hexdigest()
            if p in pinned and pinned[p] != h:
                sys.exit(f"CHECKSUM MISMATCH for {p}: pinned {pinned[p][:12]} got {h[:12]}")
            rows.append((s, p, r.Metadata_Batch, out.stat().st_size, h, f"{BUCKET}/{key}"))
            print("ok", s, p, out.stat().st_size)
    pd.DataFrame(rows, columns=["source", "plate", "batch", "bytes", "sha256", "url"]).to_csv(
        DATA / "MANIFEST.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
