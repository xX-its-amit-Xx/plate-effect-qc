"""Read plates from your own file. Long format: columns plate, well (A01..P24), value."""
import numpy as np, pandas as pd


def plates_from_csv(path, plate_col="plate", well_col="well", value_col="value", log=False):
    d = pd.read_csv(path)
    out = {}
    for p, g in d.groupby(plate_col):
        rr = g[well_col].str[0].map(lambda c: ord(c.upper()) - 65).to_numpy()
        cc = g[well_col].str[1:].astype(int).to_numpy() - 1
        a = np.full((rr.max() + 1 if rr.max() >= 15 else 16, max(cc.max() + 1, 24) if cc.max() >= 12 else 12), np.nan)
        a[rr, cc] = np.log(g[value_col].to_numpy(float)) if log else g[value_col].to_numpy(float)
        out[p] = a
    return out
