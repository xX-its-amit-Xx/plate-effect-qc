"""Experiment D: how many same-direction hits in ONE column does it take to break polishing?
Real all-DMSO plates + k injected hits (effect 2.5 robust sd, all one direction) in a single column,
plus 19-k hits scattered at random elsewhere (so every plate carries 19 hits). AUROC per method.
python scripts/run_column_dose.py  -> results/column_dose.csv + results/figures/D_column_dose.png"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT / "src"))
from plateqc import methods as M, metrics as X
from plateqc.data import load_all, READOUTS

P = load_all(); rows = []
use = ["raw", "row_col_median", "b_score", "conditional_polish", "loess_2d", "row_median", "col_median"]
for pn, v in P.items():
    for ro in READOUTS:
        y = v["arrays"][ro]; sig = M.rscale(y)
        for k in (0, 1, 2, 4, 8, 12, 16):
            for seed in range(3):
                rng = np.random.default_rng(seed + 100 * k)
                lab = np.zeros((16, 24), bool); c = rng.integers(2, 22)
                if k:
                    lab[rng.choice(16, k, replace=False), c] = True
                rest = np.flatnonzero(~lab.ravel()); extra = rng.choice(rest[(rest % 24) != c], 19 - k, replace=False)
                lab.ravel()[extra] = True
                d = np.where(lab, 2.5 * sig, 0.0)
                scattered = lab.copy(); scattered[:, c] = False
                d[scattered] *= rng.choice([-1, 1], size=scattered.sum())  # scattered hits: mixed signs
                for m in use:
                    rows.append(dict(plate=pn, readout=ro, k=k, seed=seed, method=m,
                                     auroc=X.auroc(M.METHODS[m](y + d), lab)))
df = pd.DataFrame(rows); df.to_csv(ROOT / "results" / "column_dose.csv", index=False)
g = df.groupby(["k", "method"]).auroc.mean().unstack("method")
(ROOT / "results" / "tables" / "D_column_dose.md").write_text(g.round(3).to_string(), encoding="utf-8")
print(g.round(3))
fig, ax = plt.subplots(figsize=(7, 4.5))
for m in use:
    ax.plot(g.index, g[m], marker="o", label=m)
ax.axhline(.5, ls=":", c="k"); ax.set_xlabel("hits sharing ONE column (of 19 hits per plate)"); ax.set_ylabel("AUROC (real plates, 95 plate-readouts x seeds)")
ax.legend(fontsize=7); ax.set_title("Polishing breaks as hits crowd into one column")
plt.tight_layout(); plt.savefig(ROOT / "results" / "figures" / "D_column_dose.png", dpi=140)
