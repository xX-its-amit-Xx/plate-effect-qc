"""Recipe 4 - Reproduce the headline failure on ONE real plate, in 20 lines.
Inject 12 same-direction hits into a single column of a real all-control plate, then rank them."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from plateqc.data import load_all, READOUTS
from plateqc import methods as M, metrics as X

y = load_all()["DMSOC16"]["arrays"][READOUTS[0]]; sig = M.rscale(y)
lab = np.zeros(y.shape, bool); lab[:12, 10] = True
yy = y + np.where(lab, 2.5 * sig, 0.0)
for k in ("raw", "row_median", "b_score", "loess_2d"):
    print(f"{k:12s} AUROC for the 12 injected hits = {X.auroc(M.METHODS[k](yy), lab):.2f}")
