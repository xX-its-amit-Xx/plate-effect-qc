"""Recipe 3 - Bring your own screen. CSV with columns plate, well (A01..P24), value.
python cookbook/03_your_own_plates.py my_screen.csv [--log]
Prints, per plate: diagnostics, the recommended method with reasons, and writes corrected scores."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from plateqc import methods as M
from plateqc.io import plates_from_csv
from plateqc.advise import advise

path = sys.argv[1]; plates = plates_from_csv(path, log="--log" in sys.argv); rows = []
for name, y in plates.items():
    m, why = advise(y); print(f"\n{name}: use {m}"); [print("   -", w) for w in why]
    r = M.METHODS[m](y)
    for i, j in zip(*np.where(~np.isnan(r))):
        rows.append((name, f"{chr(65+i)}{j+1:02d}", r[i, j], m))
pd.DataFrame(rows, columns=["plate", "well", "score", "method"]).to_csv("corrected_scores.csv", index=False)
