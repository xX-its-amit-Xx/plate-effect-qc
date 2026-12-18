"""Recipe 1 - Is there a plate effect? (real public plate, no setup beyond `make data`)
python cookbook/01_diagnose_a_plate.py [plate_name]"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from plateqc.data import load_all, READOUTS
from plateqc import diagnostics as D

P = load_all(); name = sys.argv[1] if len(sys.argv) > 1 else "ADMJUM021"
y = P[name]["arrays"][READOUTS[0]]
I, z, p = D.morans_i(y, n_perm=999)
print(f"plate {name} / {READOUTS[0]} (every well holds the same negative control)")
print(f"  Moran's I = {I:.3f}  z = {z:.1f}  permutation p = {p:.4f}   (0 = no spatial structure)")
print(f"  row+column share of variance = {D.row_col_r2(y):.2f}   (pure chance for 16x24 = {D.chance_row_col_r2(y.shape):.2f})")
print(f"  edge ring minus interior = {D.edge_effect(y):+.2f} robust sd")
