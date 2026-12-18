"""Recipe 2 - Apply every method to one plate and see what each leaves behind.
python cookbook/02_correct_and_compare.py [plate_name]"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from plateqc.data import load_all, READOUTS
from plateqc import methods as M, diagnostics as D

P = load_all(); name = sys.argv[1] if len(sys.argv) > 1 else "Dest210622-142653"
y = P[name]["arrays"][READOUTS[2]]
print(f"{name} / {READOUTS[2]}\n{'method':20s} MoranI  rowcolR2  flagged@|3|")
for k, f in M.METHODS.items():
    r = f(y); print(f"{k:20s} {D.morans_i(r):6.3f}  {D.row_col_r2(r):7.3f}  {(abs(r) > 3).mean()*100:5.1f}%")
