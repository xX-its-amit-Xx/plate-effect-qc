"""Run the three benchmarks. One command: python scripts/run_benchmarks.py [--quick]

A  real_diag    : 24 real all-DMSO plates x 7 declared readouts x every method.
                  Ground truth = every well is the same control, so ANY structure left is artefact.
                  Reports Moran's I, row/column R^2, edge effect, and the false-flag rate at |score|>3.
B  real_spikein : same real plates (real artefacts) + injected hits of known size -> AUROC / AUPRC.
C  synthetic    : known artefact families x strengths x hit scenarios -> AUROC / AUPRC / Moran's I.
Outputs go to results/*.csv. Everything is seeded; rerunning gives identical numbers.
"""
import argparse, sys, itertools
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from plateqc import methods as M, diagnostics as D, synth as S, metrics as X
from plateqc.data import load_all, READOUTS

OUT = ROOT / "results"; OUT.mkdir(exist_ok=True)
ALL = list(M.METHODS)


def apply_all(y, stack=None):
    out = {k: f(y) for k, f in M.METHODS.items()}
    if stack is not None:
        out["well_stack"] = M.well_stack(y, stack)
    return out


def job_real(args):
    plate, source, readout, y, stack = args
    rows = []
    for k, r in apply_all(y, stack).items():
        rows.append(dict(plate=plate, source=source, readout=readout, method=k,
                         morans_i=D.morans_i(r), row_col_r2=D.row_col_r2(r), edge=D.edge_effect(r),
                         flag3=float(np.nanmean(np.abs(r) > 3)), sd_ratio=float(np.nanstd(r))))
    return rows


def job_spike(args):
    plate, source, readout, y, stack, seed, eff, scen = args
    sig = M.rscale(y)
    rng = np.random.default_rng(seed)
    d, lab = S.hits(rng, 19, eff * sig, scen)       # 19 of 384 wells ~ 5 %
    yy = y + d
    rows = []
    for k, r in apply_all(yy, stack).items():
        rows.append(dict(plate=plate, source=source, readout=readout, seed=seed, effect=eff, scenario=scen,
                         method=k, auroc=X.auroc(r, lab), auprc=X.auprc(r, lab)))
    return rows


def job_synth(args):
    kind, strength, seed, eff, scen = args
    y, a, lab = S.make_plate(kind, strength, seed, 19, eff, scen)
    rows = []
    for k, r in apply_all(y).items():
        rows.append(dict(kind=kind, strength=strength, seed=seed, effect=eff, scenario=scen, method=k,
                         auroc=X.auroc(r, lab), auprc=X.auprc(r, lab), morans_i=D.morans_i(r),
                         row_col_r2=D.row_col_r2(r)))
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=3)  # house rule: stay small
    a = ap.parse_args()
    plates = load_all()
    seeds_real = 2 if a.quick else 4
    seeds_syn = 10 if a.quick else 50
    # reference stacks for well_stack: other plates of the SAME source (leave-one-plate-out)
    jobs = []
    for pn, v in plates.items():
        for ro in READOUTS:
            others = [w["arrays"][ro] for q, w in plates.items() if q != pn and w["source"] == v["source"]]
            jobs.append((pn, v["source"], ro, v["arrays"][ro], np.stack(others)))
    with ProcessPoolExecutor(a.workers) as ex:
        rows = [r for rr in ex.map(job_real, jobs, chunksize=8) for r in rr]
        pd.DataFrame(rows).to_csv(OUT / "real_diag.csv", index=False); print("A done", len(rows))
        sj = [j + (s, e, sc) for j in jobs for s, e, sc in itertools.product(
            range(seeds_real), (1.5, 2.5, 4.0), ("random", "one_column"))]
        rows = [r for rr in ex.map(job_spike, sj, chunksize=16) for r in rr]
        pd.DataFrame(rows).to_csv(OUT / "real_spikein.csv", index=False); print("B done", len(rows))
        cj = [(k, st, 1000 + s, e, sc) for k in S.FAILURES for st in (1.0, 2.0) for s in range(seeds_syn)
              for e in (2.5,) for sc in ("random", "one_column")]
        rows = [r for rr in ex.map(job_synth, cj, chunksize=16) for r in rr]
        pd.DataFrame(rows).to_csv(OUT / "synthetic.csv", index=False); print("C done", len(rows))


if __name__ == "__main__":
    main()
