"""Turn results/*.csv into the tables (results/tables/*.md, *.csv) and figures (results/figures/*.png).
Confidence intervals: percentile bootstrap (2000 resamples) over PLATE-READOUT units (real data) or
over seeds (synthetic), never over wells (wells within a plate are not independent)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from plateqc import methods as M, diagnostics as D, metrics as X
from plateqc.data import load_all, READOUTS

R = ROOT / "results"; T = R / "tables"; F = R / "figures"; T.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
rng = np.random.default_rng(0)


def ci(x):
    m, lo, hi = X.boot_ci(x, n=2000)
    return f"{m:.3f} [{lo:.3f}, {hi:.3f}]"


def to_md(df):
    df = df.copy(); df.columns = [str(c) for c in df.columns]
    head = [df.index.name or ""] + list(df.columns)
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for i, r in df.iterrows():
        lines.append("| " + " | ".join([str(i)] + [str(v) for v in r.values]) + " |")
    return "\n".join(lines) + "\n"


def md(df, path):
    df.to_csv(path.parent / (path.name + ".csv"))
    (path.parent / (path.name + ".md")).write_text(to_md(df), encoding="utf-8")


# ---- A. real DMSO plates: residual structure
d = pd.read_csv(R / "real_diag.csv")
g = d.groupby("method")
tabA = pd.DataFrame({
    "Moran's I (median [95% CI])": g.morans_i.apply(lambda s: ci(s)),
    "row+col R2": g.row_col_r2.apply(lambda s: ci(s)),
    "edge effect (sd)": g.edge.median().round(3),
    "wells flagged at |score|>3": (g.flag3.mean() * 100).round(2).astype(str) + " %",
})
tabA["_o"] = g.morans_i.median(); tabA = tabA.sort_values("_o").drop(columns="_o")
md(tabA, T / "A_real_dmso_residual_structure")

# permutation-test share: how many plate-readouts still show significant spatial structure?
P = load_all(); pick = ["raw", "b_score", "loess_2d", "polish_then_loess", "row_col_median", "dct_surface"]
cnt = {m: [] for m in pick}
for pn, v in P.items():
    for ro in READOUTS:
        y = v["arrays"][ro]
        for m in pick:
            cnt[m].append(D.morans_i(M.METHODS[m](y), n_perm=199, rng=np.random.default_rng(1))[2] < 0.05)
tabP = pd.Series({m: f"{100*np.mean(v):.0f} % of {len(v)}" for m, v in cnt.items()}, name="plate-readouts with Moran p<0.05")
md(tabP.to_frame(), T / "A2_moran_permutation_significant")

# ---- B. spike-in on real plates, paired differences
s = pd.read_csv(R / "real_spikein.csv")
unit = ["plate", "readout"]
rows = []
for (sc, ef), sub in s.groupby(["scenario", "effect"]):
    pv = sub.groupby(unit + ["method"]).auroc.mean().unstack("method")  # mean over seeds -> one value per unit
    for m in pv.columns:
        diff_raw = (pv[m] - pv["raw"]).to_numpy(); diff_b = (pv[m] - pv["b_score"]).to_numpy()
        rows.append(dict(scenario=sc, effect=ef, method=m, auroc=ci(pv[m]),
                         d_vs_raw=ci(diff_raw), d_vs_bscore=ci(diff_b), _m=pv[m].mean()))
tabB = pd.DataFrame(rows)
for (sc, ef), sub in tabB.groupby(["scenario", "effect"]):
    md(sub.sort_values("_m", ascending=False).drop(columns="_m").set_index("method"),
       T / f"B_spikein_{sc}_effect{ef}")
mean = s.groupby(["scenario", "effect", "method"]).auroc.mean().unstack(["scenario", "effect"]).round(3)
md(mean.sort_values(("random", 2.5), ascending=False), T / "B_spikein_overview")

# ---- C. synthetic failure modes
y = pd.read_csv(R / "synthetic.csv")
for sc in ("random", "one_column"):
    for st in (1.0, 2.0):
        sub = y[(y.scenario == sc) & (y.strength == st)]
        md(sub.groupby(["method", "kind"]).auroc.mean().unstack("kind").round(3), T / f"C_synth_auroc_{sc}_strength{st}")
win = (y[(y.strength == 2.0)].groupby(["scenario", "kind", "method"]).auroc.mean().reset_index()
       .sort_values("auroc", ascending=False).groupby(["scenario", "kind"]).head(3))
win.to_csv(T / "C_winners_top3.csv", index=False)

# ---- figures
order = list(tabA.index)
fig, ax = plt.subplots(figsize=(7, 5))
med = d.groupby("method").morans_i.median().reindex(order)
lo = d.groupby("method").morans_i.quantile(.25).reindex(order); hi = d.groupby("method").morans_i.quantile(.75).reindex(order)
ax.barh(order, med, xerr=[med - lo, hi - med], color="#4c78a8"); ax.invert_yaxis()
ax.set_xlabel("Moran's I of what is left on real all-control plates (median, IQR)"); ax.set_title("Lower = less leftover spatial structure")
plt.tight_layout(); plt.savefig(F / "A_morans_i_real_dmso.png", dpi=140); plt.close()

for sc, ef in (("random", 2.5), ("one_column", 2.5)):
    sub = s[(s.scenario == sc) & (s.effect == ef)].groupby(unit + ["method"]).auroc.mean().unstack("method")
    o = sub.mean().sort_values().index
    fig, ax = plt.subplots(figsize=(7, 5))
    m = sub.mean()[o]; e = np.array([[m[k] - X.boot_ci(sub[k].to_numpy(), 500)[1], X.boot_ci(sub[k].to_numpy(), 500)[2] - m[k]] for k in o]).T
    ax.barh(list(o), m, xerr=e, color="#59a14f"); ax.set_xlim(0.7, 1.0)
    ax.set_xlabel("AUROC for finding injected hits (real plate artefacts, 95% CI)")
    ax.set_title(f"Hit recovery, hits placed {'at random' if sc=='random' else 'all in ONE column'}, effect {ef} sd")
    plt.tight_layout(); plt.savefig(F / f"B_auroc_{sc}.png", dpi=140); plt.close()

k = y[(y.strength == 2.0) & (y.scenario == "random")].groupby(["method", "kind"]).auroc.mean().unstack("kind")
k = k.loc[k.mean(axis=1).sort_values(ascending=False).index]
fig, ax = plt.subplots(figsize=(8, 5.5)); im = ax.imshow(k.values, vmin=0.6, vmax=1, cmap="viridis", aspect="auto")
ax.set_xticks(range(k.shape[1]), k.columns, rotation=30, ha="right"); ax.set_yticks(range(k.shape[0]), k.index)
for i in range(k.shape[0]):
    for j in range(k.shape[1]):
        ax.text(j, i, f"{k.values[i,j]:.2f}", ha="center", va="center", fontsize=7, color="w" if k.values[i, j] < .85 else "k")
plt.colorbar(im, label="AUROC"); ax.set_title("Which method wins on which failure mode (synthetic, strength 2 sd, random hits)")
plt.tight_layout(); plt.savefig(F / "C_method_by_failure.png", dpi=140); plt.close()

# example plate: what each method does to one real plate
pn = max(P, key=lambda p: D.morans_i(P[p]["arrays"][READOUTS[0]]))
yv = P[pn]["arrays"][READOUTS[0]]
ms = ["raw", "row_col_median", "loess_2d", "polish_then_loess"]
fig, axs = plt.subplots(1, 4, figsize=(15, 3.2))
for a_, m in zip(axs, ms):
    r = M.METHODS[m](yv); im = a_.imshow(np.clip(r, -4, 4), cmap="RdBu_r", vmin=-4, vmax=4)
    a_.set_title(f"{m}\nMoran I={D.morans_i(r):.2f}"); a_.set_xticks([]); a_.set_yticks([])
plt.colorbar(im, ax=axs, shrink=.8, label="robust z"); plt.suptitle(f"One real all-DMSO plate ({pn}, {READOUTS[0]}): every well is the same control")
plt.savefig(F / "example_plate.png", dpi=140, bbox_inches="tight"); plt.close()
print("ok", pn)
