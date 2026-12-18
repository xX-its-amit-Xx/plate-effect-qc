from __future__ import annotations
import numpy as np
from scipy import stats


def auroc(score, label):
    """Area under ROC from the Mann-Whitney U statistic; score is |corrected score|."""
    s = np.abs(np.asarray(score, float)).ravel(); l = np.asarray(label, bool).ravel()
    ok = ~np.isnan(s); s, l = s[ok], l[ok]
    if l.sum() == 0 or (~l).sum() == 0:
        return np.nan
    r = stats.rankdata(s)
    return float((r[l].sum() - l.sum() * (l.sum() + 1) / 2) / (l.sum() * (~l).sum()))


def auprc(score, label):
    """Average precision (area under precision-recall) for |score| as the hit ranker."""
    s = np.abs(np.asarray(score, float)).ravel(); l = np.asarray(label, bool).ravel()
    ok = ~np.isnan(s); s, l = s[ok], l[ok]
    if l.sum() == 0:
        return np.nan
    o = np.argsort(-s)
    tp = np.cumsum(l[o]); prec = tp / np.arange(1, len(l) + 1)
    return float((prec * l[o]).sum() / l.sum())


def boot_ci(x, n=2000, seed=0, stat=np.nanmean):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    if len(x) == 0:
        return (np.nan, np.nan, np.nan)
    rng = np.random.default_rng(seed)
    b = [stat(x[rng.integers(0, len(x), len(x))]) for _ in range(n)]
    return (float(stat(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)))
