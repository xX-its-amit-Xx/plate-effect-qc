"""Diagnostics that say whether a plate still has a spatial/row/column artefact."""
from __future__ import annotations
import numpy as np


def _queen_weights(shape):
    R, C = shape
    n = R * C
    W = np.zeros((n, n))
    for r in range(R):
        for c in range(C):
            i = r * C + c
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    if (dr or dc) and 0 <= r + dr < R and 0 <= c + dc < C:
                        W[i, (r + dr) * C + c + dc] = 1
    return W / W.sum(1, keepdims=True)  # row-standardised


_WCACHE = {}


def morans_i(x, n_perm=0, rng=None):
    """Moran's I of a plate with queen-contiguity weights (8 neighbours, row-standardised).
    I ~ +1: neighbouring wells resemble each other (spatial structure);
    I ~ -1/(n-1) ~ 0: no spatial structure. Returns I, or (I, z, p) with a permutation test."""
    x = np.asarray(x, float)
    W = _WCACHE.setdefault(x.shape, _queen_weights(x.shape))
    v = x.ravel()
    ok = ~np.isnan(v)
    v = np.where(ok, v, np.nanmean(v))
    d = v - v.mean()
    den = (d ** 2).sum()
    I = float(len(v) / W.sum() * (d @ W @ d) / den) if den > 0 else 0.0
    if not n_perm:
        return I
    rng = rng or np.random.default_rng(0)
    perm = np.empty(n_perm)
    for k in range(n_perm):
        dp = rng.permutation(d)
        perm[k] = len(v) / W.sum() * (dp @ W @ dp) / den
    z = (I - perm.mean()) / perm.std()
    p = (1 + (perm >= I).sum()) / (n_perm + 1)
    return I, float(z), float(p)


def row_col_r2(x):
    """Share of plate variance explained by additive row + column effects (0..1).
    A random 16x24 plate scores ~ (R-1 + C-1)/(R*C-1) ~ 0.10 by chance, so compare to that."""
    x = np.asarray(x, float)
    g = np.nanmean(x)
    rm = np.nanmean(x, 1, keepdims=True)
    cm = np.nanmean(x, 0, keepdims=True)
    fit = rm + cm - g
    tot = np.nansum((x - g) ** 2)
    return float(1 - np.nansum((x - fit) ** 2) / tot) if tot > 0 else 0.0


def chance_row_col_r2(shape):
    R, C = shape
    return (R - 1 + C - 1) / (R * C - 1)


def edge_effect(x):
    """Outer-ring wells minus interior wells, in units of the plate's robust sd."""
    x = np.asarray(x, float)
    m = np.zeros(x.shape, bool)
    m[0, :] = m[-1, :] = m[:, 0] = m[:, -1] = True
    s = 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))
    return float((np.nanmedian(x[m]) - np.nanmedian(x[~m])) / (s or 1.0))


def all_diagnostics(x):
    return {"morans_i": morans_i(x), "row_col_r2": row_col_r2(x), "edge": edge_effect(x)}
