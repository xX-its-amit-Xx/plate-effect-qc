"""Plate-effect correction methods for one plate stored as a 2-D array (rows x columns).

Every function takes `y` (float array, shape (R, C), NaN = missing well) and returns an array
of the same shape: a *corrected score* on a robust-z scale (centre ~0, scale ~1 for control wells),
so all methods can be compared with the same hit threshold. A few methods accept extra arguments.

Conventions
-----------
* Input is assumed already on an additive scale (we log-transform intensities/areas upstream,
  because plate artefacts such as evaporation or uneven staining are roughly multiplicative).
* "Robust scale" = 1.4826 * median absolute deviation (MAD): the standard deviation a normal
  distribution would have, but not dragged around by a few strong hits.
* Methods that estimate a row/column/surface effect from the plate itself do so from the wells
  of that plate only (no information from other plates), except `well_stack`, which is explicit.
"""
from __future__ import annotations

import numpy as np
from scipy import stats
from scipy.fft import dctn, idctn

MAD_K = 1.4826


def rscale(x):
    x = np.asarray(x, float)
    m = np.nanmedian(x)
    s = MAD_K * np.nanmedian(np.abs(x - m))
    return s if s > 0 else (np.nanstd(x) or 1.0)


def _z(res):
    """Robust-z a residual surface: centre on its median, divide by its MAD-based scale."""
    return (res - np.nanmedian(res)) / rscale(res)


# --------------------------------------------------------------------------- global baselines
def raw(y):
    """No correction (still put on the common scale so thresholds are comparable)."""
    return _z(y)


def z_score(y):
    """Classical z: (y - mean) / sd. Sensitive to outliers/hits because mean and sd are not robust."""
    return (y - np.nanmean(y)) / np.nanstd(y)


def robust_z(y):
    """(y - median) / MAD-sd. Global only: removes a plate offset, not any spatial pattern."""
    return _z(y)


def mean_centre(y):
    return _z(y - np.nanmean(y))


def trimmed_mean_centre(y, trim=0.1):
    """Centre on the 10 %-trimmed mean (drops the lowest and highest 10 % before averaging)."""
    return _z(y - stats.trim_mean(y[~np.isnan(y)], trim))


def quantile_normal(y):
    """Rank -> normal scores (a.k.a. rank-based inverse normal). Fixes the *shape* of the
    distribution, not the *position* of wells, so it should leave spatial artefacts untouched."""
    flat = y.ravel()
    ok = ~np.isnan(flat)
    out = np.full_like(flat, np.nan)
    r = stats.rankdata(flat[ok])
    out[ok] = stats.norm.ppf((r - 0.5) / ok.sum())
    return out.reshape(y.shape)


# --------------------------------------------------------------------------- row / column
def row_median(y):
    return _z(y - np.nanmedian(y, axis=1, keepdims=True))


def col_median(y):
    return _z(y - np.nanmedian(y, axis=0, keepdims=True))


def row_col_median(y):
    """One pass: subtract row medians, then column medians of what is left."""
    r = y - np.nanmedian(y, axis=1, keepdims=True)
    return _z(r - np.nanmedian(r, axis=0, keepdims=True))


def row_col_mean(y):
    r = y - np.nanmean(y, axis=1, keepdims=True)
    return _z(r - np.nanmean(r, axis=0, keepdims=True))


def median_polish_fit(y, n_iter=20, tol=1e-6):
    """Tukey's median polish: alternate removing row and column medians until stable.
    Returns (overall, row_effects, col_effects, residuals), y = overall + row + col + resid."""
    res = y.astype(float).copy()
    R, C = res.shape
    row = np.zeros(R)
    col = np.zeros(C)
    ov = 0.0
    for _ in range(n_iter):
        rm = np.nanmedian(res, axis=1)
        res -= rm[:, None]
        row += rm
        d = np.nanmedian(col)
        col -= d
        ov += d
        cm = np.nanmedian(res, axis=0)
        res -= cm[None, :]
        col += cm
        d = np.nanmedian(row)
        row -= d
        ov += d
        if max(np.nanmax(np.abs(rm)), np.nanmax(np.abs(cm))) < tol:
            break
    return ov, row, col, res


def median_polish(y):
    """Residuals of Tukey median polish, robust-z scaled."""
    return _z(median_polish_fit(y)[3])


def b_score(y):
    """B-score (Brideau et al., 2003): median-polish residual divided by the plate's MAD-sd.
    Identical to `median_polish` here by construction: kept as a separate name because that is
    what the screening literature calls it."""
    r = median_polish_fit(y)[3]
    return r / rscale(r)


def conditional_polish(y, alpha=0.01):
    """Polish only if a two-way ANOVA says rows or columns matter (in the spirit of the
    'partial mean polish' idea: do not 'correct' a plate that has no row/column effect).
    Uses an F-test on the additive row+column model; tests on ranks for robustness."""
    R, C = y.shape
    z = stats.rankdata(y.ravel()).reshape(y.shape)
    grand = z.mean()
    rowm = z.mean(1)
    colm = z.mean(0)
    ss_r = C * ((rowm - grand) ** 2).sum()
    ss_c = R * ((colm - grand) ** 2).sum()
    resid = z - rowm[:, None] - colm[None, :] + grand
    ss_e = (resid ** 2).sum()
    df_e = (R - 1) * (C - 1)
    p_r = stats.f.sf((ss_r / (R - 1)) / (ss_e / df_e), R - 1, df_e)
    p_c = stats.f.sf((ss_c / (C - 1)) / (ss_e / df_e), C - 1, df_e)
    if min(p_r, p_c) < alpha:
        return b_score(y)
    return _z(y)


# --------------------------------------------------------------------------- spatial surfaces
def _grid(shape):
    R, C = shape
    rr, cc = np.meshgrid(np.arange(R), np.arange(C), indexing="ij")
    return np.c_[rr.ravel(), cc.ravel()].astype(float)


_LCACHE = {}


def _loess_weights(shape, span):
    key = (shape, span)
    if key not in _LCACHE:
        P = _grid(shape)
        n = len(P)
        k = max(int(np.ceil(span * n)), 6)
        D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
        h = np.sort(D, axis=1)[:, min(k, n - 1)]
        W0 = np.clip(1 - (D / h[:, None]) ** 3, 0, None) ** 3
        _LCACHE[key] = (np.c_[np.ones(n), P], W0)
    return _LCACHE[key]


def loess_2d(y, span=0.25, robust_iter=2):
    """Local linear regression surface over (row, col): tricube weights over the `span`
    fraction of nearest wells, Tukey-bisquare reweighting so hits do not drag the surface.
    The fitted surface is subtracted. Cleveland-style LOESS, implemented directly (a batched
    3x3 solve per well; 384 wells is tiny)."""
    X, W0 = _loess_weights(y.shape, span)
    v = y.ravel().astype(float)
    ok = ~np.isnan(v)
    vv = np.where(ok, v, 0.0)
    W0 = W0 * ok[None, :]
    rw = np.ones_like(v)
    fit = np.zeros_like(v)
    for _ in range(robust_iter + 1):
        W = W0 * rw[None, :]
        A = np.einsum("ij,jk,jl->ikl", W, X, X) + 1e-9 * np.eye(3)
        b = np.einsum("ij,j,jk->ik", W, vv, X)
        beta = np.linalg.solve(A, b[..., None])[..., 0]
        fit = np.einsum("ik,ik->i", X, beta)
        res = np.where(ok, v - fit, 0.0)
        s = 6 * np.median(np.abs(res[ok]))
        if s == 0:
            break
        u = np.clip(res / s, -1, 1)
        rw = (1 - u ** 2) ** 2
    return _z((v - fit).reshape(y.shape))


def dct_surface(y, K=3, n_iter=5):
    """Remove a smooth plate surface made of the lowest-frequency 2-D cosine components
    (frequencies < K in each direction), fitted iteratively with outlier trimming.
    Smooth gradients, edge-to-centre bowls and large blobs live in these components;
    single-row/column stripes and isolated hits do not."""
    R, C = y.shape
    v = y.copy()
    med = np.nanmedian(v)
    v = np.where(np.isnan(v), med, v)
    keep = np.ones_like(v, bool)
    surf = np.zeros_like(v)
    for _ in range(n_iter):
        fill = np.where(keep, v, surf + med)
        co = dctn(fill - med, norm="ortho")
        mask = np.zeros_like(co)
        mask[:K, :K] = 1
        surf = idctn(co * mask, norm="ortho")
        r = v - med - surf
        keep = np.abs(r) < 3 * rscale(r)
    return _z(v - surf)


def lowrank_svd(y, rank=1):
    """Matrix-factorisation view: a plate artefact is a coherent low-rank pattern
    (row stripe x column stripe, gradient...). Subtract the top `rank` singular components
    of the median-centred, rank-trimmed plate. Powerful for outer-product artefacts, but a
    row or column of real hits is also low rank and will be partly removed."""
    med = np.nanmedian(y)
    m = np.where(np.isnan(y), med, y) - med
    s = rscale(m)
    mt = np.clip(m, -3 * s, 3 * s)  # winsorise so hits do not own the leading components
    U, S, Vt = np.linalg.svd(mt, full_matrices=False)
    low = (U[:, :rank] * S[:rank]) @ Vt[:rank]
    return _z(m - low)


def well_stack(y, ref_stack):
    """Well-position correction using OTHER plates of the same layout: subtract the
    per-well median across `ref_stack` (array (n_plates, R, C), the plate being scored
    excluded by the caller). Removes what is the same on every plate (e.g. a fixed
    edge/dispenser pattern); cannot remove an artefact unique to this plate."""
    ref = np.nanmedian(ref_stack, axis=0)
    ref = ref - np.nanmedian(ref)
    return _z(y - ref)


def additive_spatial(y):
    """Two-step: median-polish rows/columns, then LOESS the leftover smooth surface.
    The pairing most screening groups reach for: stripes first, smooth drift second."""
    r = median_polish_fit(y)[3]
    return loess_2d(r, span=0.4, robust_iter=1)


METHODS = {
    "raw": raw,
    "z_score": z_score,
    "robust_z": robust_z,
    "mean_centre": mean_centre,
    "trimmed_mean": trimmed_mean_centre,
    "quantile_normal": quantile_normal,
    "row_median": row_median,
    "col_median": col_median,
    "row_col_median": row_col_median,
    "row_col_mean": row_col_mean,
    "b_score": b_score,
    "conditional_polish": conditional_polish,
    "loess_2d": loess_2d,
    "dct_surface": dct_surface,
    "lowrank_svd": lowrank_svd,
    "polish_then_loess": additive_spatial,
}
# well_stack needs reference plates and is called separately.
