import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from plateqc import methods as M, diagnostics as D, synth as S, metrics as X


def test_every_method_keeps_shape_and_is_finite():
    y, _, _ = S.make_plate("gradient", 2, 1, 19, 3)
    for k, f in M.METHODS.items():
        r = f(y)
        assert r.shape == y.shape and np.isfinite(r).all(), k


def test_missing_wells_are_tolerated():
    y, _, _ = S.make_plate("none", 0, 2)
    y[0, :3] = np.nan
    for k, f in M.METHODS.items():
        assert np.isfinite(f(y)[~np.isnan(y)]).all(), k


def test_median_polish_decomposition_is_exact():
    y, _, _ = S.make_plate("row_col_mixed", 2, 3)
    ov, r, c, res = M.median_polish_fit(y)
    assert np.allclose(y, ov + r[:, None] + c[None, :] + res)


def test_polish_removes_pure_row_column_artefact():
    rng = np.random.default_rng(0)
    y = rng.normal(0, .1, (16, 24)) + rng.normal(0, 3, 16)[:, None] + rng.normal(0, 3, 24)[None, :]
    assert D.row_col_r2(M.b_score(y)) < 0.15


def test_morans_i_detects_structure_and_null():
    rng = np.random.default_rng(1)
    assert abs(D.morans_i(rng.normal(size=(16, 24)))) < 0.1
    g = np.add.outer(np.arange(16), np.arange(24)).astype(float)
    assert D.morans_i(g) > 0.8


def test_morans_permutation_p():
    g = np.add.outer(np.arange(16), np.arange(24)).astype(float)
    assert D.morans_i(g, n_perm=99)[2] <= 0.02


def test_auroc_bounds():
    lab = np.array([1, 1, 0, 0, 0, 0], bool)
    assert X.auroc([5, 4, 1, 1, 1, 1], lab) == 1.0
    assert X.auroc([1, 1, 1, 1, 1, 1], lab) == 0.5


def test_scores_are_deterministic_given_seed():
    a, _, _ = S.make_plate("blob", 2, 7, 19, 2.5)
    b, _, _ = S.make_plate("blob", 2, 7, 19, 2.5)
    assert np.array_equal(a, b)


def test_polish_breaks_when_half_a_column_is_hits():
    """The failure mode this repo documents: with 12 of 16 same-direction hits in one column,
    row/column polish ranks them near chance while doing nothing keeps them visible."""
    rng = np.random.default_rng(5)
    y = rng.normal(0, 1, (16, 24)); lab = np.zeros((16, 24), bool); lab[:12, 10] = True; y[lab] += 4
    assert X.auroc(M.raw(y), lab) > 0.95
    assert X.auroc(M.b_score(y), lab) < 0.8


def test_loess_removes_gradient():
    y, a, _ = S.make_plate("gradient", 3, 4)
    assert D.morans_i(M.loess_2d(y)) < D.morans_i(y)
