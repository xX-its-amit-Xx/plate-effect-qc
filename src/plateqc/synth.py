"""Synthetic plates with a KNOWN artefact, for ground-truth scoring of correction methods.

A plate = iid Gaussian noise (sd 1) + one artefact of a declared strength (in noise sds)
+ optional injected hits. The artefact is returned so a method's recovered artefact can be
scored directly, and hits are returned as labels.
"""
from __future__ import annotations
import numpy as np

SHAPE = (16, 24)
FAILURES = ["none", "row_stripes", "col_stripes", "edge", "gradient", "blob", "row_col_mixed"]


def artefact(kind, rng, strength=1.0, shape=SHAPE):
    R, C = shape
    rr, cc = np.meshgrid(np.arange(R), np.arange(C), indexing="ij")
    if kind == "none":
        a = np.zeros(shape)
    elif kind == "row_stripes":      # e.g. a clogged dispenser tip / pipetting channel
        a = rng.normal(0, 1, R)[:, None] * np.ones(C)[None, :]
    elif kind == "col_stripes":
        a = np.ones(R)[:, None] * rng.normal(0, 1, C)[None, :]
    elif kind == "edge":             # evaporation: outer ring shifted, corners most
        d = np.minimum.reduce([rr, R - 1 - rr, cc, C - 1 - cc])
        a = -1.0 * np.exp(-d / 1.5)
    elif kind == "gradient":         # temperature/ reader drift: tilted plane
        th = rng.uniform(0, 2 * np.pi)
        a = np.cos(th) * (rr - R / 2) / R + np.sin(th) * (cc - C / 2) / C
        a = a / a.std()
    elif kind == "blob":             # a smear/bubble: Gaussian bump somewhere inside
        r0, c0 = rng.uniform(3, R - 3), rng.uniform(3, C - 3)
        a = np.exp(-((rr - r0) ** 2 + (cc - c0) ** 2) / (2 * 2.5 ** 2))
        a = a / a.std()
    elif kind == "row_col_mixed":
        a = rng.normal(0, 1, R)[:, None] + rng.normal(0, 1, C)[None, :]
        a = a / a.std()
    else:
        raise ValueError(kind)
    if a.std() > 0:
        a = a / a.std()
    return a * strength


def hits(rng, n_hits, effect, scenario="random", shape=SHAPE):
    """Return (delta array, boolean labels). scenario: 'random' | 'one_column' (16 same-direction hits in
    a single column: the classic stress-test for row/column polishing) | 'edge' (hits on the border)."""
    R, C = shape
    lab = np.zeros(shape, bool)
    if scenario == "random":
        idx = rng.choice(R * C, n_hits, replace=False)
        lab.ravel()[idx] = True
    elif scenario == "one_column":
        c = rng.integers(2, C - 2)
        rows = rng.choice(R, min(n_hits, R), replace=False)
        lab[rows, c] = True
    elif scenario == "edge":
        m = np.zeros(shape, bool); m[0, :] = m[-1, :] = m[:, 0] = m[:, -1] = True
        idx = rng.choice(np.flatnonzero(m.ravel()), n_hits, replace=False)
        lab.ravel()[idx] = True
    else:
        raise ValueError(scenario)
    if scenario == "one_column":     # a whole column of real hits points the same way (e.g. all inhibitors)
        sign = np.full(shape, rng.choice([-1, 1]))
    else:
        sign = rng.choice([-1, 1], size=shape)
    return np.where(lab, sign * effect, 0.0), lab


def make_plate(kind, strength, seed, n_hits=0, effect=0.0, scenario="random"):
    rng = np.random.default_rng(seed)
    noise = rng.normal(0, 1, SHAPE)
    a = artefact(kind, rng, strength)
    dh, lab = hits(rng, n_hits, effect, scenario) if n_hits else (np.zeros(SHAPE), np.zeros(SHAPE, bool))
    return noise + a + dh, a, lab
