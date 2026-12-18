# How each method works, and why it breaks

Read top to bottom, or jump to the failure mode you have. Terms are defined where they first appear.

**Setting.** One plate is a grid of numbers `y[row, col]` (16 x 24 = 384 wells). Our model of a reading is
`reading = truth + artefact + noise`. A *correction method* tries to estimate the artefact from the plate
itself and subtract it. Everything below is a different guess about **what shape the artefact has**.
> General principle: *a correction is a bet about the shape of the error.* Win the bet and you remove error
> for free. Lose it and you remove signal, because the method cannot tell "error that looks like my guess"
> from "signal that looks like my guess". The same principle runs through image flat-field correction,
> batch-effect removal in genomics, and detrending in climate records.

## 0. Why we work on the log scale
Evaporation, uneven staining and lamp drift act as *multipliers* (a well that lost 10 % of its liquid reads 10 %
higher everywhere). Taking logarithms turns a multiplier into an addition, so "subtract the artefact" is the
right operation. All readouts here are log-transformed before anything else.

## 1. Global baselines (no spatial idea at all)
| Method | Operation | Bet |
|---|---|---|
| `raw` / `robust_z` | subtract the plate median, divide by 1.4826 x MAD | the plate has *no* spatial error, only a constant offset |
| `z_score` | subtract the mean, divide by the standard deviation | same, but outliers (hits) inflate the mean and spread |
| `mean_centre`, `trimmed_mean` | subtract mean / 10 %-trimmed mean | same |
| `quantile_normal` | replace each value by the normal-distribution score of its rank | the *shape* of the distribution is the problem (it is not: it leaves spatial error untouched, Moran's I 0.40) |

*MAD = median absolute deviation: the median of |value - median|. Multiplying by 1.4826 makes it equal the
standard deviation for normal data, but it ignores up to half the wells being extreme.* This is the
**breakdown point** idea: the fraction of corrupted values an estimator survives. Mean: 0 %. Median: 50 %.

## 2. Row and column methods
* `row_median`, `col_median`, `row_col_median`: subtract each row's (then column's) median. Bet: the error
  is a stripe (a clogged tip, a mis-set dispensing channel).
* `median_polish` / **B-score** (Brideau et al. 2003): Tukey's median polish repeats "subtract row medians,
  subtract column medians" until nothing changes, so `reading = overall + row + column + residual`; the
  **B-score** is the residual divided by the plate's MAD-based spread. It is the screening default.
* `row_col_mean`: the same with means (not robust).
* `conditional_polish`: run the polish *only if* a two-way ANOVA (a test of whether row and column means
  differ more than chance) says rows/columns matter. This follows the point made in Dragiev et al. 2011
  that correcting an already-clean plate adds bias, so test first.

**Why polish deletes clustered hits (the repo's headline).** The median of a column is its "typical" well.
If 12 of its 16 wells are hits pushing the same way, the *median is one of the hits*. Polish then subtracts
"the column's typical value", i.e. subtracts the hits from themselves. Hits become invisible (AUROC 0.5).
Below half a column of hits (k <= 4 of 16) the median still sits among the ordinary wells and polish works
(0.96); at 8 of 16 the breakdown begins (0.89); at 12 it is 0.68. You can watch it:
`python cookbook/04_when_polish_fails.py`, figure `results/figures/D_column_dose.png`.
*Same principle elsewhere:* a robust average-of-neighbours filter in image processing erases a feature wider
than half its window; a median-based baseline in spectroscopy erases a peak that fills half the spectrum.

## 3. Smooth-surface methods
* `loess_2d` (Cleveland's LOESS: locally estimated scatterplot smoothing): for each well, fit a flat tilted
  plane to the nearest 25 % of wells, weighted so that closer wells count more (tricube weights), re-fit with
  downweighting of outliers (Tukey's bisquare), and subtract. Bet: the error is *smooth* (a gradient, a
  warm corner, a bubble). A column of hits is *not* smooth (it is one well wide), so LOESS leaves it alone
  (0.95 AUROC). The price: LOESS cannot remove a one-well-wide stripe (0.63-0.68 AUROC on stripe errors).
* `dct_surface`: fit and subtract only the lowest-frequency 2-D cosine waves (the plate as a sum of
  gentle ripples; keep the 3 x 3 slowest). Bet: very smooth error.
* `polish_then_loess`: stripes first, smooth leftovers second. Best all-rounder on random hits.

## 4. Other ideas
* `lowrank_svd`: a stripe pattern is the outer product of a row profile and a column profile, i.e. a
  *rank-one* matrix. Subtract the best rank-one fit (singular value decomposition) after winsorising
  (clipping) outliers. Catches stripes and blobs; but a column of hits is also rank one, so it can be erased
  (AUROC 0.40 when the plate is otherwise clean and hits share a column: *below* a coin flip; we did not
  investigate why it falls under 0.5 rather than to it, so treat this as an observation, not an explanation).
* `well_stack`: subtract the per-well median across *other* plates with the same layout (leave-one-plate-out).
  Bet: the error repeats from plate to plate. It does, partly (Moran's I 0.26 vs 0.38 raw), but any error
  unique to this plate remains, and it adds noise from the reference.

## 5. Diagnostics
* **Moran's I** (Moran 1950): average product of (this well - mean) x (neighbour - mean) over the 8 neighbours,
  normalised. +1: neighbours alike (structure); about 0: random. A permutation test shuffles wells 199-999
  times to see how often shuffling makes I as large: that gives the p-value.
* **Row+column R²**: share of variance explained by an additive row + column model; compare with the chance
  level (R-1 + C-1)/(RC-1) = 0.10 for 16 x 24.
* **Edge effect**: outer ring median minus interior median, in robust standard deviations.

## 6. Choosing (the rule of thumb in `plateqc.advise`)
1. No spatial structure and no row/column share above ~1.5x chance: **do not correct**.
2. Stripes: **polish**, *but ask whether real hits could line up in a row/column* (compound layout!).
   If yes, use row-only, LOESS, or put control wells on the plate and fit the artefact on controls.
3. Smooth drift or edge bowl: **LOESS**.
4. Both: **polish then LOESS** unless clustered hits are plausible.
