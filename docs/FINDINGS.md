# Findings, each with the experiment behind it and the experiment you could run next

Numbers: `results/tables/`. Intervals are 95 % bootstrap over plate-readouts (168 units).

1. **Real plates have strong spatial structure; most methods remove most of it.** Moran's I on all-control
   plates: raw 0.378 [0.346, 0.412]; B-score 0.073 [0.060, 0.089]; polish+LOESS 0.027 [0.016, 0.039]
   (`A_real_dmso_residual_structure`). Still significant (permutation p<0.05) after correction in 55 %
   (B-score) and 29 % (polish+LOESS) of plate-readouts (`A2_*`). *Wet-lab test:* fill a plate with one control,
   run it, and compute Moran's I before/after on your reader; if after-correction I stays high, the artefact is
   not row/column/smooth (suspect dispensing order or a reader-specific pattern).
2. **With hits scattered, correcting helps: +0.045 AUROC for B-score at 2.5 sd** (0.961 vs 0.916;
   `B_spikein_random_effect2.5`). Gain is larger for weaker hits (+0.090 at 1.5 sd).
3. **With hits all in one column, polish methods are at chance (0.50)**; LOESS 0.953 and row-only 0.949 keep
   them (`B_spikein_one_column_effect2.5`). The break begins near half a column of hits
   (`D_column_dose`: 0.96 at k<=4, 0.89 at 8, 0.68 at 12, 0.57 at 16). *Wet-lab test:* lay out a known active
   series down one column and the same compounds scattered; compare B-score hit rates.
4. **Correction on a clean plate costs a little:** AUROC 0.900 (B-score) vs 0.926 (raw) on synthetic clean
   plates; testing first (`conditional_polish`) recovers 0.925. Consistent with the rationale in Dragiev 2011.
5. **No method wins everywhere** (`C_method_by_failure.png`): polish for stripes, LOESS for gradients and
   blobs; polish+LOESS has the best mean on random hits (0.885).
6. **Rank-normalising and plain centring do nothing for spatial error** (Moran's I 0.396 and 0.378).

*What would change our mind:* a real screen with hits known from orthogonal confirmation, laid out by column.
