"""A transparent rule-of-thumb chooser, distilled from this repo's benchmarks (see README).
It does not hide a model: each branch cites the table that justifies it."""
from . import diagnostics as D


def advise(y, hit_column_warning=True):
    """Return (recommended_method, reasons). Deliberately simple and inspectable."""
    I, z, p = D.morans_i(y, n_perm=199)
    r2 = D.row_col_r2(y); ch = D.chance_row_col_r2(y.shape)
    reasons = [f"Moran's I={I:.2f} (permutation p={p:.3f}); row+col R2={r2:.2f} vs {ch:.2f} expected by chance"]
    if p > 0.05 and r2 < 1.5 * ch:
        return "robust_z", reasons + ["no evidence of spatial or row/column structure: do not 'correct' (a correction on a clean plate costs ~0.03 AUROC in our synthetic test)"]
    if r2 >= 1.5 * ch:
        reasons.append("row/column structure present -> polish (B-score) is the best-tested choice")
        if hit_column_warning:
            reasons.append("CHECK before trusting it: if many real hits could sit in one row or column (chemical series laid out by column), polish deletes them (AUROC ~0.5 when most of a column is hits); compare with row-only or LOESS")
        return "polish_then_loess", reasons
    reasons.append("smooth spatial structure without row/column stripes -> 2-D LOESS")
    return "loess_2d", reasons
