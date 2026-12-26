# 08_rho_calibration.py
# Calibration of the shared-reference reversal test under the *actual* bivariate
# contrast correlation r (positive for a shared control arm). The design-based
# estimator supplies r from the design matrix, so it no longer has to be guessed.
#
# Expected, derived behaviour:
#   correct r  -> nominal type-I error (~5%)
#   over-estimated r -> null expects fewer reversals -> anti-conservative (inflated)
#   under-estimated r -> null expects more reversals -> conservative (deflated)
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "output")

rng = np.random.default_rng(20261213)
G = 2000          # genes
Z_THRESH = 1.0    # |z| cutoff; low enough to keep many doubly-hit genes
B = 1500          # Monte Carlo null datasets
EVALS = 250       # independent evaluations per setting


def bivariate(r, n):
    z = rng.standard_normal((n, 2))
    z[:, 1] = r * z[:, 0] + np.sqrt(1 - r ** 2) * z[:, 1]
    return z


def reversal_fraction(z):
    hit = (np.abs(z) > Z_THRESH).all(axis=1)
    if hit.sum() < 5:
        return np.nan
    return float(np.mean(z[hit, 0] * z[hit, 1] < 0))


def p_value(r_assume, t_obs):
    nulls = []
    for _ in range(B):
        t = reversal_fraction(bivariate(r_assume, G))
        if not np.isnan(t):
            nulls.append(t)
    nulls = np.array(nulls)
    # upper-tail: observed reversal fraction is unusually large
    return (1 + np.sum(nulls >= t_obs)) / (len(nulls) + 1)


rows = []
for r_true in [0.3, 0.46, 0.6]:       # 0.46 ~ GSE143272 design value
    for offset, tag in [(0, "design-based (correct)"),
                        (0.1, "over-estimated by 0.1"),
                        (-0.1, "under-estimated by 0.1")]:
        r_assume = round(r_true + offset, 3)
        if r_assume <= 0:
            continue
        pvals = []
        for _ in range(EVALS):
            t_obs = reversal_fraction(bivariate(r_true, G))
            if np.isnan(t_obs):
                continue
            pvals.append(p_value(r_assume, t_obs))
        pvals = np.array(pvals)
        rows.append({
            "r_true": r_true,
            "r_assumed": r_assume,
            "assumption": tag,
            "n_evaluations": len(pvals),
            "typeI_error_pct": round(100 * np.mean(pvals < 0.05), 1),
            "median_p": round(float(np.median(pvals)), 3),
        })

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "rho_calibration.csv"), index=False)
print(res.to_string(index=False))
