# -*- coding: utf-8 -*-
"""Portable consistency checks for the CMPB supplementary B2 outputs.

This script verifies that summary tables can be reconstructed from included
per-replicate and null-distribution files. It does not rerun the Monte Carlo
simulations; the original run_b2.py is included separately for source review.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(__file__).resolve().parent
METHODS = ["rule_gt70", "binomial", "permutation", "shared_reference_mc"]
checks = []


def check(name, condition, detail=""):
    ok = bool(condition)
    checks.append({"check": name, "passed": ok, "detail": str(detail)})
    if not ok:
        raise AssertionError(f"{name}: {detail}")


a = pd.read_csv(BASE / "b2a_replicate_results.tsv", sep="\t")
asum = pd.read_csv(BASE / "b2a_type1_error_summary.tsv", sep="\t")
b = pd.read_csv(BASE / "b2b_replicate_results.tsv", sep="\t")
bsum = pd.read_csv(BASE / "b2b_power_summary.tsv", sep="\t")

check("B2a has 1000 evaluations per rho",
      (a.groupby("rho_noise").size() == 1000).all(),
      a.groupby("rho_noise").size().to_dict())
check("B2b has 1000 evaluations per rho/q combination",
      (b.groupby(["rho_noise", "true_reversal_q"]).size() == 1000).all())

for method in METHODS:
    if method == "rule_gt70":
        recalc_a = a.groupby("rho_noise")[method].mean()
        recalc_b = b.groupby(["rho_noise", "true_reversal_q"])[method].mean()
    else:
        recalc_a = a.assign(hit=a[f"p_{method}"] < 0.05).groupby("rho_noise").hit.mean()
        recalc_b = b.assign(hit=b[f"p_{method}"] < 0.05).groupby(
            ["rho_noise", "true_reversal_q"]).hit.mean()

    expected_a = asum[asum.method == method].set_index("rho_noise").rate
    expected_b = bsum[bsum.method == method].set_index(
        ["rho_noise", "true_reversal_q"]).rate
    check(f"B2a summary reconstructs: {method}",
          np.allclose(recalc_a.sort_index(), expected_a.sort_index()))
    check(f"B2b summary reconstructs: {method}",
          np.allclose(recalc_b.sort_index(), expected_b.sort_index()))

real_summary = pd.read_csv(BASE / "real_instance_null_summary_seed42.tsv", sep="\t")
for _, row in real_summary.iterrows():
    path = BASE / (
        f"real_null_dist_{row.dataset}_rho{int(row.rho_noise * 100)}_seed42.tsv"
    )
    d = pd.read_csv(path, sep="\t")
    p = (1 + (d.stat >= row.obs_reversal).sum()) / (1 + len(d))
    check(f"Real null empirical P: {row.dataset} rho={row.rho_noise}",
          len(d) == row.n_sims
          and np.isclose(d.stat.median(), row.null_median_reversal)
          and np.isclose(d.stat.quantile(0.95), row.null_q95)
          and np.isclose(p, row.empirical_p),
          {"n": len(d), "empirical_p": p})

ext_dir = BASE / "external"
if ext_dir.exists():
    ext_obs = pd.read_csv(ext_dir / "GSE162092_observed_reversal.tsv", sep="\t").iloc[0]
    genes = pd.read_csv(ext_dir / "GSE162092_gene_level_reanalysis.tsv", sep="\t")
    double = genes[genes.double_hit]
    binom_p = stats.binomtest(
        int(double.reversed.sum()), len(double), 0.5, alternative="greater"
    ).pvalue
    check("GSE162092 external counts and binomial P",
          len(double) == ext_obs.n_double_hit
          and int(double.reversed.sum()) == ext_obs.n_reversed
          and np.isclose(double.reversed.mean(), ext_obs.reversal_fraction)
          and np.isclose(binom_p, ext_obs["binom_p_vs_0.5"]))

result = {
    "all_passed": all(x["passed"] for x in checks),
    "n_checks": len(checks),
    "master_seed": 42,
    "checks": checks,
}
with open(BASE / "portable_verification_results.json", "w", encoding="utf-8") as fh:
    json.dump(result, fh, ensure_ascii=False, indent=2)
print(f"All {len(checks)} portable B2 checks passed.")
