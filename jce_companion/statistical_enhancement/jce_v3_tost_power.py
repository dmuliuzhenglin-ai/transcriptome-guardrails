#!/usr/bin/env python3
"""V3 power / minimum-detectable-effect analysis for GSE32534 TOST.

The v2 equivalence analysis found 0% equivalent genes at n=10.  This script
quantifies why, in two ways that use the SAME Fisher-z partial-correlation
degrees of freedom (n-3-k, k=1 control) and the SAME 90% interval rule:

1. Closed-form minimum detectable effect (MDE) for a two-sided alpha=0.05
   partial-correlation test with 80% power at a given n.

2. Monte Carlo equivalence power under a true null partial correlation
   (rho=0 after removing one covariate), using rank-residual correlations and
   the TOST interval rule for bounds |rho|<0.30 and 0.50.  This is a planning
   demonstration, not gene-specific evidence; real genes may have nonzero
   effects and the rank/Fisher approximation is imperfect at very small n.

Outputs a power curve CSV/JSON and an English supplementary figure.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
N_CONTROLS = 1
ALPHA = 0.05
TOST_CONF = 0.90
POWER_TARGET = 0.80
DELTAS = [0.30, 0.50]
N_GRID = [8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 36, 40, 48, 56, 64,
          72, 80, 96, 112, 128]
N_SIM = 1000
SEED = 2026122704


def df_var(n: int) -> int:
    return n - 3 - N_CONTROLS


def mde_rho(n: int, power: float = POWER_TARGET) -> float:
    """Two-sided alpha=.05, target-power detectable |partial rho| via Fisher z."""
    d = df_var(n)
    if d <= 0:
        return float("nan")
    zcrit = stats.norm.ppf(1 - ALPHA / 2)
    zpow = stats.norm.ppf(power)
    return float(np.tanh((zcrit + zpow) / np.sqrt(d)))


def null_ci_halfwidth_rho_at_zero(n: int) -> float:
    d = df_var(n)
    if d <= 0:
        return float("nan")
    z = stats.norm.ppf(1 - (1 - TOST_CONF) / 2) / np.sqrt(d)
    return float(np.tanh(z))


def analytic_n_for_expected_width(delta: float) -> int:
    """Approx n at which the expected zero-effect 90% CI half-width < delta.

    Planning lower bound based on expected Fisher width; ignores sampling
    variability of the interval and rank-estimation error.
    """
    q = stats.norm.ppf(1 - (1 - TOST_CONF) / 2)
    n_cont = 3 + N_CONTROLS + (q / np.arctanh(delta)) ** 2
    return int(np.ceil(n_cont))


def partial_rank_r(x, y, z):
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rz = stats.rankdata(z)
    bx = np.polyfit(rz, rx, 1)
    by = np.polyfit(rz, ry, 1)
    ex = rx - np.polyval(bx, rz)
    ey = ry - np.polyval(by, rz)
    if np.std(ex) == 0 or np.std(ey) == 0:
        return np.nan
    return float(np.corrcoef(ex, ey)[0, 1])


def ci_within_bound(r: float, n: int, delta: float) -> bool:
    d = df_var(n)
    if not np.isfinite(r) or abs(r) >= 0.999999 or d <= 0:
        return False
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(d)
    q = stats.norm.ppf(1 - (1 - TOST_CONF) / 2)
    lo = np.tanh(z - q * se)
    hi = np.tanh(z + q * se)
    return hi < delta and lo > -delta


def simulate_equivalence_power(n: int, delta: float, b: int, rng) -> float:
    hits = 0
    for _ in range(b):
        z = rng.normal(size=n)
        # Conditional independence given z: the partial association is 0.
        x = 0.5 * z + rng.normal(size=n)
        y = 0.5 * z + rng.normal(size=n)
        r = partial_rank_r(x, y, z)
        if ci_within_bound(r, n, delta):
            hits += 1
    return hits / b


def first_n_reaching(curve: pd.DataFrame, delta: float, target: float) -> int | None:
    sub = curve[(curve.delta == delta) & (curve.empirical_equivalence_power >= target)]
    return int(sub.n.min()) if len(sub) else None


def main():
    rng = np.random.default_rng(SEED)

    scalar = {
        "n": 10,
        "fisher_df": df_var(10),
        "mde_rho_80pct_two_sided_alpha_0.05": mde_rho(10),
        "zero_effect_90ci_halfwidth_rho": null_ci_halfwidth_rho_at_zero(10),
        "analytic_expected_width_n_delta_0.30": analytic_n_for_expected_width(0.30),
        "analytic_expected_width_n_delta_0.50": analytic_n_for_expected_width(0.50),
        "simulation": {"n_per_cell": N_SIM, "seed": SEED,
                       "true_partial_rho": 0.0, "controls": N_CONTROLS},
    }

    rows = []
    for delta in DELTAS:
        for n in N_GRID:
            power = simulate_equivalence_power(n, delta, N_SIM, rng)
            rows.append({"delta": delta, "n": n,
                         "empirical_equivalence_power": power,
                         "mde_rho_80pct": mde_rho(n)})
    curve = pd.DataFrame(rows)
    curve.to_csv(HERE / "jce_v3_tost_power_curve.csv", index=False)

    scalar["sim_n_for_80pct_equivalence_power"] = {
        f"delta_{d:.2f}": first_n_reaching(curve, d, POWER_TARGET) for d in DELTAS
    }
    # Explicit n=10 simulated values.
    scalar["sim_equivalence_power_at_n10"] = {
        f"delta_{d:.2f}": float(
            curve[(curve.delta == d) & (curve.n == 10)]
            .empirical_equivalence_power.iloc[0])
        for d in DELTAS
    }

    (HERE / "jce_v3_tost_power_summary.json").write_text(
        json.dumps(scalar, ensure_ascii=False, indent=2), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(6.2, 4.2), dpi=200)
    for delta, color in zip(DELTAS, ["#1f4e79", "#2e7d32"]):
        sub = curve[curve.delta == delta]
        ax.plot(sub.n, sub.empirical_equivalence_power, marker="o", ms=3.5,
                color=color, label=f"TOST power, |rho|<{delta:.2f}")
    ax.axhline(POWER_TARGET, color="grey", ls="--", lw=1)
    ax.axvline(10, color="#b00020", ls=":", lw=1.4)
    ax.text(10.4, 0.04, "GSE32534 n=10", color="#b00020", fontsize=8)
    ax.set_xlabel("Total sample size n (one covariate)")
    ax.set_ylabel("Empirical equivalence power under true partial rho=0")
    ax.set_title("Equivalence requires a much larger sample than n=10")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "JCE_FigS2_tost_power.png")
    plt.close(fig)

    print(json.dumps(scalar, ensure_ascii=False, indent=2))
    print(curve.to_string(index=False))


if __name__ == "__main__":
    main()
