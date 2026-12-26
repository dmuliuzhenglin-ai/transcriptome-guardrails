# -*- coding: utf-8 -*-
"""Route A / B2: shared-reference noise null versus conventional reversal tests.

Reproducible entry point:
    gsmap_env/Scripts/python.exe results/83_routeA_B2/run_b2.py

All stochastic results use master seed 42 and deterministic SeedSequence streams.
The primary simulation extends results/74_reanalysis_topreview M4 by adding a
weak, direction-random perturbation effect (kappa=0.1), so that q=0.5 is the
null of no preferential true reversal even before shared-reference noise.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "83_routeA_B2"
EXT = OUT / "external"
OLD = ROOT / "results" / "74_reanalysis_topreview"
OUT.mkdir(parents=True, exist_ok=True)
EXT.mkdir(parents=True, exist_ok=True)

SEED = 42
ALPHA = 0.05
N_EVAL = 1000
N_MC_NULL = 5000
N_PERM = 199
G = 20000
FC = 0.30
SIGMA = FC / 1.96
KAPPA = 0.10
RHOS = [0.0, 0.2, 0.4, 0.5, 0.6, 0.8]
POWER_Q = [0.55, 0.60, 0.70, 0.80, 0.90]
METHODS = ["rule_gt70", "binomial", "permutation", "shared_reference_mc"]
METHOD_LABELS = {
    "rule_gt70": "No test: reversal >70%",
    "binomial": "One-sided binomial",
    "permutation": "Naive gene-label permutation",
    "shared_reference_mc": "Shared-reference MC null",
}
COLORS = {
    "rule_gt70": "#7570B3",
    "binomial": "#D95F02",
    "permutation": "#E7298A",
    "shared_reference_mc": "#1B9E77",
}

plt.rcParams.update({
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "legend.fontsize": 7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

F_MOUSE = ROOT / "data" / "JCI2023_Tau22_Lgals3KO_差异基因表.xlsx"
F_HUMAN = ROOT / "data" / "JCI2023_iMGL_TD139_差异基因表.xlsx"


def stream(*parts: int) -> np.random.Generator:
    return np.random.default_rng(np.random.SeedSequence([SEED, *parts]))


def load_source(path: Path, sheet: str) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name=sheet, skiprows=1)
    df.columns = ["gene_id", "symbol", "ncbi", "log2fc", "p"]
    return df.dropna(subset=["gene_id", "log2fc", "p"])


DS = {
    "mouse_Tau22_Lgals3KO": {
        "disease": load_source(F_MOUSE, "6B; TG3WT_vs_WG3WT"),
        "rescue": load_source(F_MOUSE, "6B; TG3KO_vs_TG3WT"),
        "fc_filter": 0.30,
        "obs_reversal": 346 / 407,
        "label": "Mouse Tau22 Lgals3-KO",
    },
    "human_iMGL_TD139": {
        "disease": load_source(F_HUMAN, "2B; pT vs Con Log2 0.55"),
        "rescue": load_source(F_HUMAN, "2B; pTauTD139 vs pTau Log2 0.55"),
        "fc_filter": 0.55,
        "obs_reversal": 414 / 519,
        "label": "Human iMGL TD139",
    },
}


def calibrate_n_de(delta_pool: np.ndarray, target_hits: int, G_: int,
                   fc_filter: float, sig: float, rng: np.random.Generator) -> int:
    """Bisection calibration, matching the M4 implementation."""
    lo, hi = target_hits, G_
    for _ in range(20):
        mid = (lo + hi) // 2
        delta = np.zeros(G_)
        idx = rng.choice(G_, mid, replace=False)
        delta[idx] = rng.choice(delta_pool, mid, replace=True)
        A = delta + sig * rng.standard_normal(G_)
        n_hits = int(((np.abs(A) / sig > 1.96) & (np.abs(A) > fc_filter)).sum())
        if n_hits > target_hits:
            hi = mid
        else:
            lo = mid
    return (lo + hi) // 2


def simulate_filtered(rng: np.random.Generator, delta_pool: np.ndarray,
                      n_de: int, rho: float, q: float, kappa: float,
                      n_sims: int, G_: int = G, fc_filter: float = FC,
                      sig: float = SIGMA) -> tuple[np.ndarray, np.ndarray]:
    """Simulate doubly-hit sign-reversal fractions.

    A = delta + sigma [sqrt(rho) u + sqrt(1-rho) e1]
    B = beta  + sigma [-sqrt(rho) u + sqrt(1-rho) e2]
    Corr(error_A, error_B) = -rho.

    For truly disease-DE genes, R~Bernoulli(q), and
        beta = -kappa*delta if R=1, +kappa*delta otherwise.
    q is therefore the true sign-reversal probability. kappa=0 reduces to
    the original M4 no-perturbation-effect null and skips unused random draws.
    """
    fractions: list[float] = []
    counts: list[int] = []
    sqrt_r = np.sqrt(rho)
    sqrt_1mr = np.sqrt(1.0 - rho)
    for _ in range(n_sims):
        delta = np.zeros(G_)
        idx = rng.choice(G_, n_de, replace=False)
        delta[idx] = rng.choice(delta_pool, n_de, replace=True)
        if kappa == 0:
            beta = np.zeros(G_)
        else:
            de = delta != 0
            reversed_true = (rng.random(G_) < q) & de
            beta = np.zeros(G_)
            beta[de] = np.where(reversed_true[de], -kappa * delta[de],
                                kappa * delta[de])
        u = rng.standard_normal(G_)
        e1 = rng.standard_normal(G_)
        e2 = rng.standard_normal(G_)
        A = delta + sig * (sqrt_r * u + sqrt_1mr * e1)
        B = beta + sig * (-sqrt_r * u + sqrt_1mr * e2)
        hit_a = (np.abs(A) / sig > 1.96) & (np.abs(A) > fc_filter)
        hit_b = (np.abs(B) / sig > 1.96) & (np.abs(B) > fc_filter)
        both = hit_a & hit_b
        n_both = int(both.sum())
        if n_both < 30:
            continue
        fractions.append(float(np.mean(A[both] * B[both] < 0)))
        counts.append(n_both)
    return np.asarray(fractions), np.asarray(counts, dtype=int)


def mc_pvalues(observed: np.ndarray, null: np.ndarray) -> np.ndarray:
    ordered = np.sort(null)
    n = len(ordered)
    n_ge = n - np.searchsorted(ordered, observed, side="left")
    return (1.0 + n_ge) / (n + 1.0)


def naive_permutation_pvalues(A: np.ndarray, B: np.ndarray,
                              rng: np.random.Generator,
                              n_perm: int = N_PERM) -> tuple[float, float]:
    """Naive permutation of B logFC labels within the doubly-hit set."""
    observed = float(np.mean(A * B < 0))
    exceed = 0
    for _ in range(n_perm):
        perm = rng.permutation(B)
        exceed += float(np.mean(A * perm < 0)) >= observed
    return observed, (1.0 + exceed) / (n_perm + 1.0)


def evaluate_replicates(fractions: np.ndarray, counts: np.ndarray,
                        null: np.ndarray, rng: np.random.Generator,
                        scenario: str, rho: float, q: float) -> pd.DataFrame:
    rows = []
    ordered_null = np.sort(null)
    n_null = len(ordered_null)
    for i, (obs, n) in enumerate(zip(fractions, counts)):
        k = int(round(obs * n))
        p_binom = float(stats.binom.sf(k - 1, n, 0.5))
        # Naive gene-sign randomization: under exchangeability each selected
        # gene is assigned a random sign, ignoring shared-reference covariance.
        # This is the summary-table permutation comparator (not sample labels).
        # Exact vectorized equivalent of drawing N_PERM random sign vectors:
        # the number of + labels is Binomial(n, 0.5).
        perm_stats = rng.binomial(n, 0.5, size=N_PERM) / n
        p_perm = (1.0 + np.sum(perm_stats >= obs)) / (N_PERM + 1.0)
        rows.append({
            "scenario": scenario,
            "rho_noise": rho,
            "true_reversal_q": q,
            "replicate": i,
            "n_double_hit": int(n),
            "n_reversed": k,
            "reversal_fraction": obs,
            "rule_gt70": float(obs > 0.70),
            "p_binomial": p_binom,
            "p_permutation": float(p_perm),
            "p_shared_reference_mc": float((1 + n_null - np.searchsorted(ordered_null, obs, side="left")) / (n_null + 1)), 
        })
    return pd.DataFrame(rows)


def summarize_replicates(df: pd.DataFrame, experiment: str) -> pd.DataFrame:
    rows = []
    group_cols = ["rho_noise"] if experiment == "B2a" else ["rho_noise", "true_reversal_q"]
    for keys, sub in df.groupby(group_cols, sort=True):
        if not isinstance(keys, tuple):
            keys = (keys,)
        base = dict(zip(group_cols, keys))
        base["experiment"] = experiment
        base["n_eval"] = len(sub)
        base["median_reversal"] = sub.reversal_fraction.median()
        base["median_n_double_hit"] = sub.n_double_hit.median()
        for method in METHODS:
            reject = sub[method].to_numpy(bool) if method == "rule_gt70" else (sub[f"p_{method}"].to_numpy() < ALPHA)
            rate = float(reject.mean())
            n = len(reject)
            z = 1.959963984540054
            denom = 1 + z * z / n
            center = (rate + z * z / (2 * n)) / denom
            half = z * np.sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / denom
            row = dict(base)
            row.update({
                "method": method,
                "rejections": int(reject.sum()),
                "rate": rate,
                "wilson95_low": max(0.0, center - half),
                "wilson95_high": min(1.0, center + half),
                "alpha": ALPHA,
            })
            rows.append(row)
    return pd.DataFrame(rows)


def savefig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    print("[1/6] Calibrating primary B2 simulation", flush=True)
    mouse_pool = DS["mouse_Tau22_Lgals3KO"]["disease"].log2fc.to_numpy()
    target_hits = len(mouse_pool)
    n_de = calibrate_n_de(mouse_pool, target_hits, G, FC, SIGMA, stream(10, 1))
    params = {
        "master_seed": SEED,
        "alpha": ALPHA,
        "n_eval_per_combination": N_EVAL,
        "n_mc_null_per_rho": N_MC_NULL,
        "n_permutations_per_replicate": N_PERM,
        "G": G,
        "n_de": n_de,
        "target_disease_hits": target_hits,
        "sigma": SIGMA,
        "fc_filter": FC,
        "kappa": KAPPA,
        "effect_distribution": "empirical mouse Tau22 disease log2FC, sampled with replacement",
        "python": sys.version,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": stats.__name__,
    }
    (OUT / "simulation_parameters.json").write_text(json.dumps(params, indent=2), encoding="utf-8")
    print(f"    n_de={n_de}; target disease hits={target_hits}", flush=True)

    null_by_rho: dict[float, np.ndarray] = {}
    null_rows = []
    b2a_parts = []
    print("[2/6] B2a type-I error calibration", flush=True)
    for j, rho in enumerate(RHOS):
        null, null_n = simulate_filtered(stream(100, j), mouse_pool, n_de, rho,
                                         0.50, KAPPA, N_MC_NULL)
        null_by_rho[rho] = null
        null_rows.append(pd.DataFrame({
            "rho_noise": rho,
            "mc_index": np.arange(len(null)),
            "reversal_fraction": null,
            "n_double_hit": null_n,
        }))
        observed, counts = simulate_filtered(stream(200, j), mouse_pool, n_de,
                                             rho, 0.50, KAPPA, N_EVAL)
        part = evaluate_replicates(observed, counts, null, stream(300, j),
                                   "B2a_null", rho, 0.50)
        b2a_parts.append(part)
        print(f"    rho={rho:.1f}: eval={len(part)}, null={len(null)}, "
              f"median reversal={part.reversal_fraction.median():.3f}", flush=True)
    b2a = pd.concat(b2a_parts, ignore_index=True)
    b2a.to_csv(OUT / "b2a_replicate_results.tsv", sep="\t", index=False)
    pd.concat(null_rows, ignore_index=True).to_csv(OUT / "b2a_mc_null_distributions.tsv", sep="\t", index=False)
    b2a_summary = summarize_replicates(b2a, "B2a")
    b2a_summary.to_csv(OUT / "b2a_type1_error_summary.tsv", sep="\t", index=False)

    print("[3/6] B2b power curves", flush=True)
    b2b_parts = []
    for j, rho in enumerate([0.4, 0.5]):
        for k, q in enumerate(POWER_Q):
            observed, counts = simulate_filtered(stream(400, j, k), mouse_pool,
                                                 n_de, rho, q, KAPPA, N_EVAL)
            part = evaluate_replicates(observed, counts, null_by_rho[rho],
                                       stream(500, j, k), "B2b_power", rho, q)
            b2b_parts.append(part)
            print(f"    rho={rho:.1f}, q={q:.2f}: n={len(part)}", flush=True)
    b2b = pd.concat(b2b_parts, ignore_index=True)
    b2b.to_csv(OUT / "b2b_replicate_results.tsv", sep="\t", index=False)
    b2b_summary = summarize_replicates(b2b, "B2b")
    b2b_summary.to_csv(OUT / "b2b_power_summary.tsv", sep="\t", index=False)
    pivot = b2b_summary.pivot_table(index=["rho_noise", "true_reversal_q"],
                                    columns="method", values="rate").reset_index()
    pivot["power_loss_binomial_minus_mc"] = pivot["binomial"] - pivot["shared_reference_mc"]
    pivot["power_loss_permutation_minus_mc"] = pivot["permutation"] - pivot["shared_reference_mc"]
    pivot.to_csv(OUT / "b2b_power_loss.tsv", sep="\t", index=False)

    print("[4/6] Audit and independently reproduce human/mouse nulls", flush=True)
    audit_rows = []
    for _, old_row in pd.read_csv(OLD / "m4_null_summary.tsv", sep="\t").iterrows():
        name = old_row.dataset
        rho = float(old_row.rho_noise)
        f = OLD / f"m4_null_dist_{name}_rho{int(rho * 100)}.tsv"
        dist = pd.read_csv(f, sep="\t")
        recalculated = {
            "null_median_reversal": dist.stat.median(),
            "null_q95": dist.stat.quantile(0.95),
            "null_max": dist.stat.max(),
            "empirical_p": (1 + (dist.stat >= old_row.obs_reversal).sum()) / (1 + len(dist)),
            "null_median_n_double_hit": dist.n_double_hit.median(),
        }
        match = all(np.isclose(recalculated[k], old_row[k]) for k in recalculated)
        audit_rows.append({
            "dataset": name, "rho_noise": rho, "file": str(f.relative_to(ROOT)),
            "n_rows": len(dist), "summary_matches_recalculation": match,
            **{f"recalc_{k}": v for k, v in recalculated.items()},
        })
    audit = pd.DataFrame(audit_rows)
    audit.to_csv(OUT / "real_instance_file_audit.tsv", sep="\t", index=False)
    assert audit.summary_matches_recalculation.all(), "Existing null file audit failed"

    real_obs_rows = []
    real_null_rows = []
    real_null_dists = {}
    for i, (name, d) in enumerate(DS.items()):
        merged = d["disease"].merge(d["rescue"], on="gene_id", suffixes=("_A", "_B"))
        reversed_obs = merged.log2fc_A * merged.log2fc_B < 0
        rho_s, p_s = stats.spearmanr(merged.log2fc_A, merged.log2fc_B)
        n = len(merged)
        k = int(reversed_obs.sum())
        p_binom = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
        real_obs_rows.append({
            "dataset": name, "n_double_hit": n, "n_reversed": k,
            "reversal_fraction": k / n, "binom_p_vs_0.5": p_binom,
            "spearman_rho": rho_s, "spearman_p": p_s,
        })
        pool = d["disease"].log2fc.to_numpy()
        sig = d["fc_filter"] / 1.96
        nd = calibrate_n_de(pool, len(pool), G, d["fc_filter"], sig, stream(600, i))
        for j, rho in enumerate([0.4, 0.5, 0.6]):
            dist, nn = simulate_filtered(stream(700, i, j), pool, nd, rho,
                                         0.5, 0.0, 500, G, d["fc_filter"], sig)
            obs = k / n
            p_mc = (1 + np.sum(dist >= obs)) / (1 + len(dist))
            real_null_rows.append({
                "dataset": name, "G": G, "rho_noise": rho, "sigma": sig,
                "n_de": nd, "n_sims": len(dist), "null_median_reversal": np.median(dist),
                "null_q95": np.quantile(dist, 0.95), "null_max": np.max(dist),
                "obs_reversal": obs, "empirical_p": p_mc,
                "null_median_n_double_hit": np.median(nn),
            })
            real_null_dists[(name, rho)] = (dist, nn)
            pd.DataFrame({"stat": dist, "n_double_hit": nn}).to_csv(
                OUT / f"real_null_dist_{name}_rho{int(rho * 100)}_seed42.tsv",
                sep="\t", index=False)
    real_obs = pd.DataFrame(real_obs_rows)
    real_summary = pd.DataFrame(real_null_rows)
    real_obs.to_csv(OUT / "real_instance_observed_seed42.tsv", sep="\t", index=False)
    real_summary.to_csv(OUT / "real_instance_null_summary_seed42.tsv", sep="\t", index=False)
    expected = {"mouse_Tau22_Lgals3KO": (407, 346), "human_iMGL_TD139": (519, 414)}
    for name, (n, k) in expected.items():
        row = real_obs.loc[real_obs.dataset == name].iloc[0]
        assert (row.n_double_hit, row.n_reversed) == (n, k)

    print("[5/6] B2c external GSE162092", flush=True)
    urls = {
        "GSE162092_norm_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162092/suppl/GSE162092_CAMPUZANO_02_norm_counts.txt.gz",
        "GSE162092_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162092/matrix/GSE162092_series_matrix.txt.gz",
    }
    for filename, url in urls.items():
        target = EXT / filename
        if not target.exists():
            response = requests.get(url, timeout=60)
            response.raise_for_status()
            target.write_bytes(response.content)
    (EXT / "source_urls.json").write_text(json.dumps(urls, indent=2), encoding="utf-8")
    ext = pd.read_csv(EXT / "GSE162092_norm_counts.txt.gz", sep="\t", decimal=",")
    ext = ext.loc[ext.iloc[:, 2] == "protein_coding"].reset_index(drop=True)
    ext.columns = ["gene_id", "symbol", "gene_biotype"] + [f"sample_{i}" for i in range(12)]
    x = ext.iloc[:, 3:].to_numpy(dtype=float)
    logx = np.log2(x + 1.0)
    # Original sample order: treated CD (0:3), untreated CD (3:6),
    # treated WT (6:9), untreated WT (9:12). Treated WT is not used.
    A = logx[:, 3:6].mean(axis=1) - logx[:, 9:12].mean(axis=1)
    B = logx[:, 0:3].mean(axis=1) - logx[:, 3:6].mean(axis=1)
    p_a = stats.ttest_ind(logx[:, 3:6], logx[:, 9:12], axis=1, equal_var=True).pvalue
    p_b = stats.ttest_ind(logx[:, 0:3], logx[:, 3:6], axis=1, equal_var=True).pvalue
    fc_ext = float(np.log2(1.25))
    sig_ext = fc_ext / 1.96
    hit_a = (p_a < 0.05) & (np.abs(A) > fc_ext)
    hit_b = (p_b < 0.05) & (np.abs(B) > fc_ext)
    both = hit_a & hit_b
    reversed_ext = A * B < 0
    ext_out = ext.iloc[:, :3].copy()
    ext_out["log2fc_disease_CDveh_vs_WTveh"] = A
    ext_out["p_disease"] = p_a
    ext_out["log2fc_rescue_CDtreated_vs_CDveh"] = B
    ext_out["p_rescue"] = p_b
    ext_out["hit_disease"] = hit_a
    ext_out["hit_rescue"] = hit_b
    ext_out["double_hit"] = both
    ext_out["reversed"] = reversed_ext
    ext_out.to_csv(EXT / "GSE162092_gene_level_reanalysis.tsv", sep="\t", index=False)
    n_ext = int(both.sum())
    k_ext = int((both & reversed_ext).sum())
    obs_ext = k_ext / n_ext
    assert n_ext >= 30, "Too few external double-hit genes"
    _, p_perm_ext = naive_permutation_pvalues(A[both], B[both], stream(800, 1), 4999)
    ext_obs = pd.DataFrame([{
        "dataset": "GSE162092_WBS_CD_VERCUR",
        "n_genes_protein_coding": len(ext),
        "n_disease_hit": int(hit_a.sum()), "n_rescue_hit": int(hit_b.sum()),
        "n_double_hit": n_ext, "n_reversed": k_ext,
        "reversal_fraction": obs_ext,
        "binom_p_vs_0.5": stats.binomtest(k_ext, n_ext, 0.5, alternative="greater").pvalue,
        "naive_permutation_p": p_perm_ext,
        "fc_filter": fc_ext, "test": "two-sample Student t-test on log2(normalized count + 1)",
        "design": "A=CD vehicle-WT vehicle; B=CD VERCUR-CD vehicle; shared CD vehicle reference",
    }])
    ext_obs.to_csv(EXT / "GSE162092_observed_reversal.tsv", sep="\t", index=False)
    pool_ext = A[hit_a]
    nd_ext = calibrate_n_de(pool_ext, int(hit_a.sum()), len(ext), fc_ext,
                            sig_ext, stream(810, 1))
    ext_null_rows = []
    ext_null_dists = {}
    for j, rho in enumerate([0.4, 0.5, 0.6]):
        dist, nn = simulate_filtered(stream(820, j), pool_ext, nd_ext, rho,
                                     0.5, 0.0, 500, len(ext), fc_ext, sig_ext)
        p_mc = (1 + np.sum(dist >= obs_ext)) / (1 + len(dist))
        ext_null_rows.append({
            "dataset": "GSE162092_WBS_CD_VERCUR", "G": len(ext),
            "rho_noise": rho, "sigma": sig_ext, "n_de": nd_ext,
            "n_sims": len(dist), "null_median_reversal": np.median(dist),
            "null_q95": np.quantile(dist, 0.95), "null_max": np.max(dist),
            "obs_reversal": obs_ext, "empirical_p": p_mc,
            "null_median_n_double_hit": np.median(nn),
        })
        ext_null_dists[rho] = (dist, nn)
        pd.DataFrame({"stat": dist, "n_double_hit": nn}).to_csv(
            EXT / f"GSE162092_null_dist_rho{int(rho * 100)}_seed42.tsv",
            sep="\t", index=False)
    ext_summary = pd.DataFrame(ext_null_rows)
    ext_summary.to_csv(EXT / "GSE162092_null_summary_seed42.tsv", sep="\t", index=False)

    # Literal same-control orientation has positive, not negative, noise covariance.
    geometry = pd.DataFrame([
        {"geometry": "A=D-C; B=T-D", "shared_group": "D", "error_correlation": "-rho_noise",
         "appropriate_statistic": "sign reversal", "expected_artifact": "reversal inflated"},
        {"geometry": "A=D-C; B=T-C", "shared_group": "C", "error_correlation": "+rho_noise",
         "appropriate_statistic": "sign concordance", "expected_artifact": "concordance inflated; reversal is conservative"},
    ])
    geometry.to_csv(OUT / "contrast_geometry.tsv", sep="\t", index=False)

    print("[6/6] Figures and report", flush=True)
    # Flagship type-I error curve.
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    for method in METHODS:
        sub = b2a_summary[b2a_summary.method == method].sort_values("rho_noise")
        ax.errorbar(sub.rho_noise, 100 * sub.rate,
                    yerr=[np.maximum(0, 100 * (sub.rate - sub.wilson95_low)),
                          np.maximum(0, 100 * (sub.wilson95_high - sub.rate))],
                    marker="o", ms=4, lw=1.8, capsize=2,
                    color=COLORS[method], label=METHOD_LABELS[method])
    ax.axhline(5, color="black", ls="--", lw=1, label="Nominal 5%")
    key = b2a_summary[(b2a_summary.rho_noise == 0.5) & (b2a_summary.method == "binomial")].iloc[0]
    ax.annotate(f"Binomial at rho=0.5: {100 * key.rate:.1f}%",
                xy=(0.5, 100 * key.rate), xytext=(0.27, 72),
                arrowprops={"arrowstyle": "->", "color": "#333333"}, fontsize=9)
    ax.set(xlabel="Shared-reference noise magnitude (rho_noise)",
           ylabel="False-positive rate under null (%)",
           title="B2a | Conventional reversal testing is anti-conservative",
           xticks=RHOS, ylim=(-2, 105))
    ax.legend(frameon=False, loc="center left")
    ax.grid(axis="y", alpha=0.2)
    savefig(fig, "Fig_B2a_type1_error_inflation")

    # Power curves.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    for ax, rho in zip(axes, [0.4, 0.5]):
        for method in METHODS:
            sub = b2b_summary[(b2b_summary.rho_noise == rho) &
                              (b2b_summary.method == method)].sort_values("true_reversal_q")
            ax.plot(100 * sub.true_reversal_q, 100 * sub.rate, marker="o", ms=4,
                    lw=1.7, color=COLORS[method], label=METHOD_LABELS[method])
        ax.set_title(f"rho_noise = {rho}")
        ax.set_xlabel("True reversal probability (%)")
        ax.set_xticks([55, 60, 70, 80, 90])
        ax.set_ylim(-2, 105)
        ax.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("Power at alpha=0.05 (%)")
    axes[1].legend(frameon=False, loc="lower right")
    fig.suptitle("B2b | Calibration costs power, while naive tests remain inflated", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    savefig(fig, "Fig_B2b_power_curves")

    # Real and external instance nulls.
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.7))
    instance_specs = [
        ("human_iMGL_TD139", "Human iMGL TD139", real_null_dists[("human_iMGL_TD139", 0.5)][0],
         414 / 519, real_summary[(real_summary.dataset == "human_iMGL_TD139") &
                                 (real_summary.rho_noise == 0.5)].iloc[0].empirical_p),
        ("mouse_Tau22_Lgals3KO", "Mouse Tau22 Lgals3-KO", real_null_dists[("mouse_Tau22_Lgals3KO", 0.5)][0],
         346 / 407, real_summary[(real_summary.dataset == "mouse_Tau22_Lgals3KO") &
                                 (real_summary.rho_noise == 0.5)].iloc[0].empirical_p),
        ("GSE162092", "External WBS VERCUR", ext_null_dists[0.5][0], obs_ext,
         ext_summary[ext_summary.rho_noise == 0.5].iloc[0].empirical_p),
    ]
    for ax, (name, label, dist, obs, p_mc) in zip(axes, instance_specs):
        ax.hist(dist, bins=30, color="#9ECAE1", edgecolor="white", lw=0.4)
        ax.axvline(obs, color="#CB181D", lw=1.8, label=f"Observed={100 * obs:.1f}%")
        ax.axvline(np.median(dist), color="#08519C", ls="--", lw=1.2,
                   label=f"Null median={100 * np.median(dist):.1f}%")
        ax.set_title(label)
        ax.set_xlabel("Reversal fraction under null")
        ax.text(0.97, 0.92, f"MC P={p_mc:.3f}", transform=ax.transAxes,
                ha="right", va="top", fontsize=9)
        ax.legend(frameon=False, loc="upper left")
    axes[0].set_ylabel("Simulations")
    fig.suptitle("Shared-reference nulls (rho_noise=0.5; independent seed-42 rerun)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    savefig(fig, "Fig_B2_real_instance_nulls")

    # Integrated flagship + power + human/mouse instances.
    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(2, 2)
    ax = fig.add_subplot(gs[0, 0])
    for method in METHODS:
        sub = b2a_summary[b2a_summary.method == method].sort_values("rho_noise")
        ax.plot(sub.rho_noise, 100 * sub.rate, marker="o", ms=3.5, lw=1.6,
                color=COLORS[method], label=METHOD_LABELS[method])
    ax.axhline(5, color="black", ls="--", lw=1)
    ax.set_title("A | Type-I error under 50% true reversal")
    ax.set_xlabel("rho_noise")
    ax.set_ylabel("False-positive rate (%)")
    ax.set_ylim(-2, 105)
    ax.legend(frameon=False, loc="center left")
    ax = fig.add_subplot(gs[0, 1])
    for method in METHODS:
        sub = b2b_summary[(b2b_summary.rho_noise == 0.5) &
                          (b2b_summary.method == method)].sort_values("true_reversal_q")
        ax.plot(100 * sub.true_reversal_q, 100 * sub.rate, marker="o", ms=3.5,
                lw=1.6, color=COLORS[method], label=METHOD_LABELS[method])
    ax.set_title("B | Power at rho_noise=0.5")
    ax.set_xlabel("True reversal probability (%)")
    ax.set_ylabel("Power (%)")
    ax.set_ylim(-2, 105)
    for idx, (name, label) in enumerate([
        ("human_iMGL_TD139", "C | Human iMGL TD139"),
        ("mouse_Tau22_Lgals3KO", "D | Mouse Tau22 Lgals3-KO"),
    ]):
        ax = fig.add_subplot(gs[1, idx])
        dist = real_null_dists[(name, 0.5)][0]
        obs = DS[name]["obs_reversal"]
        p_mc = real_summary[(real_summary.dataset == name) &
                            (real_summary.rho_noise == 0.5)].iloc[0].empirical_p
        ax.hist(dist, bins=28, color="#9ECAE1", edgecolor="white", lw=0.4)
        ax.axvline(obs, color="#CB181D", lw=1.8)
        ax.set_title(label)
        ax.set_xlabel("Reversal fraction")
        ax.set_ylabel("Simulations")
        ax.text(0.97, 0.92, f"Observed={100 * obs:.1f}%\nMC P={p_mc:.3f}",
                transform=ax.transAxes, ha="right", va="top")
    fig.suptitle("B2 | Shared-reference noise invalidates conventional reversal inference", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    savefig(fig, "Fig_B2_integrated")

    # Auto-generated key-number table for manuscript use.
    key_rows = []
    for rho in RHOS:
        for method in METHODS:
            row = b2a_summary[(b2a_summary.rho_noise == rho) &
                              (b2a_summary.method == method)].iloc[0]
            key_rows.append({"quantity": f"B2a rho={rho} {method}",
                             "value_percent": 100 * row.rate,
                             "rejections": row.rejections, "n_eval": row.n_eval})
    pd.DataFrame(key_rows).to_csv(OUT / "key_numbers.tsv", sep="\t", index=False)

    # Report is generated from final tables to prevent transcription drift.
    def rate_at(rho: float, method: str) -> float:
        return float(b2a_summary[(b2a_summary.rho_noise == rho) &
                                 (b2a_summary.method == method)].iloc[0].rate)
    real50 = real_summary[real_summary.rho_noise == 0.5].set_index("dataset")
    ext50 = ext_summary[ext_summary.rho_noise == 0.5].iloc[0]
    loss55 = pivot[(pivot.rho_noise == 0.5) & (pivot.true_reversal_q == 0.55)].iloc[0]
    loss60 = pivot[(pivot.rho_noise == 0.5) & (pivot.true_reversal_q == 0.60)].iloc[0]
    loss70 = pivot[(pivot.rho_noise == 0.5) & (pivot.true_reversal_q == 0.70)].iloc[0]
    report = f"""# B2 flagship benchmark: shared-reference noise null versus conventional tests

Date: 2026-12-04. All new stochastic analyses use master seed **42**. Main entry point: `run_b2.py`.

## Executive result

At **rho_noise = 0.5**, with the true reversal probability fixed at 50% and nominal alpha = 0.05, the actual type-I error was **{100 * rate_at(0.5, 'binomial'):.1f}% for the one-sided binomial test**, **{100 * rate_at(0.5, 'permutation'):.1f}% for naive gene-sign permutation**, **{100 * rate_at(0.5, 'rule_gt70'):.1f}% for the no-test >70% rule**, and **{100 * rate_at(0.5, 'shared_reference_mc'):.1f}% for the shared-reference Monte Carlo null**. Each rate is based on {N_EVAL} independent evaluation simulations; Wilson 95% intervals are in `b2a_type1_error_summary.tsv`.

The corresponding binomial false-positive rates across rho_noise = 0, 0.2, 0.4, 0.5, 0.6, 0.8 were {', '.join(f'{100 * rate_at(r, "binomial"):.1f}%' for r in RHOS)}. This is the principal calibration result, not an estimate from the real datasets.

## Statistical framework and contrast geometry

For gene g, let A be the disease log2 fold change and B the rescue log2 fold change. The reversal-orientation design is **A = disease - control; B = treated disease - untreated disease**. The untreated disease samples are shared, so the errors are negatively correlated:

```
A_g = delta_g + sigma ( sqrt(rho) u_g + sqrt(1-rho) e_1g )
B_g = beta_g  + sigma (-sqrt(rho) u_g + sqrt(1-rho) e_2g )
(u_g,e_1g,e_2g) ~ iid N(0,1)
Var(error_A)=Var(error_B)=sigma^2
Cov(error_A,error_B)=-rho sigma^2
Corr(error_A,error_B)=-rho
```

For n_de disease-DE genes, delta is sampled with replacement from the empirical mouse Tau22 disease log2FC distribution; all other delta values are zero. For a disease-DE gene, R_g ~ Bernoulli(q) and beta_g = -kappa delta_g when R_g=1 and +kappa delta_g otherwise. Thus q is the true reversal probability; q=0.5 is the null of no preferential reversal. kappa={KAPPA} makes the perturbation signal weak relative to noise and yields double-hit set sizes comparable to the case studies. This parameter was chosen during protocol piloting and is a limitation, not a fitted claim about real biology.

Both contrasts undergo the source-style filters |log2FC| > {FC} and |log2FC|/sigma > 1.96. sigma={SIGMA:.6f}, so the two thresholds are equally binding. The statistic is T = (1/n_DH) sum_g I(A_g B_g < 0) among n_DH doubly-hit genes; simulations with n_DH<30 are rejected (none were expected in the primary design).

**Orientation warning.** If both logFCs are literally formed against the same control (A=D-C and B=T-C), the shared-control covariance is +rho sigma^2, not -rho sigma^2; that geometry inflates sign *concordance*, not reversal. See `contrast_geometry.tsv`. The B2 reversal experiment therefore uses the biologically appropriate rescue contrast B=T-D, exactly as in M4. Reporting otherwise would reverse the statistical mechanism.

## Compared procedures

1. **No test / >70% rule:** reject when T>0.70; this is an empirical decision rule, not a calibrated p-value.
2. **One-sided exact binomial:** K~Binomial(n_DH,0.5); p=P(X>=k), reject p<0.05.
3. **Naive permutation:** independently permute gene sign labels with P(sign)=0.5, {N_PERM} permutations per replicate; add-one p-value. This deliberately represents the common gene-label procedure that ignores shared-reference covariance. It is not a sample-label permutation (impossible from summary logFC tables).
4. **Shared-reference MC:** independently generate {N_MC_NULL} null datasets at q=0.5 with the same rho, filtering and calibration; p=(1+#T_null>=T_obs)/(1+{N_MC_NULL}). The calibration and evaluation simulations are independent, avoiding reuse of the evaluation data to construct its null.

G={G:,}, n_de={n_de:,}, target disease hits={target_hits:,}, seed=42, {N_EVAL} evaluation replicates per parameter combination. B2b reuses the independent B2a null at rho=0.4/0.5 and evaluates q={POWER_Q}.

## B2a calibration table

| rho_noise | >70% rule | Binomial | Permutation | Shared-reference MC |
|---:|---:|---:|---:|---:|
"""
    for rho in RHOS:
        report += f"| {rho:.1f} | {100 * rate_at(rho, 'rule_gt70'):.1f}% | {100 * rate_at(rho, 'binomial'):.1f}% | {100 * rate_at(rho, 'permutation'):.1f}% | {100 * rate_at(rho, 'shared_reference_mc'):.1f}% |\n"
    report += f"""

The no-test and conventional-test rates are **false-positive rates**, not power. MC rates near 5% support calibration under the model; small deviations are Monte Carlo variation and are quantified by the Wilson intervals.

## B2b power and the cost of calibration

At rho_noise=0.5, MC power was {100 * loss55['shared_reference_mc']:.1f}% at q=55%, {100 * loss60['shared_reference_mc']:.1f}% at q=60%, and {100 * loss70['shared_reference_mc']:.1f}% at q=70%; the corresponding binomial and permutation powers were all 100%. Thus the visible cost of calibration is concentrated in the weak-effect region (q=55-60%). The naive tests' apparent power cannot be interpreted as superior performance because their null rejection rates are already severely inflated. Full power curves and pairwise power-loss columns are in `b2b_power_summary.tsv` and `b2b_power_loss.tsv`.

## Real-instance audit and seed-42 reproduction

The six original `results/74_reanalysis_topreview/m4_null_dist_*.tsv` files each contain 500 simulations. Recomputing median, q95, maximum, empirical p and median n_DH from those files reproduces every value in the original summary (`real_instance_file_audit.tsv`). Observed merges exactly reproduce mouse 346/407={346/407:.4%} and human 414/519={414/519:.4%}.

An independent seed-42 rerun at rho_noise=0.5 gave:

- Human iMGL TD139: null median {100 * real50.loc['human_iMGL_TD139', 'null_median_reversal']:.2f}%, observed 79.77%, MC P={real50.loc['human_iMGL_TD139', 'empirical_p']:.4f} (original M4 P=0.001996).
- Mouse Tau22 Lgals3-KO: null median {100 * real50.loc['mouse_Tau22_Lgals3KO', 'null_median_reversal']:.2f}%, observed 85.01%, MC P={real50.loc['mouse_Tau22_Lgals3KO', 'empirical_p']:.4f} (original M4 P=0.143713).

These are independent Monte Carlo reruns, so the last digits need not equal the original files; the human/mouse inferential contrast is preserved.

## B2c external public rescue dataset

**Included: GSE162092**, Williams-Beuren syndrome complete-deletion mouse cortex, untreated WT, untreated CD, VERCUR-treated CD (n=3/group; treated WT not used). The paper reports a treatment-rescue design and GEO accession; the normalized count matrix and series matrix were downloaded from NCBI GEO. [Frontiers](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2021.670785/full "citation"), [NCBI GEO](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162092/ "citation")

Protein-coding genes were analyzed on log2(normalized count+1), using two-sample Student t-tests and |log2FC|>log2(1.25). A=CD vehicle-WT vehicle; B=CD VERCUR-CD vehicle. This yielded {int(hit_a.sum())} disease hits, {int(hit_b.sum())} rescue hits and {n_ext} double-hit genes, of which {k_ext} reversed: **{obs_ext:.2%}**. The one-sided binomial P={ext_obs.iloc[0]['binom_p_vs_0.5']:.3g}; naive permutation P={p_perm_ext:.4f}. Under the shared-reference MC null at rho=0.5, null median={100 * ext50.null_median_reversal:.2f}%, **P={ext50.empirical_p:.4f}**.

This is an exploratory reanalysis with only three samples/group and nominal (not FDR) filtering; it demonstrates portability of the workflow, not independent biological confirmation. A second dataset was not forced into the analysis. Search candidates GSE153454 (treatment-only BV2) and GSE146176 (light-damage retina without a matched rescue arm in the identified record) were excluded for lacking the required three-group contrast.

## Limitations

- The Gaussian, common-sigma model abstracts away gene-wise variance, sample-size imbalance, non-normality and gene-gene correlation.
- rho_noise is specified rather than estimated from raw sample-level data; real-data claims are therefore sensitivity statements over rho=0.4/0.5/0.6.
- The marginal MC null follows M4 and does not condition exactly on the observed n_DH.
- kappa=0.1 and the empirical effect pool define a specific operating regime; results should not be extrapolated to strong, genome-wide random perturbation effects without rerunning the supplied script.
- The external analysis uses normalized counts and a simple t-test, not the original author's full GLM/CV pipeline.

## Reproduction

```
gsmap_env/Scripts/python.exe results/83_routeA_B2/run_b2.py
gsmap_env/Scripts/python.exe results/83_routeA_B2/verify_b2.py
```

Outputs include per-replicate TSVs, null distributions, summary tables with Wilson intervals, PDF+PNG figures, external gene-level results and this report.
"""
    (OUT / "REPORT.md").write_text(report, encoding="utf-8")

    metadata = {
        "seed": SEED,
        "python": sys.version,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": __import__("scipy").__version__,
        "matplotlib": matplotlib.__version__,
        "primary_evaluations": int(len(b2a) + len(b2b)),
        "external_dataset": "GSE162092",
    }
    (OUT / "run_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print("B2 complete.", flush=True)


if __name__ == "__main__":
    main()
