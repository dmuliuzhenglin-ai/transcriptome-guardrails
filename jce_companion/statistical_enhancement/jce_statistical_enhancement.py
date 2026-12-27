#!/usr/bin/env python3
"""JCE-oriented dependency-aware summaries for the transcriptome audit.

The script deliberately separates:
1. descriptive Wilson intervals for independent Bernoulli summaries;
2. cluster-block sensitivity resampling where the sampling unit is repeated;
3. a simple platform-uniform random-gene overlap baseline; and
4. repeated grouped-CV uncertainty descriptions that do not treat folds or
   repeats as independent validation studies.

All inputs are existing local audit/B3 files. No raw expression matrix is
refit and no new stochastic disease-model simulation is performed.
"""
from __future__ import annotations

import json
import math
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

SEED = 20261227
N_BOOT = 10000
ROOT = Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究")
OLD_OUT = ROOT / "2026-12-13_GigaScience_Revision" / "audit_rebuild" / "output"
BMC_AUDIT = ROOT / "2026-12-26_BMC_MRM_Final" / "BMC_MRM_Submission_Package_HOLD" / "04_Audit_Evidence"
B3 = ROOT / "methods_paper" / "reanalysis_v1.0" / "B3"
OUT = Path(__file__).resolve().parent


def wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n <= 0:
        return (math.nan, math.nan)
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, center - half), min(1.0, center + half))


def auc_rank(y, score) -> float:
    """AUC by the Mann-Whitney rank statistic, with midranks for ties."""
    y = np.asarray(y)
    s = np.asarray(score, dtype=float)
    n1 = int(np.sum(y == 1))
    n0 = int(np.sum(y == 0))
    if n1 == 0 or n0 == 0:
        return math.nan
    order = np.argsort(s, kind="mergesort")
    ranks = np.empty(len(s), dtype=float)
    ss = s[order]
    i = 0
    rank_pos = 1
    while i < len(ss):
        j = i + 1
        while j < len(ss) and ss[j] == ss[i]:
            j += 1
        avg_rank = (rank_pos + (rank_pos + (j - i) - 1)) / 2.0
        ranks[order[i:j]] = avg_rank
        rank_pos += j - i
        i = j
    rank_sum_pos = float(np.sum(ranks[y == 1]))
    u = rank_sum_pos - n1 * (n1 + 1) / 2.0
    return u / (n1 * n0)


def percentile(values, q):
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return math.nan
    return float(np.percentile(a, q))


def cluster_bootstrap(blocks: dict[str, list[int]], seed: int = SEED, n_boot: int = N_BOOT):
    """Resample whole design blocks.

    With very few blocks the percentile interval is a design sensitivity
    interval, not a population confidence interval.
    """
    rng = random.Random(seed)
    keys = list(blocks)
    block_values = {k: np.asarray(v, dtype=float) for k, v in blocks.items()}
    estimates = []
    for _ in range(n_boot):
        chosen = [rng.choice(keys) for _ in keys]
        x = np.concatenate([block_values[k] for k in chosen])
        estimates.append(float(np.mean(x)))
    return {
        "n_clusters": len(keys),
        "estimate": float(np.mean(np.concatenate(list(block_values.values())))),
        "bootstrap_p2_5": percentile(estimates, 2.5),
        "bootstrap_p97_5": percentile(estimates, 97.5),
        "interval_type": "cluster-block percentile sensitivity; clusters resampled with replacement",
    }


def q1(x):
    return percentile(x, 25)


def q3(x):
    return percentile(x, 75)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    overlap = pd.read_csv(OLD_OUT / "overlap_long.csv")
    summary = pd.read_csv(OLD_OUT / "pipeline_summary.csv")
    mapping = pd.read_csv(OLD_OUT / "mapping_table.csv")

    # ---------- 1. Wilson intervals for reported proportions ----------
    endpoints = [
        ("literature_explicit_threshold_and_complete_list", 3, 65),
        ("pipeline_zero_overlap_with_every_list", 45, 150),
        ("matched_dataset_list_pair_zero_overlap", 101, 210),
        ("same_dataset_same_contrast_pair_zero_overlap", 18, 60),
        ("same_contrast_nonempty_pair_zero_overlap", 6, 48),
        ("b2_shared_reference_null_rejection", 59, 1000),
    ]
    prop_rows = []
    for name, k, n in endpoints:
        lo, hi = wilson(k, n)
        prop_rows.append({
            "endpoint": name,
            "events": k,
            "denominator": n,
            "percent": 100 * k / n,
            "wilson95_low_pct": 100 * lo,
            "wilson95_high_pct": 100 * hi,
            "interpretation": "Naive binomial interval; does not adjust for shared datasets, contrasts, controls, lists, or repeated folds.",
        })
    prop_df = pd.DataFrame(prop_rows)
    prop_df.to_csv(OUT / "jce_wilson_intervals.csv", index=False)

    # ---------- 2. Dependency-aware block sensitivity resampling ----------
    zero_deg = set(summary.loc[summary.n_deg == 0, "pipeline_id"])
    ov = overlap.merge(
        summary[["pipeline_id", "engine", "rule", "fc", "n_deg"]],
        on="pipeline_id", suffixes=("", "_summary")
    )
    # The overlap file already carries n_deg; prefer the pipeline summary.
    if "n_deg_summary" in ov.columns:
        ov["n_deg"] = ov["n_deg_summary"]
        ov = ov.drop(columns=["n_deg_summary"])

    # 2a. Pipeline-level all-list zero endpoint, blocked by contrast.
    pipe_zero = (
        ov.groupby(["pipeline_id", "contrast", "dataset"], as_index=False)
          .agg(all_lists_zero=("overlap_n", lambda x: bool(np.all(np.asarray(x) == 0))))
    )
    contrast_blocks = {
        c: g.all_lists_zero.astype(int).tolist()
        for c, g in pipe_zero.groupby("contrast")
    }
    boot_rows = []
    res = cluster_bootstrap(contrast_blocks, seed=SEED + 1)
    res.update({
        "endpoint": "pipeline_zero_overlap_with_every_list",
        "block_variable": "contrast",
        "unit": "pipeline",
        "note": "Five designed contrasts; bootstrap is discrete and descriptive.",
    })
    boot_rows.append(res)

    # Match level used by the archived stratified script.
    def match_level(row):
        if row.contrast == "C3" and row.published_list == "yang2024":
            return "L1_same_dataset_same_contrast"
        if row.contrast == "C2" and row.published_list == "sun2024":
            return "L1_same_dataset_same_contrast"
        return "L2_same_dataset_diff_contrast_or_rule"

    sd = ov[ov.same_dataset].copy()
    sd["match_level"] = sd.apply(match_level, axis=1)
    sd["zero_overlap"] = sd.overlap_n.eq(0).astype(int)
    sd["zero_deg_pipeline"] = sd.pipeline_id.isin(zero_deg)
    sd["block"] = sd.contrast + "__" + sd.published_list

    pair_blocks = {b: g.zero_overlap.tolist() for b, g in sd.groupby("block")}
    res = cluster_bootstrap(pair_blocks, seed=SEED + 2)
    res.update({
        "endpoint": "matched_dataset_list_pair_zero_overlap",
        "block_variable": "contrast_x_published_list",
        "unit": "pipeline-list comparison",
        "note": "Repeated pipelines and thresholds within each contrast-list block are not independent.",
    })
    boot_rows.append(res)

    l1 = sd[sd.match_level == "L1_same_dataset_same_contrast"].copy()
    l1_blocks = {b: g.zero_overlap.tolist() for b, g in l1.groupby("block")}
    res = cluster_bootstrap(l1_blocks, seed=SEED + 3)
    res.update({
        "endpoint": "same_dataset_same_contrast_pair_zero_overlap",
        "block_variable": "contrast_x_published_list",
        "unit": "pipeline-list comparison",
        "note": "Only two contrast-list blocks; no stable population CI. Contrast-specific rates should be shown.",
    })
    boot_rows.append(res)

    clean = l1[~l1.zero_deg_pipeline].copy()
    clean_blocks = {b: g.zero_overlap.tolist() for b, g in clean.groupby("block")}
    res = cluster_bootstrap(clean_blocks, seed=SEED + 4)
    res.update({
        "endpoint": "same_contrast_nonempty_pair_zero_overlap",
        "block_variable": "contrast_x_published_list",
        "unit": "pipeline-list comparison",
        "note": "Only two blocks and one block has no zero-overlap event; no stable population CI.",
    })
    boot_rows.append(res)
    boot_df = pd.DataFrame(boot_rows)[[
        "endpoint", "block_variable", "unit", "n_clusters", "estimate",
        "bootstrap_p2_5", "bootstrap_p97_5", "interval_type", "note"
    ]]
    boot_df.to_csv(OUT / "jce_cluster_sensitivity.csv", index=False)

    contrast_rates = []
    for (level, contrast, plist), g in sd.groupby(["match_level", "contrast", "published_list"]):
        g2 = g[~g.zero_deg_pipeline]
        contrast_rates.append({
            "match_level": level,
            "contrast": contrast,
            "published_list": plist,
            "n": len(g),
            "zero_overlap_n": int(g.zero_overlap.sum()),
            "zero_overlap_pct": 100 * g.zero_overlap.mean(),
            "nonempty_n": len(g2),
            "nonempty_zero_n": int(g2.zero_overlap.sum()),
            "nonempty_zero_pct": (100 * g2.zero_overlap.mean() if len(g2) else math.nan),
        })
    pd.DataFrame(contrast_rates).to_csv(OUT / "jce_match_strata.csv", index=False)

    # ---------- 3. Platform-uniform random-list baseline ----------
    def read_symbols(path: Path, column: str) -> set[str]:
        df = pd.read_csv(path)
        vals = df[column].dropna().astype(str).str.strip().str.upper()
        return {v for v in vals if v and v not in {"NAN", ""}}

    universes = {
        "GPL570": read_symbols(OLD_OUT / "map_GPL570.csv", "SYMBOL"),
        "GPL10558": read_symbols(OLD_OUT / "map_GPL10558.csv", "SYMBOL"),
    }
    platform_by_contrast = {
        "C1": "GPL570", "C2": "GPL570",
        "C3": "GPL10558", "C4": "GPL10558", "C5": "GPL10558",
    }
    published_lists = {
        "yang2024": read_symbols(OLD_OUT / "list_yang2024.csv", "symbol"),
        "sun2024": read_symbols(OLD_OUT / "list_sun2024.csv", "symbol"),
        "zhang2025": read_symbols(OLD_OUT / "list_zhang2025.csv", "symbol"),
    }

    baseline_rows = []
    for _, r in sd.iterrows():
        platform = platform_by_contrast[r.contrast]
        U = universes[platform]
        Lall = published_lists[r.published_list]
        L = Lall & U
        M = len(U)
        N = len(L)
        K = int(r.n_deg)
        k = int(r.overlap_n)
        # Hypergeometric support requires k <= min(K,N); exported overlap and
        # n_deg are symbol-level, but cap defensively if annotation duplicates
        # or parsing differences create a one-symbol mismatch.
        k_used = min(k, K, N)
        expected = N * K / M if M else math.nan
        p_enrich = hypergeom.sf(k_used - 1, M, N, K) if M and K >= 0 and N >= 0 else math.nan
        baseline_rows.append({
            "pipeline_id": r.pipeline_id,
            "contrast": r.contrast,
            "published_list": r.published_list,
            "match_level": match_level(r),
            "zero_deg_pipeline": r.pipeline_id in zero_deg,
            "platform": platform,
            "universe_symbols": M,
            "published_list_symbols_on_platform": N,
            "deg_symbols": K,
            "observed_overlap": k,
            "expected_overlap_uniform": expected,
            "observed_minus_expected": k - expected if np.isfinite(expected) else math.nan,
            "hypergeom_upper_tail_p": p_enrich,
            "jaccard": r.jaccard,
        })
    base_df = pd.DataFrame(baseline_rows)
    base_df.to_csv(OUT / "jce_random_overlap_baseline.csv", index=False)

    primary_base = base_df[
        (base_df.match_level == "L1_same_dataset_same_contrast") &
        (~base_df.zero_deg_pipeline)
    ]
    baseline_summary = []
    for scope, g in [
        ("all_matched_same_dataset", base_df),
        ("L1_same_contrast", base_df[base_df.match_level == "L1_same_dataset_same_contrast"]),
        ("L1_nonempty", primary_base),
    ]:
        baseline_summary.append({
            "scope": scope,
            "n_comparisons": len(g),
            "median_observed_overlap": float(g.observed_overlap.median()),
            "median_expected_uniform_overlap": float(g.expected_overlap_uniform.median()),
            "median_observed_minus_expected": float(g.observed_minus_expected.median()),
            "n_observed_above_95pct_uniform": int((g.hypergeom_upper_tail_p < 0.05).sum()),
            "note": "Uniform-gene null; not expression-detectability, direction, or pathway matched.",
        })
    pd.DataFrame(baseline_summary).to_csv(OUT / "jce_random_overlap_summary.csv", index=False)

    # ---------- 4. Repeated grouped CV uncertainty ----------
    pred = pd.read_csv(B3 / "derivation_nested_cv_predictions.tsv", sep="\t")
    repeat_metrics = pd.read_csv(B3 / "derivation_nested_cv_repeat_metrics.tsv", sep="\t")
    fold_metrics = pd.read_csv(B3 / "derivation_nested_cv_fold_metrics.tsv", sep="\t")

    cv_rows = []
    for method, rg in repeat_metrics.groupby("method"):
        aucs = rg.pooled_auc.to_numpy(float)
        cv_rows.append({
            "analysis": "GSE168375 nested grouped CV",
            "model": method,
            "summary_level": "repeat-pooled AUC",
            "n": len(aucs),
            "mean": float(np.mean(aucs)),
            "sd_across_repeats": float(np.std(aucs, ddof=1)),
            "median": float(np.median(aucs)),
            "q1": q1(aucs),
            "q3": q3(aucs),
            "min": float(np.min(aucs)),
            "max": float(np.max(aucs)),
            "interval_2_5": math.nan,
            "interval_97_5": math.nan,
            "interval_basis": "Descriptive repeat range/IQR; five repeats reuse the same analysis groups and are not independent studies.",
        })

    # Conditional group bootstrap within each repeat. This captures test-group
    # composition conditional on fitted fold models, not training-fold/model
    # selection uncertainty and not repeated-CV dependence.
    boot_lo_by_method = defaultdict(list)
    boot_hi_by_method = defaultdict(list)
    for (repeat, method), g in pred.groupby(["repeat", "method"]):
        groups = g[["analysis_group_id", "label", "score"]].drop_duplicates("analysis_group_id")
        pos = groups.loc[groups.label == 1, ["analysis_group_id", "score"]].to_numpy()
        neg = groups.loc[groups.label == 0, ["analysis_group_id", "score"]].to_numpy()
        vals = []
        for _ in range(2000):
            pi = rng.integers(0, len(pos), len(pos))
            ni = rng.integers(0, len(neg), len(neg))
            sample = np.vstack([pos[pi], neg[ni]])
            vals.append(auc_rank(sample[:, 1].astype(int) if False else np.r_[np.ones(len(pos)), np.zeros(len(neg))],
                                 sample[:, 1].astype(float)))
        lo, hi = percentile(vals, 2.5), percentile(vals, 97.5)
        boot_lo_by_method[method].append(lo)
        boot_hi_by_method[method].append(hi)

    for method in sorted(set(pred.method)):
        fm = fold_metrics.loc[fold_metrics.method == method, "auc"].to_numpy(float)
        cv_rows.append({
            "analysis": "GSE168375 outer folds",
            "model": method,
            "summary_level": "fold AUC",
            "n": len(fm),
            "mean": float(np.mean(fm)),
            "sd_across_folds": float(np.std(fm, ddof=1)),
            "median": float(np.median(fm)),
            "q1": q1(fm),
            "q3": q3(fm),
            "min": float(np.min(fm)),
            "max": float(np.max(fm)),
            "interval_2_5": math.nan,
            "interval_97_5": math.nan,
            "interval_basis": "Descriptive fold distribution; folds within and across repeats overlap in training/test groups.",
        })
        cv_rows.append({
            "analysis": "GSE168375 conditional group bootstrap",
            "model": method,
            "summary_level": "median of repeat-specific stratified group-bootstrap 95% intervals",
            "n": len(boot_lo_by_method[method]),
            "mean": math.nan,
            "sd_across_repeats": math.nan,
            "median": math.nan,
            "q1": float(np.median(boot_lo_by_method[method])),
            "q3": float(np.median(boot_hi_by_method[method])),
            "min": math.nan,
            "max": math.nan,
            "interval_2_5": float(np.median(boot_lo_by_method[method])),
            "interval_97_5": float(np.median(boot_hi_by_method[method])),
            "interval_basis": "Conditional on each repeat/fold fitting process; not a full nested-CV or patient-population CI.",
        })

    blood_rep_path = B3 / "blood_cv_repeat_metrics.tsv"
    if blood_rep_path.exists():
        blood_rep = pd.read_csv(blood_rep_path, sep="\t")
        for model, g in blood_rep.groupby("model"):
            aucs = g.pooled_auc.to_numpy(float)
            cv_rows.append({
                "analysis": "GSE143272 blood grouped CV",
                "model": model,
                "summary_level": "repeat-pooled AUC",
                "n": len(aucs),
                "mean": float(np.mean(aucs)),
                "sd_across_repeats": float(np.std(aucs, ddof=1)),
                "median": float(np.median(aucs)),
                "q1": q1(aucs),
                "q3": q3(aucs),
                "min": float(np.min(aucs)),
                "max": float(np.max(aucs)),
                "interval_2_5": math.nan,
                "interval_97_5": math.nan,
                "interval_basis": "Ten repeated grouped-CV runs; repeats reuse donors and are not independent validation cohorts.",
            })
    cv_df = pd.DataFrame(cv_rows)
    cv_df.to_csv(OUT / "jce_repeated_cv_uncertainty.csv", index=False)

    # ---------- 5. Machine-readable run summary ----------
    summary_json = {
        "seed": SEED,
        "bootstrap_iterations": N_BOOT,
        "inputs": {
            "overlap_long": str(OLD_OUT / "overlap_long.csv"),
            "pipeline_summary": str(OLD_OUT / "pipeline_summary.csv"),
            "mapping_table": str(OLD_OUT / "mapping_table.csv"),
            "GPL570": str(OLD_OUT / "map_GPL570.csv"),
            "GPL10558": str(OLD_OUT / "map_GPL10558.csv"),
            "b3_predictions": str(B3 / "derivation_nested_cv_predictions.tsv"),
            "b3_repeat_metrics": str(B3 / "derivation_nested_cv_repeat_metrics.tsv"),
            "b3_fold_metrics": str(B3 / "derivation_nested_cv_fold_metrics.tsv"),
        },
        "outputs": [
            "jce_wilson_intervals.csv",
            "jce_cluster_sensitivity.csv",
            "jce_match_strata.csv",
            "jce_random_overlap_baseline.csv",
            "jce_random_overlap_summary.csv",
            "jce_repeated_cv_uncertainty.csv",
        ],
        "interpretation_boundaries": [
            "The 150 pipelines are a designed computational grid, not an independent random sample of studies.",
            "Only five epilepsy transcriptome contrasts and three published gene lists are represented.",
            "The platform-uniform hypergeometric null does not match expression abundance, detection power, effect direction, or pathway selection.",
            "Repeated CV folds and repeats share analysis groups; fold AUCs must not be treated as independent observations.",
            "The contamination gate was fixed before nested CV; gate selection uncertainty is not included in model CV intervals.",
            "GSE32534 leave-one-out contrasts share nine of ten samples and do not support an independent-binomial CI.",
        ],
    }
    (OUT / "jce_statistical_enhancement_summary.json").write_text(
        json.dumps(summary_json, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print("=== Wilson intervals ===")
    print(prop_df.to_string(index=False))
    print("\n=== Cluster sensitivity ===")
    print(boot_df.to_string(index=False))
    print("\n=== Match strata ===")
    print(pd.DataFrame(contrast_rates).to_string(index=False))
    print("\n=== Random overlap summary ===")
    print(pd.DataFrame(baseline_summary).to_string(index=False))
    print("\n=== CV uncertainty ===")
    print(cv_df.to_string(index=False))


if __name__ == "__main__":
    main()
