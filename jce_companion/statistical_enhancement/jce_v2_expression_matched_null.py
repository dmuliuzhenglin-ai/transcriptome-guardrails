#!/usr/bin/env python3
"""Detection/expression-stratified overlap null for the JCE revision.

Three nested backgrounds are reported so denominators are auditable:

1. platform-uniform: every mapped symbol on the source platform is equally
   likely (the original hypergeometric baseline);
2. detected-only: symbols present in the parsed expression matrix (for
   GSE143272 this is the author/parser-filtered matrix) with mean-expression
   decile strata;
3. detection+expression stratified (primary): the full mapped platform
   universe is retained.  Symbols absent from the parsed expression matrix
   form an explicit "not detected / unavailable" stratum (-1); detected
   symbols are split into mean-expression deciles.  Within every stratum the
   overlap is hypergeometric; stratum-wise draws are summed by Monte Carlo.

This matches a detection/abundance proxy and the observed stratum margins.
It still does NOT match effect direction, engine filtering history,
thresholding, publication selection, or list construction.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 2026122702
N_MC = 10000
N_BINS = 10
GEO = Path(r"D:\癫痫_复现审计\data\geo")
OLD = Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-13_GigaScience_Revision\audit_rebuild")
OUT = Path(__file__).resolve().parent

DATASET_FILES = {
    "GSE32534": ("GSE32534_expr.csv", "GPL570"),
    "GSE16969": ("GSE16969_expr.csv", "GPL570"),
    "GSE143272": ("GSE143272_expr.csv", "GPL10558"),
}
MAP_FILES = {"GPL570": ("map_GPL570.csv", "PROBEID", "SYMBOL"),
             "GPL10558": ("map_GPL10558.csv", "ID", "SYMBOL")}
LISTS = {"yang2024": "list_yang2024.csv", "sun2024": "list_sun2024.csv",
         "zhang2025": "list_zhang2025.csv"}


def platform_map(plat: str):
    fname, pcol, scol = MAP_FILES[plat]
    m = pd.read_csv(OLD / "output" / fname)
    return dict(zip(m[pcol].astype(str), m[scol].astype(str).str.upper()))


def detected_expression(ds: str, probe2sym: dict) -> pd.Series:
    fname, _ = DATASET_FILES[ds]
    expr = pd.read_csv(GEO / fname, index_col=0)
    expr.index = expr.index.astype(str)
    mean_expr = expr.apply(pd.to_numeric, errors="coerce").mean(axis=1)
    sym = pd.Series(expr.index.map(probe2sym), index=expr.index)
    df = pd.DataFrame({"symbol": sym, "mean_expr": mean_expr}).dropna()
    df = df[df.symbol.str.len().gt(0) & (df.symbol != "NAN")]
    return df.groupby("symbol")["mean_expr"].max()


def strata_for(platform_U: set, detected: pd.Series) -> pd.Series:
    """-1 = absent from parsed matrix; 0..q-1 = expression decile among detected."""
    idx = pd.Index(sorted(platform_U))
    strat = pd.Series(-1, index=idx, dtype=int)
    det = detected[detected.index.isin(idx)]
    ranks = det.rank(method="average")
    try:
        b = pd.qcut(ranks, q=N_BINS, labels=False, duplicates="drop").astype(int)
    except ValueError:
        b = pd.cut(ranks, bins=N_BINS, labels=False, include_lowest=True).astype(int)
    strat.loc[b.index] = b.values
    return strat


def match_level(contrast: str, published_list: str) -> str:
    if (contrast == "C3" and published_list == "yang2024") or \
       (contrast == "C2" and published_list == "sun2024"):
        return "L1_same_dataset_same_contrast"
    return "L2_same_dataset_diff_contrast_or_rule"


def mc_stratified(rng, strata: pd.Series, A: set, B: set, size: int):
    total = np.zeros(size, dtype=np.int64)
    expected = 0.0
    per_bin = []
    for h in sorted(strata.unique()):
        members = strata.index[strata == h]
        M_h = len(members)
        ms = set(members)
        B_h = len(B & ms)
        A_h = len(A & ms)
        exp_h = A_h * B_h / M_h if M_h else 0.0
        expected += exp_h
        per_bin.append({"stratum": int(h), "M": M_h, "A": A_h, "B": B_h, "expected": exp_h})
        if A_h > 0 and B_h > 0 and M_h > 0:
            total += rng.hypergeometric(B_h, M_h - B_h, min(A_h, M_h), size)
    return expected, total, per_bin


def main():
    rng = np.random.default_rng(SEED)
    plat_maps = {p: platform_map(p) for p in MAP_FILES}
    prepared = {}
    for ds, (_, plat) in DATASET_FILES.items():
        p2s = plat_maps[plat]
        U = set(p2s.values()) - {"NAN", ""}
        det = detected_expression(ds, p2s)
        strat = strata_for(U, det)
        prepared[ds] = {"U": U, "detected": det, "strata": strat, "platform": plat}

    overlap = pd.read_csv(OLD / "output" / "overlap_long.csv")
    deg_long = pd.read_csv(OLD / "output" / "pipeline_deg_long.csv")
    pipe_deg = {pid: set(g.symbol.astype(str).str.upper())
                for pid, g in deg_long.groupby("pipeline_id")}
    lists = {name: set(pd.read_csv(OLD / "output" / fname)["symbol"].astype(str).str.upper())
             for name, fname in LISTS.items()}

    rows = []
    for _, r in overlap[overlap.same_dataset].iterrows():
        ds = r.dataset
        if ds not in prepared:
            continue
        P = prepared[ds]
        U, det, strat = P["U"], P["detected"], P["strata"]
        A0 = pipe_deg.get(r.pipeline_id, set())
        B0 = lists.get(r.published_list, set())
        A, B = A0 & U, B0 & U
        K, N, M = len(A), len(B), len(U)
        Kd, Nd, Md = len(A.intersection(det.index)), len(B.intersection(det.index)), len(det)
        obs = len(A & B)
        rec = {
            "pipeline_id": r.pipeline_id, "contrast": r.contrast, "dataset": ds,
            "engine": r.engine, "rule": r.rule, "fc": r.fc,
            "published_list": r.published_list,
            "match_level": match_level(r.contrast, r.published_list),
            "frozen_overlap_n": int(r.overlap_n),
            "recomputed_overlap_n": obs,
            "overlap_exact_match": int(r.overlap_n) == obs,
            "M_platform_symbols": M, "K_deg_on_platform": K, "N_list_on_platform": N,
            "M_detected_symbols": Md, "K_deg_detected": Kd, "N_list_detected": Nd,
            "list_symbols_absent_from_expression_matrix": N - Nd,
            "expected_uniform_platform": K * N / M if M else np.nan,
            "expected_detected_expression": Kd * Nd / Md if Md else np.nan,
        }
        if K == 0 or N == 0:
            rec.update({"expected_detection_expression_stratified": np.nan,
                       "null_mean": np.nan, "null_q025": np.nan, "null_q975": np.nan,
                       "mc_upper_p": np.nan, "status": "empty_A_or_B"})
        else:
            exp_s, null_total, per_bin = mc_stratified(rng, strat, A, B, N_MC)
            p_up = (1 + int(np.sum(null_total >= obs))) / (N_MC + 1)
            rec.update({"expected_detection_expression_stratified": exp_s,
                        "null_mean": float(null_total.mean()),
                        "null_sd": float(null_total.std(ddof=1)),
                        "null_q025": float(np.quantile(null_total, 0.025)),
                        "null_q975": float(np.quantile(null_total, 0.975)),
                        "mc_upper_p": p_up, "status": "ok"})
        rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "jce_v2_expression_matched_overlap.csv", index=False)

    def block(g: pd.DataFrame, nonempty_only: bool):
        gg = g[(g.status == "ok") & (g.K_deg_on_platform > 0)] if nonempty_only else g
        return {
            "n_pairs": int(len(g)),
            "n_nonempty_evaluable": int(len(gg)),
            "median_observed": float(gg.recomputed_overlap_n.median()) if len(gg) else np.nan,
            "median_expected_uniform_platform": float(gg.expected_uniform_platform.median()) if len(gg) else np.nan,
            "median_expected_detected_expression": float(gg.expected_detected_expression.median()) if len(gg) else np.nan,
            "median_expected_stratified": float(gg.expected_detection_expression_stratified.median()) if len(gg) else np.nan,
            "median_null_q975_stratified": float(gg.null_q975.median()) if len(gg) else np.nan,
            "n_stratified_mc_p_lt_0_05": int((gg.mc_upper_p < 0.05).sum()),
            "pct_stratified_mc_p_lt_0_05": 100 * float((gg.mc_upper_p < 0.05).mean()) if len(gg) else np.nan,
        }

    l1 = df[df.match_level == "L1_same_dataset_same_contrast"]
    summary = pd.DataFrame([
        {"scope": "all_same_dataset_including_empty", **block(df, False)},
        {"scope": "all_same_dataset_nonempty", **block(df, True)},
        {"scope": "L1_including_empty", **block(l1, False)},
        {"scope": "L1_nonempty", **block(l1, True)},
    ])
    summary.to_csv(OUT / "jce_v2_expression_matched_summary.csv", index=False)

    by_block = (df[(df.status == "ok") & (df.K_deg_on_platform > 0)]
                .groupby(["match_level", "contrast", "published_list"])
                .agg(n=("pipeline_id", "size"),
                     median_obs=("recomputed_overlap_n", "median"),
                     exp_uniform=("expected_uniform_platform", "median"),
                     exp_detected=("expected_detected_expression", "median"),
                     exp_stratified=("expected_detection_expression_stratified", "median"),
                     n_p_lt_005=("mc_upper_p", lambda x: int((x < 0.05).sum())))
                .reset_index())
    by_block.to_csv(OUT / "jce_v2_expression_matched_by_block.csv", index=False)

    universe_meta = {ds: {"platform": P["platform"], "M_platform": len(P["U"]),
                          "M_detected": len(P["detected"]),
                          "n_detection_strata": int(P["strata"].nunique()),
                          "absent_stratum_size": int((P["strata"] == -1).sum())}
                     for ds, P in prepared.items()}
    meta = {"seed": SEED, "monte_carlo_draws": N_MC, "expression_deciles": N_BINS,
            "primary_null": "platform universe; absent-from-matrix detection stratum + expression deciles",
            "exact_overlap_recomputation_matches_frozen": bool(df.overlap_exact_match.all()),
            "n_pairs": int(len(df)),
            "list_symbols_absent_total": int(df.list_symbols_absent_from_expression_matrix.sum()),
            "universes": universe_meta,
            "not_matched": ["effect direction", "engine filtering history",
                            "published-list thresholding/selection", "pathway co-regulation"]}
    (OUT / "jce_v2_expression_matched_metadata.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    print(summary.to_string(index=False))
    print("\nBy block:")
    print(by_block.to_string(index=False))
    print("\nUniverses:", json.dumps(universe_meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
