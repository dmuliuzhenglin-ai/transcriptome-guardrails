#!/usr/bin/env python3
"""GSE32534 partial-association equivalence (TOST) power demonstration.

The archived candidate-level partial correlations behind the manuscript's
591/1,366 screen were not present in the local frozen tables.  This script
therefore does NOT claim to re-run that exact candidate set.  It applies the
same rank-residual partial-correlation idea as the verified GSE168375 gate to
all mapped, expression-detected GSE32534 genes and asks whether the small
sample can support equivalence bounds after controlling for a fixed
microglial composite.

Estimand: partial Spearman association between diagnosis and gene expression
after residualizing ranks on the fixed microglial composite.  Equivalence
bounds delta=0.30 and 0.50 are prespecified sensitivity choices, not
clinically validated margins.  With n=10 and one control variable the Fisher
interval uses n-3-k = 6 variance degrees of freedom.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

GEO = Path(r"D:\癫痫_复现审计\data\geo")
OLD = Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-13_GigaScience_Revision\audit_rebuild")
OUT = Path(__file__).resolve().parent
SEED_NOTE = "deterministic rank calculation; no resampling"
MG_GENES = ["P2RY12", "TMEM119", "CX3CR1", "AIF1", "C1QA", "C1QB", "C1QC",
            "TYROBP", "CSF1R", "ITGAM"]
DELTAS = [0.30, 0.50]


def partial_spearman(x, y, z):
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
    bx = np.polyfit(rz, rx, 1)
    by = np.polyfit(rz, ry, 1)
    res_x = rx - np.polyval(bx, rz)
    res_y = ry - np.polyval(by, rz)
    r, p = stats.spearmanr(res_x, res_y)
    return r, p


def fisher_ci(r: float, n: int, k_control: int, conf: float = 0.90):
    # Fisher z variance for a partial correlation with k control variables.
    df_var = n - 3 - k_control
    if not np.isfinite(r) or abs(r) >= 0.999999 or df_var <= 0:
        return np.nan, np.nan, df_var
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(df_var)
    q = stats.norm.ppf(1 - (1 - conf) / 2)
    return np.tanh(z - q * se), np.tanh(z + q * se), df_var


def classify(lo: float, hi: float, delta: float) -> str:
    if not np.isfinite(lo) or not np.isfinite(hi):
        return "unevaluable"
    if hi < delta and lo > -delta:
        return "equivalent_within_bound"
    if lo > delta or hi < -delta:
        return "meaningful_association_CI_outside_bound"
    return "inconclusive_CI_crosses_bound"


def main():
    expr = pd.read_csv(GEO / "GSE32534_expr.csv", index_col=0)
    meta = pd.read_csv(GEO / "GSE32534_meta.csv")
    pmap = pd.read_csv(OLD / "output" / "map_GPL570.csv")
    probe2sym = dict(zip(pmap.PROBEID.astype(str), pmap.SYMBOL.astype(str).str.upper()))

    samples = meta["sample"].tolist()
    expr = expr[samples].apply(pd.to_numeric, errors="coerce")
    diag = meta.set_index("sample").loc[samples, "group"].eq("epilepsy").astype(int).to_numpy()

    sym = pd.Series(expr.index.astype(str).map(probe2sym), index=expr.index)
    expr["symbol"] = sym
    expr = expr.dropna(subset=["symbol"])
    expr = expr[expr.symbol.str.len().gt(0) & (expr.symbol != "NAN")]
    # Strongest probe per symbol, matching the expression-null preprocessing.
    expr["row_mean"] = expr[samples].mean(axis=1)
    expr = expr.sort_values("row_mean", ascending=False).drop_duplicates("symbol").set_index("symbol")

    available_mg = [g for g in MG_GENES if g in expr.index]
    mg_z = expr.loc[available_mg, samples].apply(lambda r: (r - r.mean()) / r.std(ddof=1), axis=1)
    mgscore = mg_z.mean(axis=0).to_numpy()

    rows = []
    n = len(samples)
    for gene, row in expr[samples].iterrows():
        x = row.to_numpy(float)
        if np.std(x) == 0:
            continue
        r, p = partial_spearman(x, diag, mgscore)
        lo90, hi90, df_var = fisher_ci(r, n, k_control=1, conf=0.90)
        rec = {
            "gene": gene, "partial_spearman_r_diag_given_mg": r,
            "partial_p_rank_residual": p, "fisher_df_var": df_var,
            "ci90_low": lo90, "ci90_high": hi90,
            "p_gt_0_05": bool(p > 0.05),
        }
        for d in DELTAS:
            rec[f"tost_delta_{d:.2f}"] = classify(lo90, hi90, d)
        rows.append(rec)

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "jce_v2_gse32534_partial_tost.csv", index=False)

    summary = {
        "cohort": "GSE32534",
        "n_samples": n,
        "n_epilepsy": int(diag.sum()),
        "n_control": int((1 - diag).sum()),
        "control_variable": "fixed microglial composite (rank-residual partial Spearman)",
        "microglial_markers_requested": MG_GENES,
        "microglial_markers_available": available_mg,
        "n_genes_evaluated": int(len(res)),
        "nominal_partial_p_gt_0_05_n": int(res.p_gt_0_05.sum()),
        "nominal_partial_p_gt_0_05_pct": 100 * float(res.p_gt_0_05.mean()),
        "median_ci90_width": float((res.ci90_high - res.ci90_low).median()),
        "note_on_archived_screen": (
            "The manuscript's 591/1,366 candidate screen used a recurrent-candidate "
            "set and additional gate clauses not recoverable from the frozen local "
            "tables; this genome-wide result is a power/equivalence demonstration "
            "and must not be reported as the same denominator."
        ),
    }
    for d in DELTAS:
        vc = res[f"tost_delta_{d:.2f}"].value_counts().to_dict()
        summary[f"delta_{d:.2f}_counts"] = vc
        summary[f"delta_{d:.2f}_equivalent_pct"] = 100 * vc.get("equivalent_within_bound", 0) / len(res)
        summary[f"delta_{d:.2f}_inconclusive_pct"] = 100 * vc.get("inconclusive_CI_crosses_bound", 0) / len(res)
        summary[f"delta_{d:.2f}_meaningful_pct"] = 100 * vc.get("meaningful_association_CI_outside_bound", 0) / len(res)

    (OUT / "jce_v2_gse32534_tost_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
