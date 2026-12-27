#!/usr/bin/env python3
"""Threshold-free rank concordance for the JCE revision.

Input: full probe-level limma/edgeR/DESeq2 results exported by
jce_v2_full_rankings.R (one fit per contrast x engine; no FC/FDR selection).

Analyses
--------
1. Cross-engine genome-wide concordance within each contrast: Spearman
   correlation of log2FC and of -log10(P), plus sign agreement.  No DEG
   cutoff is applied.
2. Published-list rank enrichment: for each same-dataset contrast x engine,
   test whether list genes occupy high |log2FC| ranks using a Mann-Whitney
   AUC (list vs all ranked genes).  This uses the continuous ranking rather
   than the thresholded pipeline list.  Because genes are co-regulated, the
   asymptotic MWU P value is descriptive, not an independent-gene test.
3. Yang list direction: list_yang2024.csv carries published log2FC, so compute
   continuous logFC Spearman correlation and sign agreement against each
   genome-wide ranking.  Sun/Zhang lists are symbol-only and cannot support
   direction analysis.

Multi-probe symbols are collapsed by retaining the probe with the smallest
adjusted P (or raw P if adjusted is missing).
"""
from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OLD = Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-13_GigaScience_Revision\audit_rebuild")
OUT = Path(__file__).resolve().parent
RANK_DIR = OUT / "full_rankings"
LISTS = {"yang2024": "list_yang2024.csv", "sun2024": "list_sun2024.csv",
         "zhang2025": "list_zhang2025.csv"}


def collapse_symbol(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d["symbol"] = d["symbol"].astype(str).str.upper()
    d = d[d.symbol.notna() & (d.symbol != "") & (d.symbol != "NAN")]
    d["_padj_key"] = d["adj"].fillna(d["P"])
    d = d.sort_values("_padj_key", na_position="last")
    d = d.drop_duplicates("symbol", keep="first").set_index("symbol")
    return d[["logFC", "P", "adj"]]


def auc_enrichment(rank_df: pd.DataFrame, genes: set, score_col: str = "abs_lfc"):
    d = rank_df.dropna(subset=["logFC"])
    in_list = d.index.isin(genes)
    n1 = int(in_list.sum())
    n0 = int((~in_list).sum())
    if n1 < 3 or n0 < 3:
        return n1, np.nan, np.nan, np.nan
    x = d.loc[in_list, score_col].to_numpy()
    y = d.loc[~in_list, score_col].to_numpy()
    # AUC = probability a list gene outranks a background gene.
    u = stats.mannwhitneyu(x, y, alternative="greater", method="asymptotic")
    auc = u.statistic / (n1 * n0)
    return n1, float(auc), float(u.pvalue), float(np.median(x) - np.median(y))


def main():
    manifest_path = RANK_DIR / "_manifest.csv"
    if not manifest_path.exists():
        raise SystemExit(f"Missing {manifest_path}; run jce_v2_full_rankings.R first.")
    manifest = pd.read_csv(manifest_path)
    rankings: dict[tuple[str, str], pd.DataFrame] = {}
    for _, m in manifest.iterrows():
        f = RANK_DIR / m.file
        if not f.exists():
            continue
        d = collapse_symbol(pd.read_csv(f))
        d["abs_lfc"] = d.logFC.abs()
        rankings[(m.contrast, m.engine)] = d

    # ---- 1. cross-engine genome-wide concordance ----
    engine_rows = []
    contrasts = sorted({c for c, _ in rankings})
    for cid in contrasts:
        engs = [e for (c, e) in rankings if c == cid]
        for e1, e2 in combinations(sorted(engs), 2):
            a, b = rankings[(cid, e1)], rankings[(cid, e2)]
            common = a.index.intersection(b.index)
            if len(common) < 50:
                continue
            la, lb = a.loc[common, "logFC"], b.loc[common, "logFC"]
            ok = la.notna() & lb.notna()
            rho_lfc, p_lfc = stats.spearmanr(la[ok], lb[ok])
            pa = -np.log10(a.loc[common, "P"].clip(lower=1e-300))
            pb = -np.log10(b.loc[common, "P"].clip(lower=1e-300))
            okp = np.isfinite(pa) & np.isfinite(pb)
            rho_p, p_p = stats.spearmanr(pa[okp], pb[okp])
            sa = np.sign(la[ok]); sb = np.sign(lb[ok])
            nonzero = (sa != 0) & (sb != 0)
            sign_agree = float((sa[nonzero] == sb[nonzero]).mean())
            engine_rows.append({"contrast": cid, "engine1": e1, "engine2": e2,
                                "n_common_symbols": int(ok.sum()),
                                "spearman_logfc": rho_lfc, "p_logfc": p_lfc,
                                "spearman_neglog10p": rho_p, "p_neglog10p": p_p,
                                "sign_agreement": sign_agree})
    engine_df = pd.DataFrame(engine_rows)
    engine_df.to_csv(OUT / "jce_v2_rank_engine_concordance.csv", index=False)

    # ---- 2/3. published-list enrichment and Yang direction ----
    overlap = pd.read_csv(OLD / "output" / "overlap_long.csv")
    lists = {}
    for name, fn in LISTS.items():
        raw = pd.read_csv(OLD / "output" / fn)
        raw["symbol"] = raw.symbol.astype(str).str.upper()
        lists[name] = raw

    pairs = (overlap[overlap.same_dataset]
             [["contrast", "dataset", "published_list"]].drop_duplicates())
    enrich_rows, dir_rows = [], []
    for _, pr in pairs.iterrows():
        cid, ds, lname = pr.contrast, pr.dataset, pr.published_list
        ldf = lists[lname]
        genes = set(ldf.symbol)
        for eng in ["limma", "edgeR", "DESeq2"]:
            key = (cid, eng)
            if key not in rankings:
                continue
            d = rankings[key]
            n_eval, auc, p_auc, med_diff = auc_enrichment(d, genes)
            rec = {"contrast": cid, "dataset": ds, "published_list": lname,
                   "engine": eng, "n_list_total": len(genes),
                   "n_list_evaluated": n_eval, "abs_lfc_auc": auc,
                   "mw_asymptotic_p_descriptive": p_auc,
                   "median_abs_lfc_list_minus_bg": med_diff}
            if lname == "yang2024" and "log2FC" in ldf.columns:
                ydir = ldf.dropna(subset=["log2FC"]).set_index("symbol")["log2FC"]
                common = d.index.intersection(ydir.index)
                common = common[d.loc[common, "logFC"].notna()]
                if len(common) >= 5:
                    x = d.loc[common, "logFC"]; y = ydir.loc[common]
                    rho, prho = stats.spearmanr(x, y)
                    agree = (np.sign(x) == np.sign(y)).mean()
                    k = int((np.sign(x) == np.sign(y)).sum())
                    bt = stats.binomtest(k, len(common), 0.5)
                    rec.update({"direction_n": len(common),
                               "direction_spearman_logfc": rho,
                               "direction_p": prho,
                               "direction_agreement": float(agree),
                               "direction_binom_p": bt.pvalue})
                    dir_rows.append({"contrast": cid, "engine": eng,
                                     "n": len(common), "spearman_logfc": rho,
                                     "spearman_p": prho, "sign_agreement": agree,
                                     "sign_correct": k, "binom_p": bt.pvalue})
            enrich_rows.append(rec)

    enrich_df = pd.DataFrame(enrich_rows)
    enrich_df.to_csv(OUT / "jce_v2_rank_list_enrichment.csv", index=False)
    dir_df = pd.DataFrame(dir_rows)
    dir_df.to_csv(OUT / "jce_v2_rank_direction_yang.csv", index=False)

    def med(g, col):
        return float(g[col].median()) if len(g) and g[col].notna().any() else None

    l1_mask = ((enrich_df.contrast == "C2") & (enrich_df.published_list == "sun2024")) | \
              ((enrich_df.contrast == "C3") & (enrich_df.published_list == "yang2024"))
    summary = {
        "n_rank_files": int(len(rankings)),
        "engine_concordance": {
            "n_contrast_engine_pairs": int(len(engine_df)),
            "median_spearman_logfc_all": med(engine_df, "spearman_logfc"),
            "median_sign_agreement_all": med(engine_df, "sign_agreement"),
            "by_contrast": engine_df.groupby("contrast").agg(
                median_rho_logfc=("spearman_logfc", "median"),
                median_sign=("sign_agreement", "median")).reset_index().to_dict("records"),
        },
        "list_enrichment": {
            "n_rows": int(len(enrich_df)),
            "L1": enrich_df[l1_mask].groupby(["contrast", "published_list"]).agg(
                n=("engine", "size"),
                median_auc=("abs_lfc_auc", "median"),
                min_auc=("abs_lfc_auc", "min"),
                max_auc=("abs_lfc_auc", "max")).reset_index().to_dict("records"),
            "all_same_dataset_median_auc": med(enrich_df, "abs_lfc_auc"),
        },
        "yang_direction": {
            "n_rows": int(len(dir_df)),
            "median_spearman": med(dir_df, "spearman_logfc"),
            "median_sign_agreement": med(dir_df, "sign_agreement"),
        },
        "interpretation_caveat": (
            "No FC/FDR threshold is applied to genome-wide rankings; edgeR/DESeq2 "
            "internal expression filtering remains. MWU and sign tests treat genes "
            "as exchangeable and are descriptive because genes are co-regulated and "
            "the 150 pipelines are deterministic grid fits, not independent studies."
        ),
    }
    (OUT / "jce_v2_rank_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(engine_df.to_string(index=False))
    print("\nEnrichment:")
    print(enrich_df.to_string(index=False))
    print("\nYang direction:")
    print(dir_df.to_string(index=False))
    print("\nSummary:", json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
