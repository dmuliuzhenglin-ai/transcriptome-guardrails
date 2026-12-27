#!/usr/bin/env python3
"""V3 reviewer-response analysis for the expression-matched overlap null.

Two additions over jce_v2_expression_matched_null.py:

1. Multiplicity.  The frozen v2 Monte Carlo upper-tail P values are adjusted
   within two prespecified families using Benjamini-Hochberg (BH) and the
   more conservative Benjamini-Yekutieli (BY) procedure.  Tests share
   pipelines, datasets and controls and are therefore dependent; BH controls
   FDR under positive-dependence conditions, while BY is valid under arbitrary
   dependence.  These are exploratory grid comparisons, not independent
   studies.

2. Stratification sensitivity.  The detection+expression null is rerun with
   5 and 20 expression strata (the frozen primary uses 10).  The 10-stratum
   numbers are read from the frozen v2 output so the archived seed and draws
   are not altered; 5/20 runs use separate deterministic seeds and therefore
   carry independent Monte Carlo error.

No overlap count is recomputed for reporting: recomputed overlap is asserted
to equal the frozen value inside the imported v2 module.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE_SEED = 2026122703
N_MC = 10000


def load_v2_module():
    spec = importlib.util.spec_from_file_location(
        "jce_v2_expression_matched_null",
        HERE / "jce_v2_expression_matched_null.py",
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted q values."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q_sorted = ranked * n / np.arange(1, n + 1)
    q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    q = np.empty(n)
    q[order] = q_sorted
    return q


def by_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Yekutieli adjusted q values (arbitrary dependence)."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    harmonic = float(np.sum(1.0 / np.arange(1, n + 1)))
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q_sorted = ranked * n * harmonic / np.arange(1, n + 1)
    q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    q = np.empty(n)
    q[order] = q_sorted
    return q


def family_summary(name: str, d: pd.DataFrame) -> dict:
    p = d.mc_upper_p.to_numpy(float)
    bh = bh_adjust(p)
    by = by_adjust(p)
    d = d.copy()
    d["bh_q"] = bh
    d["by_q"] = by
    out = {
        "family": name,
        "n": int(len(d)),
        "raw_p_lt_0_05": int((p < 0.05).sum()),
        "bh_q_lt_0_05": int((bh < 0.05).sum()),
        "by_q_lt_0_05": int((by < 0.05).sum()),
        "min_p": float(np.min(p)),
        "max_p_among_raw_sig": float(np.max(p[p < 0.05])) if (p < 0.05).any() else None,
        "max_bh_q": float(np.max(bh)),
        "blocks": {},
    }
    for block, g in d.groupby(["contrast", "published_list"]):
        gp = g.mc_upper_p.to_numpy(float)
        gb = g.bh_q.to_numpy(float)
        gy = g.by_q.to_numpy(float)
        out["blocks"][f"{block[0]}/{block[1]}"] = {
            "n": int(len(g)),
            "raw_p_lt_0_05": int((gp < 0.05).sum()),
            "bh_q_lt_0_05": int((gb < 0.05).sum()),
            "by_q_lt_0_05": int((gy < 0.05).sum()),
        }
    return out, d


def rerun_strata(enm, n_bins: int, prepared, overlap_long, deg_long, lists) -> pd.DataFrame:
    enm.N_BINS = n_bins
    rng = np.random.default_rng(BASE_SEED + n_bins)
    pipe_deg = {pid: set(g.symbol.astype(str).str.upper())
                for pid, g in deg_long.groupby("pipeline_id")}
    rows = []
    for _, r in overlap_long[overlap_long.same_dataset].iterrows():
        ds = r.dataset
        if ds not in prepared:
            continue
        U, det = prepared[ds]
        strat = enm.strata_for(U, det)
        A = pipe_deg.get(r.pipeline_id, set()) & U
        B = lists.get(r.published_list, set()) & U
        K, N = len(A), len(B)
        obs = len(A & B)
        rec = {
            "pipeline_id": r.pipeline_id, "contrast": r.contrast, "dataset": ds,
            "published_list": r.published_list,
            "match_level": enm.match_level(r.contrast, r.published_list),
            "frozen_overlap_n": int(r.overlap_n), "obs": obs,
            "K": K, "N": N,
        }
        if K == 0 or N == 0:
            rec.update(expected=np.nan, q975=np.nan, p=np.nan, status="empty")
        else:
            exp_s, null_total, _ = enm.mc_stratified(rng, strat, A, B, N_MC)
            p_up = (1 + int(np.sum(null_total >= obs))) / (N_MC + 1)
            rec.update(expected=float(exp_s),
                       q975=float(np.quantile(null_total, 0.975)),
                       p=float(p_up), status="ok")
        rows.append(rec)
    return pd.DataFrame(rows)


def sensitivity_row(n_bins: int, df: pd.DataFrame, seed_note: str) -> dict:
    l1 = df[(df.match_level == "L1_same_dataset_same_contrast")
            & (df.status == "ok") & (df.K > 0)].copy()
    allne = df[(df.status == "ok") & (df.K > 0)].copy()
    l1_bh = bh_adjust(l1.p.to_numpy(float)) if len(l1) else np.array([])
    return {
        "expression_strata": n_bins,
        "seed_note": seed_note,
        "L1_nonempty_n": int(len(l1)),
        "L1_median_expected_stratified": float(l1.expected.median()),
        "L1_median_null_q975": float(l1.q975.median()),
        "L1_raw_p_lt_0_05": int((l1.p < 0.05).sum()),
        "L1_bh_q_lt_0_05": int((l1_bh < 0.05).sum()),
        "L1_Sun_C2_sig": int(((l1.contrast == "C2") & (l1.p < 0.05)).sum()),
        "L1_Yang_C3_sig": int(((l1.contrast == "C3") & (l1.p < 0.05)).sum()),
        "all_nonempty_n": int(len(allne)),
        "all_raw_p_lt_0_05": int((allne.p < 0.05).sum()),
    }


def main():
    enm = load_v2_module()

    frozen = pd.read_csv(HERE / "jce_v2_expression_matched_overlap.csv")
    l1 = frozen[(frozen.match_level == "L1_same_dataset_same_contrast")
                & (frozen.status == "ok")
                & (frozen.K_deg_on_platform > 0)].copy()
    allne = frozen[(frozen.status == "ok")
                   & (frozen.K_deg_on_platform > 0)].copy()

    summary = {"monte_carlo_draws_frozen": enm.N_MC,
               "multiplicity_note": (
                   "BH controls FDR under positive dependence; BY is valid under "
                   "arbitrary dependence. Families are the 48 non-empty L1 "
                   "same-dataset/same-contrast pairs and, separately, all 158 "
                   "non-empty same-dataset pairs."),
               "families": {}}

    l1_sum, l1_adj = family_summary("L1_nonempty_48", l1)
    all_sum, all_adj = family_summary("all_nonempty_158", allne)
    summary["families"]["L1_nonempty_48"] = l1_sum
    summary["families"]["all_nonempty_158"] = all_sum

    keep_cols = ["pipeline_id", "dataset", "contrast", "published_list",
                 "match_level", "recomputed_overlap_n",
                 "expected_detection_expression_stratified",
                 "null_q975", "mc_upper_p", "bh_q", "by_q"]
    l1_adj[keep_cols].to_csv(HERE / "jce_v3_l1_multiplicity_adjusted.csv", index=False)

    # ---- Stratification sensitivity: 5 and 20 bins (10 is frozen v2) ----
    # BH/BY above only need the archived overlap CSV.  Re-simulating strata
    # 5/20 additionally requires the local GEO matrices and frozen audit build;
    # skip that optional rerun gracefully when the supplement is unzipped on a
    # machine without those source trees.
    sens_rows = [sensitivity_row(
        10,
        frozen.rename(columns={
            "K_deg_on_platform": "K",
            "expected_detection_expression_stratified": "expected",
            "null_q975": "q975", "mc_upper_p": "p"}),
        "frozen v2 seed 2026122702")]

    external_inputs = [
        enm.GEO / "GSE32534_expr.csv",
        enm.GEO / "GSE16969_expr.csv",
        enm.GEO / "GSE143272_expr.csv",
        enm.OLD / "output" / "overlap_long.csv",
        enm.OLD / "output" / "pipeline_deg_long.csv",
        enm.OLD / "output" / "map_GPL570.csv",
        enm.OLD / "output" / "map_GPL10558.csv",
    ]
    if all(p.exists() for p in external_inputs):
        plat_maps = {p: enm.platform_map(p) for p in enm.MAP_FILES}
        prepared = {}
        for ds, (_, plat) in enm.DATASET_FILES.items():
            p2s = plat_maps[plat]
            U = set(p2s.values()) - {"NAN", ""}
            det = enm.detected_expression(ds, p2s)
            prepared[ds] = (U, det)

        overlap_long = pd.read_csv(enm.OLD / "output" / "overlap_long.csv")
        deg_long = pd.read_csv(enm.OLD / "output" / "pipeline_deg_long.csv")
        lists = {name: set(pd.read_csv(enm.OLD / "output" / fname)["symbol"]
                           .astype(str).str.upper())
                 for name, fname in enm.LISTS.items()}

        for b in (5, 20):
            rerun = rerun_strata(enm, b, prepared, overlap_long, deg_long, lists)
            rerun.to_csv(HERE / f"jce_v3_strata_{b}_overlap.csv", index=False)
            sens_rows.append(sensitivity_row(
                b, rerun, f"v3 sensitivity seed {BASE_SEED + b}"))
    else:
        summary["strata_rerun_skipped"] = (
            "External GEO/audit_rebuild source trees were not available; BH/BY "
            "adjustment and the frozen 10-stratum row were reproduced from the "
            "archived overlap CSV. Re-run with the original data paths to "
            "regenerate the 5- and 20-stratum sensitivity rows.")

    sens = pd.DataFrame(sens_rows)
    sens.to_csv(HERE / "jce_v3_strata_sensitivity.csv", index=False)
    summary["strata_sensitivity"] = sens_rows

    (HERE / "jce_v3_multiplicity_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print(json.dumps(summary["families"], ensure_ascii=False, indent=2))
    print(sens.to_string(index=False))


if __name__ == "__main__":
    main()
