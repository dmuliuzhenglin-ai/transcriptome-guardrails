# 06_stratified.py
# Stratified overlap analysis: match level and zero-DEG (low-power) separation.
# Answers reviewer 1: what is the cleanest same-dataset/same-contrast rate,
# and how much "zero overlap" is actually "no DEG detected at all".
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "output")

ov = pd.read_csv(os.path.join(OUT, "overlap_long.csv"))
summary = pd.read_csv(os.path.join(OUT, "pipeline_summary.csv"))
zero_deg = set(summary.loc[summary.n_deg == 0, "pipeline_id"])

# Keep only same-dataset comparisons (the defensible apples-to-apples set).
sd = ov[ov.same_dataset].copy()

# Assign a match level.
def level(r):
    c, L = r.contrast, r.published_list
    if c == "C3" and L == "yang2024":      # same dataset, identical contrast
        return "L1_same_dataset_same_contrast"
    if c == "C2" and L == "sun2024":        # same dataset, same up direction
        return "L1_same_dataset_same_contrast"
    return "L2_same_dataset_diff_contrast_or_rule"

sd["match_level"] = sd.apply(level, axis=1)
sd["zero_deg_pipeline"] = sd.pipeline_id.isin(zero_deg)
sd["zero_overlap"] = sd.overlap_n.eq(0)

# Aggregate by level, splitting zero-DEG pipelines from genuine non-overlap.
agg = sd.groupby(["match_level", "published_list", "contrast"]).agg(
    n_comparisons=("zero_overlap", "size"),
    zero_deg_n=("zero_deg_pipeline", "sum"),
    zero_overlap_n=("zero_overlap", "sum"),
).reset_index()
agg["zero_overlap_pct"] = (100 * agg.zero_overlap_n / agg.n_comparisons).round(1)
agg.to_csv(os.path.join(OUT, "stratified_by_list.csv"), index=False)

# Level totals with and without zero-DEG pipelines.
rows = []
for lvl, g in sd.groupby("match_level"):
    n = len(g)
    z = int(g.zero_overlap.sum())
    g2 = g[~g.zero_deg_pipeline]
    z2 = int(g2.zero_overlap.sum())
    rows.append({
        "match_level": lvl,
        "n_comparisons": n,
        "zero_overlap_n": z,
        "zero_overlap_pct": round(100 * z / n, 1),
        "n_excluding_zeroDEG": len(g2),
        "nonoverlap_excluding_zeroDEG_n": z2,
        "nonoverlap_excluding_zeroDEG_pct": round(100 * z2 / len(g2), 1) if len(g2) else 0.0,
    })
level_df = pd.DataFrame(rows)
level_df.to_csv(os.path.join(OUT, "stratified_level_summary.csv"), index=False)

print("=== match-level summary ===")
print(level_df.to_string(index=False))
print()
print("=== by list / contrast ===")
print(agg.to_string(index=False))
print()
# Cleanest possible evidence: L1, pipelines that actually detected DEGs.
clean = sd[(sd.match_level == "L1_same_dataset_same_contrast") & (~sd.zero_deg_pipeline)]
print("=== L1 clean (same dataset+contrast, DEG detected) ===")
print(f"n={len(clean)}, zero overlap={int(clean.zero_overlap.sum())} "
      f"({100*clean.zero_overlap.mean():.1f}%), median Jaccard={clean.jaccard.median():.4f}")
