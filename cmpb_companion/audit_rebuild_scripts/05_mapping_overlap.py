# 05_mapping_overlap.py
# Reproducible pipeline-to-published-list mapping, overlap and Jaccard analysis.
# Inputs:  pipeline_deg_long.csv, pipeline_summary.csv, list_{yang2024,sun2024,zhang2025}.csv
# Outputs: mapping_table.csv, overlap_long.csv, zero_overlap_summary.csv, list_pairwise_jaccard.csv
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "output")

# ----------------------------------------------------------------------------
# Load published lists (each is a fully traceable, externally reported set)
# ----------------------------------------------------------------------------
lists = {
    "yang2024": set(pd.read_csv(os.path.join(OUT, "list_yang2024.csv")).symbol.str.upper()),
    "sun2024": set(pd.read_csv(os.path.join(OUT, "list_sun2024.csv")).symbol.str.upper()),
    "zhang2025": set(pd.read_csv(os.path.join(OUT, "list_zhang2025.csv")).symbol.str.upper()),
}

# Provenance: which dataset each published list actually analysed.
list_source = {
    "yang2024": "GSE143272",   # drug-naive vs control, autophagy DEG subset
    "sun2024": "GSE16969",     # intersection with GSE62019, upregulated
    "zhang2025": "GSE143272",  # network toxicology; GSE143272 used for ROC only
}
contrast_dataset = {
    "C1": "GSE32534",
    "C2": "GSE16969",
    "C3": "GSE143272",
    "C4": "GSE143272",
    "C5": "GSE143272",
}

# Same-dataset (apples-to-apples) match for every contrast.
# C1 has no published list analysing GSE32534 -> no valid same-dataset comparator.
same_dataset_match = {
    "C1": [],
    "C2": ["sun2024"],
    "C3": ["yang2024", "zhang2025"],
    "C4": ["yang2024", "zhang2025"],
    "C5": ["yang2024", "zhang2025"],
}

# ----------------------------------------------------------------------------
# Load rebuilt pipeline DEGs
# ----------------------------------------------------------------------------
long = pd.read_csv(os.path.join(OUT, "pipeline_deg_long.csv"))
summary = pd.read_csv(os.path.join(OUT, "pipeline_summary.csv"))
present = {pid: set(g.symbol.str.upper()) for pid, g in long.groupby("pipeline_id")}
# Every pipeline in summary gets an entry; zero-DEG pipelines (absent from long)
# are represented by the empty set so they are correctly counted as zero overlap.
pipe_genes = {pid: present.get(pid, set()) for pid in summary.pipeline_id}
meta = summary.set_index("pipeline_id")

# ----------------------------------------------------------------------------
# Full overlap matrix: every pipeline x every list
# ----------------------------------------------------------------------------
rows = []
for pid in sorted(pipe_genes, key=lambda x: int(x[1:])):
    deg = pipe_genes[pid]
    contrast = meta.loc[pid, "contrast"]
    for lname, lset in lists.items():
        inter = len(deg & lset)
        union = len(deg | lset)
        rows.append({
            "pipeline_id": pid,
            "contrast": contrast,
            "dataset": contrast_dataset[contrast],
            "engine": meta.loc[pid, "engine"],
            "rule": meta.loc[pid, "rule"],
            "fc": meta.loc[pid, "fc"],
            "n_deg": len(deg),
            "published_list": lname,
            "list_source_dataset": list_source[lname],
            "same_dataset": contrast_dataset[contrast] == list_source[lname],
            "overlap_n": inter,
            "jaccard": (inter / union) if union else 0.0,
        })
overlap = pd.DataFrame(rows)
overlap.to_csv(os.path.join(OUT, "overlap_long.csv"), index=False)

# ----------------------------------------------------------------------------
# Mapping table (one row per pipeline): declared same-dataset comparator(s)
# ----------------------------------------------------------------------------
mp = summary.copy()
mp["dataset"] = mp.contrast.map(contrast_dataset)
mp["matched_lists_same_dataset"] = mp.contrast.map(
    lambda c: ";".join(same_dataset_match[c]) if same_dataset_match[c] else "NONE"
)
mp.to_csv(os.path.join(OUT, "mapping_table.csv"), index=False)

# ----------------------------------------------------------------------------
# Zero-overlap rates under two explicit denominators
# ----------------------------------------------------------------------------
# (A) Original audit logic: a pipeline is "zero overlap" only if it overlaps
#     NONE of the three published lists (cross-dataset, heterogeneous comparison).
allzero = overlap.groupby("pipeline_id")["overlap_n"].sum().eq(0)
rate_all = allzero.mean()

# (B) Same-dataset, apples-to-apples: restrict to pipelines that actually have a
#     valid comparator, and test against that comparator only.
sd = overlap[overlap.same_dataset].copy()
rate_sd = sd.overlap_n.eq(0).mean()

# Breakdown of cross-dataset zero overlap by contrast
by_contrast = []
for c, grp in overlap.groupby("contrast"):
    z = grp.groupby("pipeline_id")["overlap_n"].sum().eq(0)
    by_contrast.append({"scope": "cross_dataset_all_lists", "contrast": c,
                        "n_pipelines": len(z), "zero_overlap_n": int(z.sum()),
                        "zero_overlap_pct": round(100 * z.mean(), 1)})
by_contrast.append({"scope": "ALL cross-dataset", "contrast": "ALL",
                    "n_pipelines": len(allzero), "zero_overlap_n": int(allzero.sum()),
                    "zero_overlap_pct": round(100 * rate_all, 1)})
by_contrast.append({"scope": "same_dataset_matched", "contrast": "ALL",
                    "n_pipelines": len(sd), "zero_overlap_n": int(sd.overlap_n.eq(0).sum()),
                    "zero_overlap_pct": round(100 * rate_sd, 1)})
pd.DataFrame(by_contrast).to_csv(os.path.join(OUT, "zero_overlap_summary.csv"), index=False)

# ----------------------------------------------------------------------------
# Pairwise Jaccard between the three published lists
# ----------------------------------------------------------------------------
pw = []
names = list(lists)
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        a, b = lists[names[i]], lists[names[j]]
        inter = len(a & b)
        pw.append({"list_a": names[i], "list_b": names[j],
                   "intersection_n": inter,
                   "jaccard": round(inter / len(a | b), 4)})
pd.DataFrame(pw).to_csv(os.path.join(OUT, "list_pairwise_jaccard.csv"), index=False)

# ----------------------------------------------------------------------------
# Console report
# ----------------------------------------------------------------------------
print("=== ZERO-OVERLAP (two explicit denominators) ===")
print(f"(A) cross-dataset, all 3 lists, n={len(allzero)}: "
      f"{int(allzero.sum())} zero = {100*rate_all:.1f}%")
print(f"(B) same-dataset matched, n={len(sd)}: "
      f"{int(sd.overlap_n.eq(0).sum())} zero = {100*rate_sd:.1f}%")
print()
print("=== cross-dataset zero overlap by contrast ===")
print(pd.DataFrame(by_contrast).to_string(index=False))
print()
print("=== same-dataset Jaccard (non-zero comparisons) ===")
print(sd[sd.overlap_n > 0].groupby(["contrast", "published_list"])
      ["jaccard"].agg(["count", "median", "max"]).round(4).to_string())
print()
print("=== published-list pairwise Jaccard ===")
print(pd.DataFrame(pw).to_string(index=False))
