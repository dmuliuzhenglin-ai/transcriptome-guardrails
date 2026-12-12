# -*- coding: utf-8 -*-
"""
02_closed_loop_b1_b3.py
Plan C closed-loop, Python side (step 2).

Applies the ALREADY-VALIDATED B1 and B3 algorithms of the guardrails paper
to the audit's real GSE32534 data (25 leave-one-out 4v4 pipelines rebuilt by
the R bridge). This is a new application of the fixed B1/B3 math, not a call
to the original B1/B3 project scripts (those hard-code their own datasets).

B1: direction-resolved arm-net z vs undirected merged z on a curated
    apoptosis pro/anti gene set; compares case/control direction stability
    across the 25 downsampling pipelines.
B3: exact fixed contamination gate (microglial composite + partial Spearman)
    on genes that recur across the 25 pipelines.

Honest limitation: GSE32534 has only 10 samples (8 in each 4v4 pipeline), so
Welch and partial-correlation tests have low power; this is a methodological
demonstration that the guardrails run on the audit's real data, not a
high-power effect estimate.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
INTER = ROOT / "intermediate"
OUT = ROOT / "output"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- data
expr = pd.read_csv(INTER / "expr_symbol.csv").set_index("sym")       # genes x 10
manifest = pd.read_csv(INTER / "pipeline_manifest.csv")
samples = list(expr.columns)
epi = samples[:5]      # GSM805925-929 epilepsy (column order in source)
ctl = samples[5:]      # GSM805930-934 control
diag = np.array([1] * 5 + [0] * 5)

# Curated direction gene set (from B1 real_data opposing_arm_genesets.tsv,
# KEGG hsa04210; pro = intrinsic-apoptosis drivers, anti = anti-apoptotic).
PRO = ["PMAIP1", "BBC3", "BAD", "BCL2L11", "BAX", "BAK1", "CYCS", "APAF1",
       "CASP9", "CASP3", "CASP7", "BID", "CASP8", "FAS", "FADD"]
ANTI = ["BCL2", "BCL2L1", "BCL2A1", "MCL1", "BIRC2", "BIRC3", "BIRC5",
        "XIAP", "CFLAR"]

pro_here = [g for g in PRO if g in expr.index]
anti_here = [g for g in ANTI if g in expr.index]
print(f"direction set present: pro {len(pro_here)}/{len(PRO)}, anti {len(anti_here)}/{len(ANTI)}")
assert len(pro_here) >= 5 and len(anti_here) >= 3

# ---------------------------------------------------------------- B1
def welch(score, cols_epi, cols_ctl):
    a = score.loc[cols_epi].to_numpy(float)
    b = score.loc[cols_ctl].to_numpy(float)
    delta = a.mean() - b.mean()
    p = stats.ttest_ind(a, b, equal_var=False).pvalue
    return delta, float(p)

b1_rows = []
for _, m in manifest.iterrows():
    pid = m.pipeline_id
    cols = [c for c in samples
            if c not in (m.dropped_control, m.dropped_epilepsy)]
    sub = expr[cols]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=1), axis=0)
    merged = z.loc[pro_here + anti_here].mean(axis=0)                  # undirected
    armnet = z.loc[pro_here].mean(axis=0) - z.loc[anti_here].mean(axis=0)
    ce = [c for c in cols if c in epi]
    cc = [c for c in cols if c in ctl]
    for name, score in (("merged_undirected", merged), ("armnet_resolved", armnet)):
        delta, p = welch(score, ce, cc)
        b1_rows.append({
            "pipeline_id": pid, "method": name,
            "delta_case_minus_control": float(delta),
            "welch_p": p,
            "direction": "up" if delta > 0 else "down",
            "significant": bool(p < 0.05),
        })

b1 = pd.DataFrame(b1_rows)
b1.to_csv(OUT / "b1_pipeline_scores.csv", index=False)

def summarize_method(df):
    signs = np.sign(df.delta_case_minus_control.to_numpy())
    return {
        "n_pipelines": int(len(df)),
        "n_up": int((signs > 0).sum()),
        "n_down": int((signs < 0).sum()),
        "n_significant": int(df.significant.sum()),
        "n_sign_flips_across_pipelines": int((np.diff(signs) != 0).sum()),
        "dominant_direction_fraction": float(max((signs > 0).sum(),
                                                 (signs < 0).sum()) / len(df)),
    }

b1_summary = {name: summarize_method(g) for name, g in b1.groupby("method")}
# direction disagreement between merged and armnet on the same pipeline
wide = b1.pivot(index="pipeline_id", columns="method", values="direction")
b1_summary["merged_vs_armnet"] = {
    "n_pipelines": int(len(wide)),
    "n_direction_disagreement": int((wide.iloc[:, 0] != wide.iloc[:, 1]).sum()),
}
pd.DataFrame(b1_summary).T.to_csv(OUT / "b1_summary.csv")

# ---------------------------------------------------------------- B3
MG = ["P2RY12", "TMEM119", "CX3CR1", "AIF1", "C1QA", "C1QB", "C1QC",
      "TYROBP", "CSF1R", "ITGAM"]
mg_here = [g for g in MG if g in expr.index]
print(f"microglial markers present: {len(mg_here)}/{len(MG)} -> {mg_here}")
assert len(mg_here) >= 5
mgscore = expr.loc[mg_here].mean(axis=0)

# candidate genes: recurrence frequency across the 25 pipeline DEG tables
counts = {}
for p in sorted((INTER / "pipeline_deg").glob("*_deg.csv")):
    d = pd.read_csv(p)
    for g in d.loc[d.P < 0.05, "sym"].dropna().unique():
        counts[g] = counts.get(g, 0) + 1
freq = pd.Series(counts).sort_values(ascending=False)
candidates = [g for g, n in freq.items() if n >= 10]   # recur in >=10/25 pipelines
print(f"B3 candidates (DEG in >=10 pipelines): {len(candidates)}")

def partial_spearman(x, y, z):
    """Exact B3 partial Spearman: residualize ranks on the microglial composite."""
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
    bx = np.polyfit(rz, rx, 1)
    by = np.polyfit(rz, ry, 1)
    r, p = stats.spearmanr(rx - np.polyval(bx, rz),
                           ry - np.polyval(by, rz))
    return float(r), float(p)

gate_rows = []
for gene in candidates:
    v = expr.loc[gene].to_numpy(float)
    rho_mg, p_mg = stats.spearmanr(v, mgscore.to_numpy(float))
    rho_d, p_d = stats.spearmanr(v, diag)
    prho, pp = partial_spearman(v, diag, mgscore.to_numpy(float))
    # B3 rule: |rho_mg| >= 0.5 AND partial_p > 0.05. The third B3 clause
    # (DESeq2 padj missing or >=0.05) is automatically satisfied here because
    # no DESeq2 padj is available in this demonstration (treated as missing).
    exclude = bool(abs(rho_mg) >= 0.5 and pp > 0.05)
    gate_rows.append({
        "gene": gene, "n_pipelines_deg": int(freq[gene]),
        "rho_microglial_composite": float(rho_mg), "p_mg": float(p_mg),
        "rho_diagnosis": float(rho_d), "p_diagnosis": float(p_d),
        "partial_rho_diagnosis_given_mg": prho, "partial_p": float(pp),
        "contamination_gate_exclude": exclude,
    })

gate = pd.DataFrame(gate_rows).sort_values("p_mg")
gate.to_csv(OUT / "b3_gate.csv", index=False)
excluded = gate.loc[gate.contamination_gate_exclude, "gene"].tolist()
b3_summary = {
    "n_microglial_markers": len(mg_here),
    "n_candidates": len(candidates),
    "n_gate_excluded": len(excluded),
    "gate_excluded_genes": excluded,
    "gate_rule": "abs(rho_mg)>=0.5 AND partial_p>0.05 (third B3 clause treated as missing)",
}
with open(OUT / "closed_loop_summary.json", "w", encoding="utf-8") as fh:
    json.dump({"B1": b1_summary, "B3": b3_summary,
               "n_samples": 10, "n_pipelines": 25}, fh, indent=2)

print("\nB1 summary:\n", pd.DataFrame(b1_summary).T)
print("\nB3 summary:", json.dumps(b3_summary, indent=2))
print("\nClosed-loop done. Outputs in", OUT)
