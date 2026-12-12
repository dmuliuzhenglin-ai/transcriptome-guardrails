# -*- coding: utf-8 -*-
"""
03_make_closed_loop_figure.py
Generate Plan C closed-loop Figure (B1 direction divergence + B3 gate diagnostic)
from the closed-loop outputs. Vector PDF (fonttype 42) + 300 dpi PNG.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.size"] = 9

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
FIG = ROOT.parents[0] / "figures"
FIG.mkdir(parents=True, exist_ok=True)

b1 = pd.read_csv(OUT / "b1_pipeline_scores.csv")
gate = pd.read_csv(OUT / "b3_gate.csv")

merged = b1[b1.method == "merged_undirected"].reset_index(drop=True)
armnet = b1[b1.method == "armnet_resolved"].reset_index(drop=True)
x = np.arange(len(merged))

fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.2),
                               gridspec_kw={"width_ratios": [1.05, 1]})

# ---- Panel A: B1 direction divergence across 25 pipelines ----
w = 0.38
axA.bar(x - w/2, merged.delta_case_minus_control, w, color="0.55",
        label="Merged (undirected)")
ac = np.where(armnet.delta_case_minus_control > 0, "#2c6fbb", "#c0392b")
axA.bar(x + w/2, armnet.delta_case_minus_control, w, color=ac,
        label="Arm-net (resolved)")
axA.axhline(0, color="k", lw=0.8)
axA.set_xticks(x)
axA.set_xticklabels(merged.pipeline_id, rotation=90, fontsize=6.5)
axA.set_ylabel("Case - control score (delta)")
axA.set_title("A. B1 direction divergence (20/25 pipelines)")
axA.legend(frameon=False, fontsize=8, loc="lower right")
axA.text(0.01, 0.04, "All Welch P > 0.05 (4v4, n=8)",
         transform=axA.transAxes, fontsize=7.5, color="0.25")

# ---- Panel B: B3 gate diagnostic ----
excluded = gate.contamination_gate_exclude
keep = ~excluded
axB.scatter(gate.loc[keep, "rho_microglial_composite"],
            gate.loc[keep, "partial_p"], s=6, color="0.65",
            label=f"Retained ({int(keep.sum())})", alpha=0.7)
axB.scatter(gate.loc[excluded, "rho_microglial_composite"],
            gate.loc[excluded, "partial_p"], s=8, color="#e08214",
            label=f"Gate-flagged ({int(excluded.sum())})", alpha=0.75)
axB.axvline(0.5, color="k", ls="--", lw=0.8)
axB.axvline(-0.5, color="k", ls="--", lw=0.8)
axB.axhline(0.05, color="k", ls=":", lw=0.8)
axB.set_xlabel("rho with microglial composite")
axB.set_ylabel("partial P (diagnosis | microglia)")
axB.set_title("B. B3 gate (n=10, low power)")
axB.legend(frameon=False, fontsize=7.5, loc="upper right")
axB.set_ylim(-0.05, 1.08)
axB.text(0.02, 0.03, "79.6% have partial P > 0.05;\nflag rate is power-limited, not a contamination rate",
         transform=axB.transAxes, va="bottom", fontsize=7.2, color="0.2",
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.8))

fig.tight_layout()
fig.savefig(FIG / "Figure_5_closed_loop.pdf", bbox_inches="tight")
fig.savefig(FIG / "Figure_5_closed_loop.png", dpi=300, bbox_inches="tight")
print("saved", FIG / "Figure_5_closed_loop.pdf")
