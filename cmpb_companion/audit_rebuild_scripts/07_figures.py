# 07_figures.py
# Vector figures (PDF, fonttype 42) + PNG previews for the rebuilt audit.
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "font.size": 9,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "output")
FIG = os.path.join(ROOT, "figures")

# ---------------------------------------------------------------- Fig A
# Zero-overlap rate under explicitly different denominators.
fig, ax = plt.subplots(figsize=(6.2, 3.4))
labels = ["Cross-dataset\nall 3 lists\n(n=150)",
          "Same-dataset\nmatched\n(n=210)",
          "L1 clean\nsame dataset+contrast\nDEG detected (n=48)"]
vals = [30.0, 48.1, 12.5]
counts = ["45/150", "101/210", "6/48"]
colors = ["#9ec9e2", "#f2b789", "#7fbf7b"]
bars = ax.bar(labels, vals, color=colors, edgecolor="#333", width=0.62)
for b, v, c in zip(bars, vals, counts):
    ax.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}%\n({c})",
            ha="center", va="bottom", fontsize=8.5)
ax.set_ylabel("Zero-overlap pipelines (%)")
ax.set_ylim(0, 60)
ax.set_title("Zero-overlap rate depends on the comparison denominator", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigA_zero_overlap_denominators.pdf"))
fig.savefig(os.path.join(FIG, "FigA_zero_overlap_denominators.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- Fig B
# Same-dataset Jaccard, stratified by contrast and published list.
ov = pd.read_csv(os.path.join(OUT, "overlap_long.csv"))
sd = ov[ov.same_dataset].copy()
sd["group"] = sd.contrast + " | " + sd.published_list
order = sorted(sd.groupby("group").jaccard.median().sort_values().index)
data = [sd.loc[sd.group == g, "jaccard"].values for g in order]

fig, ax = plt.subplots(figsize=(7.4, 3.8))
bp = ax.boxplot(data, vert=True, patch_artist=True, widths=0.55,
                medianprops=dict(color="#b2182b", linewidth=1.2),
                flierprops=dict(marker="o", markersize=2.5, markerfacecolor="#999",
                                markeredgecolor="#999"))
for patch in bp["boxes"]:
    patch.set(facecolor="#c6dbef", edgecolor="#333", linewidth=0.7)
ax.set_xticks(range(1, len(order) + 1))
ax.set_xticklabels(order, rotation=30, ha="right", fontsize=8)
ax.set_ylabel("Jaccard index (same-dataset comparison)")
ax.set_title("Gene-level overlap stays small even for same-dataset comparisons", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigB_jaccard_stratified.pdf"))
fig.savefig(os.path.join(FIG, "FigB_jaccard_stratified.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- Fig C
# Published-list pairwise Jaccard.
pw = pd.read_csv(os.path.join(OUT, "list_pairwise_jaccard.csv"))
fig, ax = plt.subplots(figsize=(5.4, 2.8))
labs = [f"{a}\nvs {b}" for a, b in zip(pw.list_a, pw.list_b)]
bars = ax.bar(labs, pw.jaccard, color="#d8daeb", edgecolor="#333", width=0.55)
for b, v, k in zip(bars, pw.jaccard, pw.intersection_n):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.0006, f"{v:.4f}\n({k} shared)",
            ha="center", va="bottom", fontsize=8)
ax.set_ylabel("Pairwise Jaccard")
ax.set_ylim(0, 0.014)
ax.set_title("The three published lists share almost no genes", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigC_list_pairwise_jaccard.pdf"))
fig.savefig(os.path.join(FIG, "FigC_list_pairwise_jaccard.png"), dpi=300)
plt.close(fig)

print("figures written:", sorted(os.listdir(FIG)))
