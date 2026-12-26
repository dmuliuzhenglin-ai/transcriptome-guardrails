# -*- coding: utf-8 -*-
"""Independent consistency checks for results/83_routeA_B2."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "83_routeA_B2"
EXT = OUT / "external"
METHODS = ["rule_gt70", "binomial", "permutation", "shared_reference_mc"]
checks = []


def check(name: str, condition: bool, detail: str = "") -> None:
    checks.append({"check": name, "passed": bool(condition), "detail": detail})
    if not condition:
        raise AssertionError(f"{name}: {detail}")


a = pd.read_csv(OUT / "b2a_replicate_results.tsv", sep="\t")
asum = pd.read_csv(OUT / "b2a_type1_error_summary.tsv", sep="\t")
b = pd.read_csv(OUT / "b2b_replicate_results.tsv", sep="\t")
bsum = pd.read_csv(OUT / "b2b_power_summary.tsv", sep="\t")
null = pd.read_csv(OUT / "b2a_mc_null_distributions.tsv", sep="\t")
check("B2a 1000 evaluations per rho", (a.groupby("rho_noise").size() == 1000).all(),
      str(a.groupby("rho_noise").size().to_dict()))
check("B2b 1000 evaluations per combination",
      (b.groupby(["rho_noise", "true_reversal_q"]).size() == 1000).all())
check("MC null 5000 per rho", (null.groupby("rho_noise").size() == 5000).all(),
      str(null.groupby("rho_noise").size().to_dict()))
check("B2a expected parameter grid", set(a.rho_noise) == {0.0, 0.2, 0.4, 0.5, 0.6, 0.8})
check("B2b expected parameter grid", set(b.true_reversal_q) == {0.55, 0.60, 0.70, 0.80, 0.90}
      and set(b.rho_noise) == {0.4, 0.5})

for method in METHODS:
    if method == "rule_gt70":
        recalc = a.groupby("rho_noise")[method].mean()
    else:
        recalc = a.assign(hit=a[f"p_{method}"] < 0.05).groupby("rho_noise").hit.mean()
    expected = asum[asum.method == method].set_index("rho_noise").rate
    check(f"B2a summary recomputation {method}", np.allclose(recalc.sort_index(), expected.sort_index()))
    if method == "rule_gt70":
        recalcb = b.groupby(["rho_noise", "true_reversal_q"])[method].mean()
    else:
        recalcb = b.assign(hit=b[f"p_{method}"] < 0.05).groupby(["rho_noise", "true_reversal_q"]).hit.mean()
    expectedb = bsum[bsum.method == method].set_index(["rho_noise", "true_reversal_q"]).rate
    check(f"B2b summary recomputation {method}", np.allclose(recalcb.sort_index(), expectedb.sort_index()))

loss = pd.read_csv(OUT / "b2b_power_loss.tsv", sep="\t")
wide = bsum.pivot_table(index=["rho_noise", "true_reversal_q"], columns="method", values="rate")
check("Power loss arithmetic",
      np.allclose(loss.power_loss_binomial_minus_mc,
                  (wide.binomial - wide.shared_reference_mc).to_numpy()) and
      np.allclose(loss.power_loss_permutation_minus_mc,
                  (wide.permutation - wide.shared_reference_mc).to_numpy()))

obs = pd.read_csv(OUT / "real_instance_observed_seed42.tsv", sep="\t").set_index("dataset")
check("Mouse observed 346/407", obs.loc["mouse_Tau22_Lgals3KO", "n_double_hit"] == 407
      and obs.loc["mouse_Tau22_Lgals3KO", "n_reversed"] == 346)
check("Human observed 414/519", obs.loc["human_iMGL_TD139", "n_double_hit"] == 519
      and obs.loc["human_iMGL_TD139", "n_reversed"] == 414)
audit = pd.read_csv(OUT / "real_instance_file_audit.tsv", sep="\t")
check("Original null files internally reproduce summary", audit.summary_matches_recalculation.all())

for prefix, summary_file, directory in [
    ("real_null_dist_", OUT / "real_instance_null_summary_seed42.tsv", OUT),
    ("GSE162092_null_dist_", EXT / "GSE162092_null_summary_seed42.tsv", EXT),
]:
    summary = pd.read_csv(summary_file, sep="\t")
    for _, row in summary.iterrows():
        if prefix.startswith("real"):
            f = directory / f"{prefix}{row.dataset}_rho{int(row.rho_noise * 100)}_seed42.tsv"
        else:
            f = directory / f"{prefix}rho{int(row.rho_noise * 100)}_seed42.tsv"
        d = pd.read_csv(f, sep="\t")
        check(f"{f.name} row count", len(d) == row.n_sims)
        check(f"{f.name} median", np.isclose(d.stat.median(), row.null_median_reversal))
        check(f"{f.name} q95", np.isclose(d.stat.quantile(0.95), row.null_q95))
        p = (1 + (d.stat >= row.obs_reversal).sum()) / (1 + len(d))
        check(f"{f.name} empirical P", np.isclose(p, row.empirical_p))

ext_obs = pd.read_csv(EXT / "GSE162092_observed_reversal.tsv", sep="\t").iloc[0]
genes = pd.read_csv(EXT / "GSE162092_gene_level_reanalysis.tsv", sep="\t")
double = genes[genes.double_hit]
check("External double-hit count", len(double) == ext_obs.n_double_hit)
check("External reversal count", int(double.reversed.sum()) == ext_obs.n_reversed)
check("External reversal fraction", np.isclose(double.reversed.mean(), ext_obs.reversal_fraction))
check("External binomial P", np.isclose(
    stats.binomtest(int(double.reversed.sum()), len(double), 0.5, alternative="greater").pvalue,
    ext_obs['binom_p_vs_0.5']))

for stem in ["Fig_B2a_type1_error_inflation", "Fig_B2b_power_curves",
             "Fig_B2_real_instance_nulls", "Fig_B2_integrated"]:
    pdf = OUT / f"{stem}.pdf"
    png = OUT / f"{stem}.png"
    check(f"{stem} PDF nonempty", pdf.exists() and pdf.stat().st_size > 1000)
    check(f"{stem} PNG nonempty", png.exists() and png.stat().st_size > 1000)
    with Image.open(png) as im:
        im.verify()
    with Image.open(png) as im:
        check(f"{stem} PNG dimensions", im.width >= 1000 and im.height >= 800,
              f"{im.width}x{im.height}")

params = json.loads((OUT / "simulation_parameters.json").read_text(encoding="utf-8"))
check("Master seed 42", params["master_seed"] == 42)
check("REPORT exists", (OUT / "REPORT.md").exists() and (OUT / "REPORT.md").stat().st_size > 5000)

pd.DataFrame(checks).to_csv(OUT / "verification_checks.tsv", sep="\t", index=False)
manifest_rows = []
for f in sorted(OUT.rglob("*")):
    if not f.is_file() or f.name in {"sha256_manifest.tsv", "__pycache__"} or "__pycache__" in f.parts:
        continue
    digest = hashlib.sha256(f.read_bytes()).hexdigest()
    manifest_rows.append({"file": str(f.relative_to(OUT)), "bytes": f.stat().st_size, "sha256": digest})
pd.DataFrame(manifest_rows).to_csv(OUT / "sha256_manifest.tsv", sep="\t", index=False)
print(f"All {len(checks)} checks passed. Manifest contains {len(manifest_rows)} files.")
