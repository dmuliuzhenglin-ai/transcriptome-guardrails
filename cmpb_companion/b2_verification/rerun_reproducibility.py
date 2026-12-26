# -*- coding: utf-8 -*-
"""Rerun B2 and compare core text-output hashes before versus after."""
from pathlib import Path
import hashlib
import subprocess
import sys
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
PYTHON = ROOT / "gsmap_env" / "Scripts" / "python.exe"
CORE = [
    "b2a_replicate_results.tsv",
    "b2a_type1_error_summary.tsv",
    "b2a_mc_null_distributions.tsv",
    "b2b_replicate_results.tsv",
    "b2b_power_summary.tsv",
    "b2b_power_loss.tsv",
    "real_instance_observed_seed42.tsv",
    "real_instance_null_summary_seed42.tsv",
    "real_instance_file_audit.tsv",
    "external/GSE162092_observed_reversal.tsv",
    "external/GSE162092_null_summary_seed42.tsv",
    "external/GSE162092_gene_level_reanalysis.tsv",
    "REPORT.md",
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


before = {name: digest(OUT / name) for name in CORE}
with (OUT / "rerun.log").open("w", encoding="utf-8") as log:
    subprocess.run([str(PYTHON), str(OUT / "run_b2.py")], cwd=ROOT,
                   stdout=log, stderr=subprocess.STDOUT, check=True)
    subprocess.run([str(PYTHON), str(OUT / "verify_b2.py")], cwd=ROOT,
                   stdout=log, stderr=subprocess.STDOUT, check=True)
rows = []
for name in CORE:
    after = digest(OUT / name)
    rows.append({"file": name, "sha256_before": before[name],
                 "sha256_after": after, "identical": before[name] == after})
result = pd.DataFrame(rows)
result.to_csv(OUT / "reproducibility_check.tsv", sep="\t", index=False)
if not result.identical.all():
    raise SystemExit("At least one core output changed across same-seed rerun")
print(f"Same-seed rerun reproduced all {len(CORE)} core text outputs byte-for-byte.")
