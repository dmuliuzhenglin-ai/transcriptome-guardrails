#!/usr/bin/env python3
"""Local reproducibility preflight for the JCE v3 statistical supplement.

This is intentionally read-only.  It distinguishes:

* bundled artifacts that must ship inside the supplement;
* optional author-machine source trees (GEO matrices, frozen audit rebuild,
  R installation) needed only to regenerate upstream results.

Missing optional sources are reported as "external-missing", not as a package
failure: the BH/BY and power analyses can still be inspected from archived
CSVs/JSON, and the power simulation has no external data dependency.
"""
from __future__ import annotations

import importlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
GEO = Path(r"D:\癫痫_复现审计\data\geo")
OLD = Path(
    r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究"
    r"\2026-12-13_GigaScience_Revision\audit_rebuild"
)
RSCRIPT = Path(r"D:\R\R-4.4.3\bin\Rscript.exe")

PY_MODULES = ["numpy", "pandas", "scipy", "matplotlib", "docx"]

BUNDLED = [
    "jce_v2_expression_matched_overlap.csv",
    "jce_v2_expression_matched_summary.csv",
    "jce_v2_rank_summary.json",
    "jce_v2_gse32534_partial_tost.csv",
    "jce_v2_gse32534_tost_summary.json",
    "jce_v3_multiplicity_summary.json",
    "jce_v3_l1_multiplicity_adjusted.csv",
    "jce_v3_strata_sensitivity.csv",
    "jce_v3_tost_power_summary.json",
    "jce_v3_tost_power_curve.csv",
    "JCE_FigS2_tost_power.png",
    "JCE_V3_REVIEWER_RESPONSE_NOTES.md",
]

EXTERNAL = [
    GEO / "GSE32534_expr.csv",
    GEO / "GSE16969_expr.csv",
    GEO / "GSE143272_expr.csv",
    OLD / "output" / "overlap_long.csv",
    OLD / "output" / "pipeline_deg_long.csv",
    OLD / "output" / "map_GPL570.csv",
    OLD / "output" / "map_GPL10558.csv",
    OLD / "scripts" / "04_build_150.R",
]


def file_info(p: Path) -> dict:
    if p.exists() and p.is_file():
        return {"status": "ok", "bytes": p.stat().st_size}
    return {"status": "missing", "bytes": 0}


def main():
    report = {"python": sys.version.split()[0], "python_modules": {},
              "rscript": {"path": str(RSCRIPT), **file_info(RSCRIPT)},
              "bundled_artifacts": {}, "external_sources": {}}

    for m in PY_MODULES:
        try:
            mod = importlib.import_module(m)
            report["python_modules"][m] = {
                "status": "ok", "version": getattr(mod, "__version__", "unknown")}
        except Exception as e:  # pragma: no cover - environment diagnostic
            report["python_modules"][m] = {"status": "missing", "error": repr(e)}

    for name in BUNDLED:
        report["bundled_artifacts"][name] = file_info(HERE / name)

    for p in EXTERNAL:
        report["external_sources"][str(p)] = file_info(p)

    n_bundle_missing = sum(
        v["status"] != "ok" for v in report["bundled_artifacts"].values())
    n_ext_missing = sum(
        v["status"] != "ok" for v in report["external_sources"].values())
    report["summary"] = {
        "bundled_missing": n_bundle_missing,
        "external_missing": n_ext_missing,
        "full_rerun_possible": n_ext_missing == 0
        and report["rscript"]["status"] == "ok",
        "note": ("external_missing is expected when the ZIP is unzipped on a "
                 "different machine and does not invalidate archived outputs."),
    }

    out = HERE / "jce_v3_preflight.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report["summary"], ensure_ascii=False, indent=2))
    print(f"report: {out}")
    # Only missing shipped artifacts are a hard failure for the package.
    sys.exit(1 if n_bundle_missing else 0)


if __name__ == "__main__":
    main()
