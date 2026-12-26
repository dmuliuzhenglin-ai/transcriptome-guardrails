# CMPB reproducibility companion

This directory contains the traceable shared-reference simulation (B2), audit-rebuild scripts, and supplementary figures prepared for the CMPB version of the manuscript.

## Quick check

The portable B2 consistency check needs only the saved tables and a Python environment with `numpy`, `pandas`, and `scipy`:

```powershell
python b2_verification/verify_b2_portable.py
```

Expected result: `all_passed: true` and 17 checks in `b2_verification/portable_verification_results.json`.

This verifier recomputes saved summary rates from replicate tables, empirical P values from saved null distributions, and external reversal-table checks. It does not regenerate every simulation from raw inputs.

## Full source and limitations

- `b2_verification/run_b2.py` documents the complete simulation parameters and can be rerun after restoring its original local input paths and any required public downloads.
- `b2_verification/verify_b2.py` performs additional image, parameter, and manifest checks but assumes the original `results/83_routeA_B2` directory layout.
- `audit_rebuild_scripts/` contains the R/Python scripts used to rebuild the 150-pipeline audit and rho-calibration summaries. Several R scripts contain project-specific input paths and are intended as source documentation rather than one-command downloads.
- `figures/` contains Supplementary Figures S1 and S2 in PNG and PDF form.

## B3 scope

For GSE32534, the exported bridge data supported only two B3 clauses: a strong microglial correlation and a non-significant partial correlation after adjustment. The planned third count-model/DESeq2 adjusted-P clause was unavailable and was not imputed. The saved results therefore demonstrate the gate and its power limitations; they do not estimate that 43% of genes were contaminated.

## Data provenance

Intermediate tables are derived from public GEO records, including GSE32534, GSE162092, and GSE168375, and remain subject to the source repositories' terms. No patient-level identifiable data are included.
