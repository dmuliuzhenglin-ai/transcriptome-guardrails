# JCE statistical enhancement companion (v2/v3)

Companion code and frozen outputs for the Journal of Clinical Epidemiology
manuscript:

> *When transcriptome reproduction is unassessable rather than unsuccessful:
> a reporting audit, calibrated simulations and diagnostic framework.*

This directory extends the earlier `cmpb_companion/` release with the
statistical analyses added during JCE revision.

## Contents

- `statistical_enhancement/`
  - v1 audit summaries: Wilson intervals, block sensitivity, uniform overlap
    baseline, repeated-CV uncertainty.
  - v2 analyses: detection/expression-matched stratified null
    (`jce_v2_expression_matched_null.py`), threshold-free rank concordance
    (`jce_v2_full_rankings.R`, `jce_v2_rank_concordance.py`), and the GSE32534
    equivalence test (`jce_v2_gse32534_tost.py`).
  - v3 analyses: BH/BY multiplicity adjustment and 5/10/20-stratum sensitivity
    (`jce_v3_multiplicity_sensitivity.py`), equivalence power and minimum
    detectable effect (`jce_v3_tost_power.py`), and the read-only environment
    preflight (`jce_v3_preflight.py`).
  - Frozen CSV/JSON outputs, `JCE_V2_STATISTICAL_ENHANCEMENT_NOTES.md`,
    `JCE_V3_REVIEWER_RESPONSE_NOTES.md`, and Supplementary Figure S2
    (`JCE_FigS2_tost_power.png`).
- `REPRODUCE.md` — quick verification and full-rerun runbook. In the
  submission package this file sits at the package root and the scripts below
  live under `05_Statistical_Enhancement/`; here the same files are under
  `statistical_enhancement/`.

## Regenerable full-ranking matrices

The genome-wide `full_rankings/` matrices (~40–50 MB of per-contrast
limma/edgeR/DESeq2 tables) are **not** stored in git. They are regenerated with
R 4.4.3 by running:

```sh
Rscript statistical_enhancement/jce_v2_full_rankings.R
```

which rebuilds them from the archived `audit_rebuild` inputs described in
`REPRODUCE.md`. All aggregated rank-concordance outputs are included.

## Paths and external data

The scripts default to the original local workspace and GEO cache paths so the
author machine can rerun them unchanged. On another machine, edit the path
constants (or supply the documented environment overrides) and point the GEO
loader at a local cache. Public accessions used include GSE32534, GSE16969 and
GSE143272, plus the additional cohorts listed in the manuscript.

`jce_v3_multiplicity_sensitivity.py` and `jce_v3_preflight.py` degrade to
bundled CSV-only checks when the external GEO/`audit_rebuild` tree is absent;
see `JCE_V3_REVIEWER_RESPONSE_NOTES.md`.

## Scope and non-claims

These are bounded audit diagnostics, not evidence for a new disease mechanism.
The GSE32534 equivalence/power results are a genome-wide planning demonstration
across mapped genes; the unrecovered per-gene coefficients of the archived
1,366-candidate screen are not reconstructed, and the current results must not
be labelled as that candidate-set test.
