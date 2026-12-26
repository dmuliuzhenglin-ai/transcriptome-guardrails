# Guardrails for transcriptome re-analysis

Reproducibility code and audited intermediate data for the manuscript *"Guardrails for
transcriptome re-analysis: an audited pipeline and three calibrated checks for pathway direction,
shared-reference reversal, and sample-unit contamination"* (prepared for **Computer Methods and
Programs in Biomedicine**; not yet submitted at the time of this commit).

The repository connects the **problem** to the **solution** on the same real dataset
(GSE32534): the fixed B1 (direction-resolved pathway scoring) and B3 (contamination gate)
algorithms are applied to the audited 25 leave-one-out 4-versus-4 differential-expression pipelines.

## What is inside
```
r_bridge/01_prepare_pipelines.R   R 4.4.3 + Bioconductor: audit preprocessing + 25 DEG tables
        |  (file bridge; no rpy2/reticulate)
        v
python/02_closed_loop_b1_b3.py    numpy/pandas/scipy: B1 direction scoring + B3 gate
python/03_make_closed_loop_figure.py            publication figure (vector PDF, fonttype 42)
intermediate/                     probe->symbol map, symbol matrix, manifest, 25 DEG tables
output/                           b1/b3 CSV tables and closed_loop_summary.json
cmpb_companion/                   B2 verification, audit-rebuild scripts, and supplementary figures
requirements-cmpb.txt             Python dependencies for the portable checks
requirements-r.txt                R packages used by the bridge and audit scripts
README_closed_loop.md             detailed closed-loop methods and interpretation (Chinese)
```

## Reproduce
```powershell
# 1. R bridge (1-2 minutes)
& "D:\R\R-4.4.3\bin\Rscript.exe" r_bridge/01_prepare_pipelines.R
# 2. Python closed loop
python python/02_closed_loop_b1_b3.py
# 3. Figure
python python/03_make_closed_loop_figure.py
```
**Environment:** R 4.4.3 (limma, edgeR, DESeq2, hgu133plus2.db); Python 3.14
(numpy, pandas, scipy, scikit-learn, matplotlib). The two language stacks communicate only
through exported files.

### Portable B2 consistency check

```powershell
python -m pip install -r requirements-cmpb.txt
python cmpb_companion/b2_verification/verify_b2_portable.py
```

This check uses saved replicate tables, null distributions, and external summary tables; it does
not require patient-level uploads. The complete B2 simulation source and audit-rebuild scripts are
under `cmpb_companion/`; see `cmpb_companion/README.md` for path and rerun limitations.

## Headline results (computed, not asserted)
- The R bridge reproduces the audit exactly: union 7,662 genes; median list 1,572 (1,213-2,987);
  444 (5.8%) stable in at least 80% of pipelines; 261 present in all 25.
- **B1:** the direction-agnostic merged score calls the pathway down in 25/25 pipelines, while
  the direction-resolved arm-net score calls it up in 20/25; the two disagree in 20/25. All
  Welch P > 0.05 (smallest 0.051), so this is a directional ambiguity, not a powered effect.
- **B3:** Using the two clauses evaluable in the GSE32534 bridge, 591/1,366 candidates are flagged,
  but 79.6% have partial P > 0.05 (median 0.187). The planned third count-model adjusted-P clause
  was unavailable and was not imputed. At n = 10 this is power-limited and is **not** a contamination
  rate. The higher-sample gate demonstration uses GSE168375 (n = 49; the fixed gate excludes LPCAT2
  and SPP1).

## Citation and code version

For reproducibility, cite the exact GitHub commit or release used in the manuscript. The CMPB
companion was first added on `main`; a version tag should be created only after the intended
release archive is confirmed.

Earlier repository metadata lists the following Zenodo concept record. Its current resolution
should be checked before use in a manuscript:

- Concept DOI metadata: https://doi.org/10.5281/zenodo.25143130
- Zenodo record metadata: https://zenodo.org/records/25143130

Suggested software citation until a new version-specific DOI is available: Liu, Z.
*transcriptome-guardrails*. GitHub, exact commit URL corresponding to the version used.

## License
Released under the [MIT License](LICENSE), except where underlying data providers retain their
own terms. The intermediate tables are derived from public GEO datasets (GSE32534 and related
series) and remain subject to those repositories' use conditions.
