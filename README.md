# Guardrails for transcriptome re-analysis

Reproducibility code and audited intermediate data for the manuscript *"Guardrails for
transcriptome re-analysis: three calibrated safeguards for pathway direction, perturbation
reversal and sample contamination, motivated by an audit of 150 epilepsy differential-expression
pipelines"* (submitted to **Bioinformatics**, Oxford University Press).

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

## Headline results (computed, not asserted)
- The R bridge reproduces the audit exactly: union 7,662 genes; median list 1,572 (1,213-2,987);
  444 (5.8%) stable in at least 80% of pipelines; 261 present in all 25.
- **B1:** the direction-agnostic merged score calls the pathway down in 25/25 pipelines, while
  the direction-resolved arm-net score calls it up in 20/25; the two disagree in 20/25. All
  Welch P > 0.05 (smallest 0.051), so this is a directional ambiguity, not a powered effect.
- **B3:** 591/1,366 candidates are flagged, but 79.6% have partial P > 0.05 (median 0.187). At
  n = 10 this is power-limited and is **not** a contamination rate. The high-power gate evidence
  uses GSE168375 (n = 49; the gate excludes LPCAT2 and SPP1).

## Citation and DOI
A citable DOI for this release is issued through Zenodo. The DOI and full citation will be added
here once the archived release is published (see the *Releases* and *Cite this repository* panel).

## License
Released under the [MIT License](LICENSE), except where underlying data providers retain their
own terms. The intermediate tables are derived from public GEO datasets (GSE32534 and related
series) and remain subject to those repositories' use conditions.
