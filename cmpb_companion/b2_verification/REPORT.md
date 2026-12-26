# B2 flagship benchmark: shared-reference noise null versus conventional tests

Date: 2026-12-04. All new stochastic analyses use master seed **42**. Main entry point: `run_b2.py`.

## Executive result

At **rho_noise = 0.5**, with the true reversal probability fixed at 50% and nominal alpha = 0.05, the actual type-I error was **100.0% for the one-sided binomial test**, **100.0% for naive gene-sign permutation**, **98.3% for the no-test >70% rule**, and **5.9% for the shared-reference Monte Carlo null**. Each rate is based on 1000 independent evaluation simulations; Wilson 95% intervals are in `b2a_type1_error_summary.tsv`.

The corresponding binomial false-positive rates across rho_noise = 0, 0.2, 0.4, 0.5, 0.6, 0.8 were 3.6%, 97.9%, 100.0%, 100.0%, 100.0%, 100.0%. This is the principal calibration result, not an estimate from the real datasets.

## Statistical framework and contrast geometry

For gene g, let A be the disease log2 fold change and B the rescue log2 fold change. The reversal-orientation design is **A = disease - control; B = treated disease - untreated disease**. The untreated disease samples are shared, so the errors are negatively correlated:

```
A_g = delta_g + sigma ( sqrt(rho) u_g + sqrt(1-rho) e_1g )
B_g = beta_g  + sigma (-sqrt(rho) u_g + sqrt(1-rho) e_2g )
(u_g,e_1g,e_2g) ~ iid N(0,1)
Var(error_A)=Var(error_B)=sigma^2
Cov(error_A,error_B)=-rho sigma^2
Corr(error_A,error_B)=-rho
```

For n_de disease-DE genes, delta is sampled with replacement from the empirical mouse Tau22 disease log2FC distribution; all other delta values are zero. For a disease-DE gene, R_g ~ Bernoulli(q) and beta_g = -kappa delta_g when R_g=1 and +kappa delta_g otherwise. Thus q is the true reversal probability; q=0.5 is the null of no preferential reversal. kappa=0.1 makes the perturbation signal weak relative to noise and yields double-hit set sizes comparable to the case studies. This parameter was chosen during protocol piloting and is a limitation, not a fitted claim about real biology.

Both contrasts undergo the source-style filters |log2FC| > 0.3 and |log2FC|/sigma > 1.96. sigma=0.153061, so the two thresholds are equally binding. The statistic is T = (1/n_DH) sum_g I(A_g B_g < 0) among n_DH doubly-hit genes; simulations with n_DH<30 are rejected (none were expected in the primary design).

**Orientation warning.** If both logFCs are literally formed against the same control (A=D-C and B=T-C), the shared-control covariance is +rho sigma^2, not -rho sigma^2; that geometry inflates sign *concordance*, not reversal. See `contrast_geometry.tsv`. The B2 reversal experiment therefore uses the biologically appropriate rescue contrast B=T-D, exactly as in M4. Reporting otherwise would reverse the statistical mechanism.

## Compared procedures

1. **No test / >70% rule:** reject when T>0.70; this is an empirical decision rule, not a calibrated p-value.
2. **One-sided exact binomial:** K~Binomial(n_DH,0.5); p=P(X>=k), reject p<0.05.
3. **Naive permutation:** independently permute gene sign labels with P(sign)=0.5, 199 permutations per replicate; add-one p-value. This deliberately represents the common gene-label procedure that ignores shared-reference covariance. It is not a sample-label permutation (impossible from summary logFC tables).
4. **Shared-reference MC:** independently generate 5000 null datasets at q=0.5 with the same rho, filtering and calibration; p=(1+#T_null>=T_obs)/(1+5000). The calibration and evaluation simulations are independent, avoiding reuse of the evaluation data to construct its null.

G=20,000, n_de=3,771, target disease hits=3,771, seed=42, 1000 evaluation replicates per parameter combination. B2b reuses the independent B2a null at rho=0.4/0.5 and evaluates q=[0.55, 0.6, 0.7, 0.8, 0.9].

## B2a calibration table

| rho_noise | >70% rule | Binomial | Permutation | Shared-reference MC |
|---:|---:|---:|---:|---:|
| 0.0 | 0.0% | 3.6% | 3.4% | 4.0% |
| 0.2 | 0.0% | 97.9% | 97.7% | 4.2% |
| 0.4 | 52.5% | 100.0% | 100.0% | 6.5% |
| 0.5 | 98.3% | 100.0% | 100.0% | 5.9% |
| 0.6 | 100.0% | 100.0% | 100.0% | 5.6% |
| 0.8 | 100.0% | 100.0% | 100.0% | 5.5% |


The no-test and conventional-test rates are **false-positive rates**, not power. MC rates near 5% support calibration under the model; small deviations are Monte Carlo variation and are quantified by the Wilson intervals.

## B2b power and the cost of calibration

At rho_noise=0.5, MC power was 26.6% at q=55%, 68.8% at q=60%, and 99.7% at q=70%; the corresponding binomial and permutation powers were all 100%. Thus the visible cost of calibration is concentrated in the weak-effect region (q=55-60%). The naive tests' apparent power cannot be interpreted as superior performance because their null rejection rates are already severely inflated. Full power curves and pairwise power-loss columns are in `b2b_power_summary.tsv` and `b2b_power_loss.tsv`.

## Real-instance audit and seed-42 reproduction

The six original `results/74_reanalysis_topreview/m4_null_dist_*.tsv` files each contain 500 simulations. Recomputing median, q95, maximum, empirical p and median n_DH from those files reproduces every value in the original summary (`real_instance_file_audit.tsv`). Observed merges exactly reproduce mouse 346/407=85.0123% and human 414/519=79.7688%.

An independent seed-42 rerun at rho_noise=0.5 gave:

- Human iMGL TD139: null median 67.26%, observed 79.77%, MC P=0.0020 (original M4 P=0.001996).
- Mouse Tau22 Lgals3-KO: null median 82.50%, observed 85.01%, MC P=0.1238 (original M4 P=0.143713).

These are independent Monte Carlo reruns, so the last digits need not equal the original files; the human/mouse inferential contrast is preserved.

## B2c external public rescue dataset

**Included: GSE162092**, Williams-Beuren syndrome complete-deletion mouse cortex, untreated WT, untreated CD, VERCUR-treated CD (n=3/group; treated WT not used). The paper reports a treatment-rescue design and GEO accession; the normalized count matrix and series matrix were downloaded from NCBI GEO. [Frontiers](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2021.670785/full "citation"), [NCBI GEO](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162092/ "citation")

Protein-coding genes were analyzed on log2(normalized count+1), using two-sample Student t-tests and |log2FC|>log2(1.25). A=CD vehicle-WT vehicle; B=CD VERCUR-CD vehicle. This yielded 502 disease hits, 111 rescue hits and 33 double-hit genes, of which 32 reversed: **96.97%**. The one-sided binomial P=3.96e-09; naive permutation P=0.0002. Under the shared-reference MC null at rho=0.5, null median=95.71%, **P=0.2056**.

This is an exploratory reanalysis with only three samples/group and nominal (not FDR) filtering; it demonstrates portability of the workflow, not independent biological confirmation. A second dataset was not forced into the analysis. Search candidates GSE153454 (treatment-only BV2) and GSE146176 (light-damage retina without a matched rescue arm in the identified record) were excluded for lacking the required three-group contrast.

## Limitations

- The Gaussian, common-sigma model abstracts away gene-wise variance, sample-size imbalance, non-normality and gene-gene correlation.
- rho_noise is specified rather than estimated from raw sample-level data; real-data claims are therefore sensitivity statements over rho=0.4/0.5/0.6.
- The marginal MC null follows M4 and does not condition exactly on the observed n_DH.
- kappa=0.1 and the empirical effect pool define a specific operating regime; results should not be extrapolated to strong, genome-wide random perturbation effects without rerunning the supplied script.
- The external analysis uses normalized counts and a simple t-test, not the original author's full GLM/CV pipeline.

## Reproduction

```
gsmap_env/Scripts/python.exe results/83_routeA_B2/run_b2.py
gsmap_env/Scripts/python.exe results/83_routeA_B2/verify_b2.py
```

Outputs include per-replicate TSVs, null distributions, summary tables with Wilson intervals, PDF+PNG figures, external gene-level results and this report.
