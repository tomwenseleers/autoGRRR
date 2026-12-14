# bestrankGRDA

**Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery**

[Examples](https://tomwenseleers.github.io/bestrankGRDA/articles/examples.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGRDA/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGRDA/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGRDA/reference/index.html) · [Changelog](https://tomwenseleers.github.io/bestrankGRDA/news/index.html)

---

`bestrankGRDA` unifies classical and generalised constrained ordination and multivariate reduced-rank regression under a single Fisher-information penalised-deviance framework, recovering the optimal canonical rank automatically in one warm-started pass on both dense matrices and sparse `Matrix::dgCMatrix` inputs. Built for biostatisticians, community ecologists, evolutionary biologists, and multi-omics bioinformaticians, the same `bestrankGRDA()` (or alias `glm_rrr()`) call covers:

1. **Classical, partial, and correlation redundancy analysis (RDA)** — exact Gaussian covariance RDA, correlation RDA (`scale_Y = TRUE`), and partial RDA conditioning out spatial, phylogenetic, or batch nuisance covariates `W`, including matrix-free sparse `Matrix::dgCMatrix` computation with zero densification up to hundreds of millions of cells.
2. **High-dimensional sparse RDA and supervised biclustering ($q > n$)** — Kraft-coded entrywise $\ell_0$ support selection on predictors (`sparse = "predictors"`), responses (`sparse = "responses"`), or both (`sparse = "both"`), with scale-invariant ridge stabilisation (`ridge_c`) for collinear omics blocks.
3. **Generalised exponential-family GLM reduced-rank regression (GLM-RRR) and constrained ordination** — Poisson, Bernoulli/binomial presence-absence, negative-binomial NB2 (`grda_nb()`, with common or per-species overdispersion $\theta_j$), Gamma, inverse-Gaussian, and quasi-likelihoods with known offsets (such as library size or sampling effort), conditioning covariates `W`, and native missing response entries (`NA`).
4. **Nonnegative constrained factorisations** — nonnegative canonical predictor weights and/or response loadings (`nonnegative = TRUE` or `"predictors"` / `"responses"`) across any exponential dispersion family and smooth link.
5. **Independent axis confirmation and permutation inference** — split-sample likelihood-ratio axis tests (`validate_axes()`) and Freedman–Lane partial permutation tests (`permute_axes()`), both operating matrix-free on sparse `dgCMatrix` inputs.

---

## One Objective, Four Families of Constrained Factorisations

Given a multivariate response matrix $Y \in (\mathbb{R} \cup \{\mathrm{NA}\})^{n \times p}$, explanatory predictors $X \in \mathbb{R}^{n \times q}$, optional conditioning covariates $W \in \mathbb{R}^{n \times r}$ (spatial eigenvectors, phylogenetic principal components, or experimental batches), known offset $O \in \mathbb{R}^{n \times p}$, and observation weights $w_{ij}$ ($w_{ij} = 0$ on missing `NA` cells), `bestrankGRDA()` models

$$\mu_{ij} = h(\eta_{ij}), \qquad \eta = O + \mathbf{1}_n \alpha^\top + W \Gamma^\top + (X C) V^\top,$$

where $C \in \mathbb{R}^{q \times k}$ holds the canonical predictor weights, $F = X C \in \mathbb{R}^{n \times k}$ are the constrained site or sample scores, and $V \in \mathbb{R}^{p \times k}$ holds the response (species, gene, or trait) loadings. The canonical rank $k$ is selected automatically by minimising the scaled unit deviance plus axis-wise Fisher-information penalties:

$$Q_\bullet(\Theta) = \sum_{(i,j) \in \Omega} \frac{w_{ij}}{\phi_j}\, d\!\bigl(Y_{ij},\, h(\eta_{ij})\bigr) + \sum_{d=1}^{k} Q_{\bullet, d}, \qquad \bullet \in \{\mathrm{pred}, \mathrm{sup}\}.$$

| Constrained Model Family | Typical Domain Applications | Key `bestrankGRDA(Y, X, ...)` Arguments | Solver & Rank Calibration |
|---|---|---|---|
| **1. Dense & Sparse Gaussian / Partial / Correlation RDA** | Community ordination with spatial PCNMs, evolutionary morphometrics & trait syndromes, large sparse scRNA-seq / OTU tables | `family = gaussian()`, optional `W`, `scale_Y = TRUE`, dense or `Matrix::dgCMatrix` `Y` / `X` | Matrix-free $O(\mathrm{nnz}(Y)\,q_{\mathrm{eff}})$ spectral path + exact Gavish–Donoho / Wishart threshold |
| **2. High-Dimensional Sparse GRDA & Bi-Sparse Regression ($q > n$)** | Multi-omics integration (miRNA → mRNA, methylation → proteome, eQTLs), indicator-species selection | `sparse = "predictors" \| "responses" \| "both"`, optional `ridge_c` | OpenMP C++17 $O(np + nq)$ exact coordinate path + Kraft-coded $\ell_0$ support penalty |
| **3. Exponential-Family GLM-RRR & Constrained Ordination** | Overdispersed species abundances (`grda_nb()`), presence-absence distribution models (`binomial("logit")`), microbiome 16S counts with library-size `offset`, biomass (`Gamma("log")`) | Any EDF / quasi `family` + link; `dispersion_mode = "column"` for per-species $\theta_j$; optional `W`, `offset`, `trials`, and `NA` | OpenMP C++17 1-D Newton/Fisher scoring with self-bounded monotone log-curvature updates |
| **4. Nonnegative Constrained Factorisation** | Additive environmental drivers, nonnegative species or gene-module responses | `nonnegative = TRUE \| "predictors" \| "responses"` with any `family` and optional `sparse` | Projected 1-D OpenMP C++17 cyclic scoring |

---

## Selected Results Across Simulations, Ecology, and Multi-Omics Genomics

### 1. Exact Rank Calibration, Prediction Risk, and High-Dimensional $q > n$ Recovery

![Simulation calibration: exact rank recovery, held-out test MSE, and high-dimensional q > n sparse GRDA](man/figures/fig1_simulation_calibration.png)

- **Gaussian RDA SNR sweep ($n = 120, p = 50, q = 15, k = 3$)**: All `bestrankGRDA` criteria achieve **100% exact null control** (`0%` false positives at $s_0 = 0$). Across every positive signal strength, `ic = "prediction"` with optimal singular-value shrinkage (`predict(..., shrink = TRUE)`) delivers the **lowest held-out test MSE (`0.039–0.043`)**, outperforming `vegan::rda + anova` (`0.046–0.055`), `pls::plsr` 5-fold CV (`0.049–0.080`, which overfits to $\hat{k} = 4.6$ at $s_0 = 3$), and BIC (`0.042–0.161`). Finite-sample bidiagonal Wishart calibration (`ic = "support", null_draws = 199`) matches `vegan::rda + anova` in weak-SNR rank detection (**95%–100%** exact for $s_0 \ge 1.15$) while running **~150× faster** (`2–3 ms` vs `363–458 ms`).
- **High-dimensional $q = 200 > n = 100$ sparse GRDA**: Recovering 12 active predictors out of 200 with $k = 3$ latent axes, `bestrankGRDA(..., sparse = "predictors")` achieves **100% exact rank**, held-out signal **$R^2 = 0.978\text{–}0.995$**, and predictor selection **$F_1 = 0.964\text{–}0.993$** in `0.20 s`, substantially outperforming oracle-rank `mixOmics::spls(ncomp = 3, keepX = c(4, 4, 4))` ($R^2 = 0.823\text{–}0.865$), dense `bestrankGRDA` ($R^2 = 0.442\text{–}0.473$), and `pls::plsr` ($R^2 = 0.370\text{–}0.400$).

### 2. Real Community Ecology & Soil Microbiome Applications

![Ecology and microbiome benchmarks: Oribatid mites Partial NB2 triplot, wood-decaying fungi binary ordination, and Arctic soil 16S microbiome](man/figures/fig2_ecology_microbiome.png)

- **Oribatid mites (`vegan::mite`, $70 \times 35$ counts)**: With species-specific NB2 overdispersion (`dispersion_mode = "column"`), `bestrankGRDA` automatically selects $k = 4$ in **`1.12 s`** (**11.0× faster** than `gllvm` AIC selection over ranks 1–4 at `12.31 s`) and delivers higher 5-fold CV held-out NB2 log-likelihood gain (**`+436`** vs **`+359`** for `gllvm`). Conditioning on four broad-scale spatial PCNM eigenvectors (`W = mite.pcnm[, 1:4]`) removes one spatially confounded axis ($k = 4 \to 3$) in **`0.86 s`**, cleanly isolating substrate water content, density, and microtopography gradients.
- **Wood-decaying fungi (`gllvm::fungi`, $1{,}666 \times 166$ binary = $276{,}556$ cells)**: `bestrankGRDA` Bernoulli-logit automatically recovers $k = 6$ canonical axes in **`28.1 s`** (**2.4× faster** than `gllvm(..., method = "EVA", optim.method = "L-BFGS-B", sd.errors = FALSE)` fitting a *single* fixed rank $k = 3$ in **`68.3 s`**), achieves **higher held-out ROC AUC (`0.8916` vs `0.8743`)** and **lower held-out log-loss (`0.1722` vs `0.1800` for `gllvm` and `0.1787` for Gaussian RDA)**, and confirms all 6 axes on the independent 20% test split via `validate_axes()` ($p < 10^{-53}$).
- **Arctic soil 16S microbiome (`gllvm::microbialdata`, $56 \times 985$ sparse `dgCMatrix` OTUs, `63.4%` zeros)**: Incorporating log library-size offsets and per-taxon $\theta_j$, `bestrankGRDA` recovers $k = 4$ canonical axes in **`7.60 s`** (5-fold CV $\log(1+y)$ $R^2 = 0.585$), separating Arctic soil regions along soil pH, phosphorus, and organic-matter gradients; enabling `sparse = "responses"` isolates **406 indicator OTUs** (pruning `58.8%` of taxa) in **`4.97 s`**.

### 3. Real Multi-Omics Genomics & Nine Exponential-Family Models

![Multi-omics genomics on TCGA breast cancer and 9-family exponential-family simulation grid](man/figures/fig3_genomics_and_edf.png)

- **TCGA breast cancer multi-omics (`mixOmics::breast.TCGA`, $n_{\mathrm{train}} = 150, n_{\mathrm{test}} = 70$, $q = 184$ miRNAs $> n$ predicting $p = 200$ mRNAs)**: On the independent 70-patient test cohort, `bestrankGRDA (sparse = "predictors", ridge_c = 0.5)` achieves the **highest held-out mRNA prediction $R^2$ (`0.2485`)** in `0.41 s` (beating both `mixOmics::spls` at `0.2384` and 10-component `pls::plsr` at `0.2389`), while `bestrankGRDA (sparse = "both")` achieves the **highest unsupervised tumour-subtype 5-NN accuracy (`90.0%` = 63/70 Basal/Her2/LumA patients)** in `0.38 s` without ever seeing subtype labels.
- **Rat liver toxicity transcriptomics (`mixOmics::liver.toxicity`, $64 \times 3{,}116$ genes $\leftarrow 10$ clinical chemistry markers)**: Correlation RDA (`scale_Y = TRUE`) runs in **`0.01 s`** (more than 30× faster than `pls::plsr`), with optimal singular-value shrinkage lifting 5-fold CV gene-expression $R^2$ by `+33.8%` (`0.1543 → 0.2064`).
- **Nine exponential-family models (162 matrices)**: Across Gaussian, Partial Gaussian, Correlation RDA, Poisson-log, NB2-log (common and per-species $\theta_j$), Binomial-logit, Bernoulli-logit, and Gamma-log, `bestrankGRDA` achieves **54/54 (`100%`) exact null recovery** and **107/108 (`99.1%`) exact signal rank recovery** (mean $R^2 = 0.963\text{–}0.998$).

### 4. Matrix-Free Sparse `dgCMatrix` Scaling (500M Cells) & Deterministic OpenMP Speedup

![Matrix-free sparse dgCMatrix scaling up to 500M cells and deterministic OpenMP speedup](man/figures/fig4_sparse_and_openmp_scaling.png)

- **Zero-densification sparse RDA**: On sparse `Matrix::dgCMatrix` matrices (`0.5%` nonzeros, $q = 15$ predictors, $r = 4$ conditioning covariates) up to **`50,000 × 10,000` (`500 million` cells, `30 MB` sparse vs `4,000 MB` dense)**, `bestrankGRDA` recovers the exact rank $k = 3$ in **`1.04 s`** (Partial Covariance RDA) and **`1.31 s`** (Partial Correlation RDA). At `2,000 × 1,000`, it is already **>100× faster** than dense `vegan::rda` (`0.01 s` vs `1.49 s`).
- **Bit-for-bit deterministic OpenMP parallelism**: Compiled C++17 cyclic kernels preserve deterministic thread-independent summation across `ncores = 1, 2, 4, 8`, reaching **`4.29×`** speedup on NB2-log GRDA (`22.39 s → 5.22 s`), **`4.11×`** on Poisson-log GRDA (`24.34 s → 5.92 s`), and **`4.05×`** on Bernoulli-logit GRDA (`10.32 s → 2.55 s`) with identical exact rank $k = 3$.

---

## Information Criteria

| Criterion (`ic = ...`) | Target Risk | Theoretical Guarantee | Recommended Use |
|---|---|---|---|
| `"prediction"` (default) | Mean-matrix Bregman / Frobenius prediction error | Exact **Gavish–Donoho** / **Bunea–She–Wegkamp** equivalence in Gaussian RDA; Mallows $C_p$ limit $2(a_c + a_v + C)$ at high SNR | Best held-out prediction (pair with `predict(..., shrink = TRUE)` on Gaussian RDA) |
| `"support"` | Axis detection & sparse support recovery | Finite-sample $\mathbb{P}(\hat{k} > 0 \mid \text{null}) \le \alpha$ via projected Marchenko–Pastur bound or OpenMP bidiagonal Wishart calibration (`null_draws = 199`) | High weak-SNR detection power matching permutation tests ~150× faster |
| `"bic"` | Classical BIC baseline | $(s_c + s_v - 1)\log|\Omega| + 2C$ | Conservative reference baseline |

---

## Installation

The R package resides in the `bestrankGRDA` subdirectory and requires a C++17 compiler:

```r
install.packages(c("remotes", "Matrix", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGRDA", subdir = "bestrankGRDA")
```

---

## Quick Start

```r
library(bestrankGRDA)

# 1. Partial Negative-Binomial GRDA for community ecology (species-specific dispersion)
data(mite, mite.env, mite.pcnm, package = "vegan")
X <- model.matrix(~ SubsDens + WatrCont + Substrate + Shrub + Topo - 1, data = mite.env)
W <- as.matrix(mite.pcnm[, 1:4])  # condition out broad-scale spatial autocorrelation
fit_eco <- bestrankGRDA(as.matrix(mite), X, W = W,
                        family = grda_nb(), dispersion_mode = "column")
summary(fit_eco)

# 2. High-dimensional sparse multi-omics GRDA (q = 184 miRNAs > n = 150 -> 200 mRNAs)
data(breast.TCGA, package = "mixOmics")
fit_omics <- bestrankGRDA(as.matrix(breast.TCGA$data.train$mrna),
                          as.matrix(breast.TCGA$data.train$mirna),
                          sparse = "predictors", ridge_c = 0.5)
pred_mrna <- predict(fit_omics, newdata = as.matrix(breast.TCGA$data.test$mirna))
validate_axes(fit_omics,
              as.matrix(breast.TCGA$data.test$mrna),
              as.matrix(breast.TCGA$data.test$mirna))

# 3. Matrix-free sparse Correlation RDA on a Matrix::dgCMatrix response table
Y_sp <- Matrix::rsparsematrix(5000, 1000, density = 0.01)
X_env <- matrix(rnorm(5000 * 10), 5000, 10)
fit_sp <- bestrankGRDA(Y_sp, X_env, scale_Y = TRUE, ic = "support", null_draws = 199)
permute_axes(fit_sp, Y_sp, X_env, permutations = 199)
```

---

## Citation

If you use `bestrankGRDA` in published work, please cite the package and accompanying paper:

```r
citation("bestrankGRDA")
```

> Wenseleers, T. (2026). *bestrankGRDA: Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery*. R package version 0.1.0. https://tomwenseleers.github.io/bestrankGRDA/

The companion manuscript targeting *Biometrics* (including full LaTeX source and compiled PDF) is available in [`bestrankGRDA-paper/`](https://github.com/tomwenseleers/bestrankGRDA/tree/main/bestrankGRDA-paper).

---

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon was used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors’ own, and the authors take full responsibility for the work presented here.
