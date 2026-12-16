# bestrankGRDA

**Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery**

[Examples](https://tomwenseleers.github.io/bestrankGRDA/articles/examples.html) · [CoDA & Ordination](https://tomwenseleers.github.io/bestrankGRDA/articles/compositional-and-discriminant.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGRDA/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGRDA/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGRDA/reference/index.html) · [Changelog](https://tomwenseleers.github.io/bestrankGRDA/news/index.html)

---

`bestrankGRDA` unifies classical and generalised constrained ordination, pseudocount-free compositional regression, multi-class discriminant analysis, and multivariate reduced-rank regression under a single Fisher-information penalised-deviance framework, recovering the optimal canonical rank automatically in one warm-started pass on both dense matrices and sparse `Matrix::dgCMatrix` inputs. Built for biostatisticians, community ecologists, evolutionary biologists, and multi-omics bioinformaticians, the package covers:

1. **Classical, partial, correlation, and distance-based RDA** — exact Gaussian covariance RDA, correlation RDA (`scale_Y = TRUE`), double-centred RDA (`row_intercept = TRUE, column_intercept = TRUE`), partial RDA conditioning out spatial, phylogenetic, or batch covariates `W`, Gower distance-based RDA (`grda_dbrda()` with Lingoes/Cailliez corrections), and matrix-free sparse `Matrix::dgCMatrix` computation up to hundreds of millions of cells.
2. **High-dimensional sparse and SVD-ridge GRDA ($q > n$)** — Kraft-coded entrywise $\ell_0$ support selection on predictors (`sparse = "predictors"`), responses (`sparse = "responses"`), or both (`sparse = "both"`), plus exact closed-form SVD-ridge regularisation (`ridge_c > 0`) for dense $q > n$ prediction.
3. **Exponential-family GLM-RRR and pseudocount-free compositional ordination** — Poisson, Bernoulli/binomial, negative-binomial NB2 (`grda_nb()`, with common or per-species overdispersion $\theta_j$ via `dispersion_mode = "column"`), Gamma, inverse-Gaussian, and quasi-likelihoods with known library-size `offset`s or jointly estimated `row_intercept = TRUE` (exact Baker Poisson–Multinomial and NB2 compositional GRDA with zero-sum `clr_loadings()` and out-of-sample `fitted_compositions()`), conditioning covariates `W`, and native missing responses (`NA`).
4. **Fisher linear and reduced-rank multinomial logistic discriminant analysis** — `grda_lda()` (matching `MASS::lda` exactly for $q < n$ while extending to $q > n$ SVD-ridge and $\ell_0$ biomarker panels) and `grda_multinom()` (exact reduced-rank multinomial softmax classification via Baker's Poisson–Multinomial equivalence).
5. **Nonnegative constrained factorisations, inference, and `ggplot2` ordination plotting** — nonnegative `C` and/or `V`, split-sample likelihood-ratio axis tests (`validate_axes()`), Freedman–Lane permutation tests (`permute_axes()`), and `ggplot2`-based biplots, triplots, and discriminant plots (`ordplot()`, `plot()`, `autoplot()`).

---

## One Objective, Five Families of Constrained Factorisations

Given a multivariate response matrix $Y \in (\mathbb{R} \cup \{\mathrm{NA}\})^{n \times p}$, explanatory predictors $X \in \mathbb{R}^{n \times q}$, optional conditioning covariates $W \in \mathbb{R}^{n \times r}$, known offset $O \in \mathbb{R}^{n \times p}$, and observation weights $w_{ij}$ ($w_{ij} = 0$ on missing `NA` cells), `bestrankGRDA()` models

$$\mu_{ij} = h(\eta_{ij}), \qquad \eta = O + \mathbf{1}_n \alpha^\top + \beta_{\mathrm{row}} \mathbf{1}_p^\top + W \Gamma^\top + (X C) V^\top,$$

where $\alpha \in \mathbb{R}^p$ (`column_intercept = TRUE`) and $\beta_{\mathrm{row}} \in \mathbb{R}^n$ (`row_intercept = TRUE`) absorb column and row baselines (on log-link count models, multiplicative column units and unknown sample sequencing depths respectively, while `dispersion_mode = "column"` handles feature-specific noise/overdispersion without rescaling counts). The canonical rank $k$ is selected automatically by minimising the scaled unit deviance plus axis-wise Fisher-information penalties:

$$Q_\bullet(\Theta) = \sum_{(i,j) \in \Omega} \frac{w_{ij}}{\phi_j}\, d\!\bigl(Y_{ij},\, h(\eta_{ij})\bigr) + \sum_{d=1}^{k} Q_{\bullet, d}, \qquad \bullet \in \{\mathrm{pred}, \mathrm{sup}\}.$$

| Constrained Model Family | Typical Domain Applications | Key `bestrankGRDA()` / Wrapper Arguments | Solver & Rank Calibration |
|---|---|---|---|
| **1. Dense & Sparse Gaussian / Partial / Correlation / db-RDA** | Community ordination with spatial PCNMs, evolutionary morphometrics (incl. Revell GLS phylo-RDA), Bray–Curtis db-RDA, large sparse scRNA-seq / OTU tables | `family = gaussian()`, `W`, `scale_Y = TRUE`, `grda_dbrda(D, X)`, dense or `dgCMatrix` `Y` / `X` | Matrix-free $O(\mathrm{nnz}(Y)\,q_{\mathrm{eff}})$ spectral path + exact Gavish–Donoho / Wishart threshold |
| **2. High-Dimensional Sparse & SVD-Ridge GRDA ($q > n$)** | Multi-omics integration (miRNA → mRNA, methylation → proteome), indicator-species selection | `sparse = "predictors" \| "responses" \| "both"`, or dense `ridge_c > 0` | OpenMP C++17 $O(np + nq)$ coordinate path + Kraft $\ell_0$ penalty, or exact SVD-ridge in $q_{\mathrm{eff}} \le n$ |
| **3. Exponential-Family GLM-RRR & Compositional Ordination** | Overdispersed abundances (`grda_nb()`), presence–absence (`binomial("logit")`), 16S/scRNA-seq counts (`offset` or `row_intercept = TRUE`), continuous compositions (`Gamma("log")`) | Any EDF / quasi `family` + link; `row_intercept = TRUE`, `dispersion_mode = "column"`, `W`, `offset`, `NA`, `clr_loadings()`, `fitted_compositions()` | OpenMP C++17 1-D Newton/Fisher scoring + exact 1-step Baker Poisson–Multinomial row profiling |
| **4. Fisher LDA & Reduced-Rank Multinomial Logistic DA** | Multi-class cancer genomics, morphometric species discrimination, clinical classification ($q < n$ and $q \gg n$) | `grda_lda(X, group, ...)` and `grda_multinom(X, group, ...)` with optional `W`, `ridge_c`, `sparse` | Exact optimal scoring (`MASS::lda` match) or Baker Poisson–Multinomial softmax |
| **5. Nonnegative Constrained Factorisation** | Additive environmental drivers, nonnegative species or gene-module responses | `nonnegative = TRUE \| c(nn_C, nn_V)` with any `family` and optional `sparse` | Projected 1-D OpenMP C++17 cyclic scoring |

---

## Selected Results Across Simulations, Ecology, and Multi-Omics Genomics

### 1. Exact Rank Calibration, Prediction Risk, and High-Dimensional $q > n$ Recovery

![Simulation calibration: exact rank recovery, held-out test MSE, and high-dimensional q > n sparse GRDA](man/figures/fig1_simulation_calibration.png)

- **Gaussian RDA SNR sweep ($n = 120, p = 50, q = 15, k = 3$)**: All `bestrankGRDA` criteria achieve **100% exact null control** (`0%` false positives at $s_0 = 0$). Across every positive signal strength, `ic = "prediction"` with optimal singular-value shrinkage (`predict(..., shrink = TRUE)`) delivers the **lowest held-out test MSE (`0.039–0.043`)**, outperforming `vegan::rda + anova` (`0.046–0.055`), `pls::plsr` 5-fold CV (`0.049–0.080`, which overfits to $\hat{k} = 4.6$ at $s_0 = 3$), and BIC (`0.042–0.161`). Finite-sample bidiagonal Wishart calibration (`ic = "support", null_draws = 199`) matches `vegan::rda + anova` in weak-SNR rank detection (**95%–100%** exact for $s_0 \ge 1.15$) while running **more than 100× faster** (`~2 ms` vs `251–381 ms`).
- **High-dimensional $q = 200 > n = 100$ sparse GRDA**: Recovering 12 active predictors out of 200 with $k = 3$ latent axes, `bestrankGRDA(..., sparse = "predictors")` achieves **100% exact rank**, held-out signal **$R^2 = 0.978\text{–}0.995$**, and predictor selection **$F_1 = 0.964\text{–}0.993$** in `0.14–0.16 s`, substantially outperforming oracle-rank `mixOmics::spls(ncomp = 3, keepX = c(4, 4, 4))` ($R^2 = 0.823\text{–}0.865$), dense `bestrankGRDA` ($R^2 = 0.442\text{–}0.473$), and `pls::plsr` ($R^2 = 0.370\text{–}0.400$).

### 2. Real Community Ecology & Soil Microbiome Applications

![Ecology and microbiome benchmarks: Oribatid mites Partial NB2 triplot, wood-decaying fungi binary ordination, and Arctic soil 16S microbiome](man/figures/fig2_ecology_microbiome.png)

- **Oribatid mites (`vegan::mite`, $70 \times 35$ counts)**: With species-specific NB2 overdispersion (`dispersion_mode = "column"`), `bestrankGRDA` automatically selects $k = 4$ in **`1.07 s`** (**11.7× faster** than `gllvm` AIC selection over ranks 1–4 at `12.54 s`) and delivers higher 5-fold CV held-out NB2 log-likelihood gain (**`+436`** vs **`+359`** for `gllvm`). Conditioning on four broad-scale spatial PCNM eigenvectors (`W = mite.pcnm[, 1:4]`) removes one spatially confounded axis ($k = 4 \to 3$) in **`0.88 s`**, cleanly isolating substrate water content, density, and microtopography gradients.
- **Wood-decaying fungi (`gllvm::fungi`, $1{,}666 \times 166$ binary = $276{,}556$ cells)**: `bestrankGRDA` Bernoulli-logit automatically recovers $k = 6$ canonical axes in **`20.8 s`** (**3.4× faster** than `gllvm(..., method = "EVA", optim.method = "L-BFGS-B", sd.errors = FALSE)` fitting a *single* fixed rank $k = 3$ in **`71.2 s`**), achieves **higher held-out ROC AUC (`0.8916` vs `0.8743`)** and **lower held-out log-loss (`0.1722` vs `0.1800` for `gllvm` and `0.1787` for Gaussian RDA)**, and confirms all 6 axes on the independent 20% test split via `validate_axes()` ($p < 10^{-53}$).
- **Arctic soil 16S microbiome (`gllvm::microbialdata`, $56 \times 985$ sparse `dgCMatrix` OTUs, `63.4%` zeros)**: Incorporating log library-size offsets and per-taxon $\theta_j$, `bestrankGRDA` recovers $k = 4$ canonical axes in **`6.58 s`** (5-fold CV $\log(1+y)$ $R^2 = 0.585$), separating Arctic soil regions along soil pH, phosphorus, and organic-matter gradients; enabling `sparse = "responses"` isolates **406 indicator OTUs** (pruning `58.8%` of taxa) in **`4.27 s`**.

### 3. Real Multi-Omics Genomics & Nine Exponential-Family Models

![Multi-omics genomics on TCGA breast cancer and 9-family exponential-family simulation grid](man/figures/fig3_genomics_and_edf.png)

- **TCGA breast cancer multi-omics (`mixOmics::breast.TCGA`, $n_{\mathrm{train}} = 150, n_{\mathrm{test}} = 70$, $q = 184$ miRNAs $> n$ predicting $p = 200$ mRNAs)**: On the independent 70-patient test cohort, `bestrankGRDA (sparse = "predictors", ridge_c = 0.5)` achieves the **highest held-out mRNA prediction $R^2$ (`0.2485`)** in `0.37 s` (beating both `mixOmics::spls` at `0.2384` and 10-component `pls::plsr` at `0.2389`), while `bestrankGRDA (sparse = "both")` achieves the **highest unsupervised tumour-subtype 5-NN accuracy (`90.0%` = 63/70 Basal/Her2/LumA patients)** in `0.36 s` without ever seeing subtype labels.
- **Rat liver toxicity transcriptomics (`mixOmics::liver.toxicity`, $64 \times 3{,}116$ genes $\leftarrow 10$ clinical chemistry markers)**: Correlation RDA (`scale_Y = TRUE`) runs in **`0.01 s`** (about 40× faster than `pls::plsr` at `0.43 s`), with optimal singular-value shrinkage lifting 5-fold CV gene-expression $R^2$ by `+46.2%` (`0.1533 → 0.2242`; `pls::plsr` with CV reaches `0.2496`).
- **Nine exponential-family models (162 matrices)**: Across Gaussian, Partial Gaussian, Correlation RDA, Poisson-log, NB2-log (common and per-species $\theta_j$), Binomial-logit, Bernoulli-logit, and Gamma-log, `bestrankGRDA` achieves **54/54 (`100%`) exact null recovery** and **107/108 (`99.1%`) exact signal rank recovery** (mean $R^2 = 0.963\text{–}0.998$).

### 4. Matrix-Free Sparse `dgCMatrix` Scaling (500M Cells) & Deterministic OpenMP Speedup

![Matrix-free sparse dgCMatrix scaling up to 500M cells and deterministic OpenMP speedup](man/figures/fig4_sparse_and_openmp_scaling.png)

- **Zero-densification sparse RDA**: On sparse `Matrix::dgCMatrix` matrices (`0.5%` nonzeros, $q = 15$ predictors, $r = 4$ conditioning covariates) up to **`50,000 × 10,000` (`500 million` cells, `30 MB` sparse vs `4,000 MB` dense)**, `bestrankGRDA` recovers the exact rank $k = 3$ in **`0.14 s`** (Partial Covariance RDA) and **`0.13 s`** (Partial Correlation RDA). At `2,000 × 1,000`, it is already **>100× faster** than dense `vegan::rda` (`<0.01 s` vs `1.22 s`).
- **Bit-for-bit deterministic OpenMP parallelism**: Compiled C++17 cyclic kernels preserve deterministic thread-independent summation across `ncores = 1, 2, 4, 8`, reaching **`4.90×`** speedup on Poisson-log GRDA (`21.42 s → 4.37 s`), **`4.80×`** on NB2-log GRDA (`17.49 s → 3.64 s`), and **`4.51×`** on Bernoulli-logit GRDA (`10.87 s → 2.41 s`) with identical exact rank $k = 3$.

### 5. Pseudocount-Free Compositional GRDA & High-Dimensional Discriminant Analysis

![Compositional GRDA benchmarks across overdispersed simulation and Arctic soil 16S microbiome](man/figures/fig5_coda_grda_benchmark.png)

- **Compositional microbiome simulation ($120 \times 200$, NB2 $\theta = 4$, 20× depth + dominant-taxon bloom)**: Setting `row_intercept = TRUE, column_intercept = TRUE` with `grda_nb()` achieves **100% exact rank recovery** ($k = 2$, latent CLR $R^2 = 0.9964$) and the lowest held-out compositional error (**Bray–Curtis `0.0301`, JSD `0.00080`**), nearly halving the JSD of fixed $\log N_i$ offset NB2 (`0.00146`, only `40%` exact rank under taxon blooms) and clearly outperforming CLR-RDA (`0.00126–0.00205`), ILR-RDA (`0.00103`), and CAC-RDA (`0.02904`).
- **Arctic soil 16S microbiome (`gllvm::microbialdata`, $56 \times 985$ OTUs, 63.4% zeros)**: Compositional NB2 GRDA (`row_intercept = TRUE, column_intercept = TRUE`, `dispersion_mode = "column"`) cuts 5-fold CV Jensen–Shannon divergence by **14.1%** over CLR-RDA (`0.1267` vs `0.1475`) in `9.06 s`, while `sparse = "responses"` isolates **406 indicator OTUs** in `5.70 s`. On continuous closed sediment proportions (`compositions::ArcticLake`), scale-invariant `Gamma("log")` Compositional GRDA achieves simplex $R^2 = 0.8005$ (vs `0.7945` for ILR-RDA).
- **High-dimensional multi-class discriminant analysis (`grda_lda()` & `grda_multinom()`)**: On SRBCT paediatric tumours ($63 \times 2{,}308$ genes, 4 classes), `grda_lda(ridge_c = 1.0)` achieves **`98.2%`** 5-fold CV accuracy (`k = 3.0`, **`0.03 s`**) and `grda_multinom(ridge_c = 1.0)` achieves **`96.8%`** (`0.274` log-loss, **`0.14 s`**), beating `mixOmics::splsda` (`93.0%`) and PCA-LDA (`94.9%`). On TCGA breast cancer mRNA ($150/70 \times 200$), `grda_lda(ridge_c = 1.0)` hits **`98.6%`** (`69/70` patients) in **`0.01 s`**, beating both `glmnet` (`95.7%`) and `mixOmics::splsda` (`95.7%`). See the [CoDA & Ordination Guide](https://tomwenseleers.github.io/bestrankGRDA/articles/compositional-and-discriminant.html) for the full PC-ORD / `ggord` ordination coverage map and `ordplot()` gallery.

![SRBCT paediatric tumours Reduced-Rank Multinomial Logistic DA via ordplot](man/figures/ordplot_srbct_multinom.png)

---

## Information Criteria

| Criterion (`ic = ...`) | Target Risk | Theoretical Guarantee | Recommended Use |
|---|---|---|---|
| `"prediction"` (default) | Mean-matrix Bregman / Frobenius prediction error | Exact **Gavish–Donoho** / **Bunea–She–Wegkamp** equivalence in Gaussian RDA; Mallows $C_p$ limit $2(a_c + a_v + C)$ at high SNR | Best held-out prediction (pair with `predict(..., shrink = TRUE)` on Gaussian RDA) |
| `"support"` | Axis detection & sparse support recovery | Finite-sample $\mathbb{P}(\hat{k} > 0 \mid \text{null}) \le \alpha$ via projected Marchenko–Pastur bound or OpenMP bidiagonal Wishart calibration (`null_draws = 199`) | High weak-SNR detection power matching permutation tests at >100× the speed |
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

# 3. Pseudocount-free compositional NB2 GRDA + ggplot2 triplot
data(microbialdata, package = "gllvm")
Y_otu <- as.matrix(microbialdata$Y)[, colSums(microbialdata$Y > 0) >= 5]
X_soil <- model.matrix(~ pH + SOM + Phosp + Soiltype + Region - 1, data = microbialdata$X)
fit_coda <- bestrankGRDA(Y_otu, X_soil, family = grda_nb(),
                         column_intercept = TRUE, row_intercept = TRUE,
                         dispersion_mode = "column")
ordplot(fit_coda, X = X_soil[, c("pH", "SOM", "Phosp")],
        groups = microbialdata$X$Region, ellipses = TRUE)

# 4. High-dimensional 4-class Multinomial Logistic DA (q = 2,308 >> n = 63)
data(srbct, package = "mixOmics")
fit_da <- grda_multinom(srbct$gene, srbct$class, ridge_c = 1.0)
ordplot(fit_da, X = srbct$gene, top_predictors = 8)

# 5. Matrix-free sparse Correlation RDA on a Matrix::dgCMatrix response table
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

> Wenseleers, T. (2026). *bestrankGRDA: Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery*. R package version 0.2.0. https://tomwenseleers.github.io/bestrankGRDA/

The companion manuscript targeting *Biometrics* (including full LaTeX source and compiled PDF) is available in [`bestrankGRDA-paper/`](https://github.com/tomwenseleers/bestrankGRDA/tree/main/bestrankGRDA-paper).

---

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon was used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors’ own, and the authors take full responsibility for the work presented here.
