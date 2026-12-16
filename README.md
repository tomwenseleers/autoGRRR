# bestrankGRDA

**Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery**

[Documentation Website](https://tomwenseleers.github.io/bestrankGRDA/) · [Examples](https://tomwenseleers.github.io/bestrankGRDA/articles/examples.html) · [CoDA & Ordination](https://tomwenseleers.github.io/bestrankGRDA/articles/compositional-and-discriminant.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGRDA/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGRDA/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGRDA/reference/index.html) · [Paper (LaTeX & PDF)](bestrankGRDA-paper/)

---

`bestrankGRDA` unifies classical and generalised constrained ordination, pseudocount-free compositional regression, multi-class discriminant analysis, and multivariate reduced-rank regression under a single Fisher-information penalised-deviance framework, recovering the optimal canonical rank automatically in one warm-started pass on both dense matrices and sparse `Matrix::dgCMatrix` inputs. Built for biostatisticians, community ecologists, evolutionary biologists, and multi-omics bioinformaticians, the package covers:

1. **Classical, partial, correlation, and distance-based RDA** — exact Gaussian covariance RDA, correlation RDA (`scale_Y = TRUE`), double-centred RDA (`row_intercept = TRUE, column_intercept = TRUE`), partial RDA conditioning out spatial, phylogenetic, or batch covariates `W`, Gower distance-based RDA (`grda_dbrda()` with Lingoes/Cailliez corrections), and matrix-free sparse `Matrix::dgCMatrix` computation up to hundreds of millions of cells.
2. **High-dimensional sparse and SVD-ridge GRDA ($q > n$)** — Kraft-coded entrywise $\ell_0$ support selection on predictors (`sparse = "predictors"`), responses (`sparse = "responses"`), or both (`sparse = "both"`), plus exact SVD-ridge regularisation (`ridge_c > 0`) for dense $q > n$ prediction.
3. **Exponential-family GLM-RRR and pseudocount-free compositional ordination** — Poisson, Bernoulli/binomial, negative-binomial NB2 (`grda_nb()`, with common or per-species overdispersion $\theta_j$ via `dispersion_mode = "column"`), Gamma, inverse-Gaussian, and quasi-likelihoods with known library-size `offset`s or jointly estimated `row_intercept = TRUE` (exact Baker Poisson–Multinomial and NB2 compositional GRDA with `clr_loadings()` and `fitted_compositions()`), conditioning covariates `W`, and native missing responses (`NA`).
4. **Fisher linear and reduced-rank multinomial logistic discriminant analysis** — `grda_lda()` (exact `MASS::lda` equivalence for $q < n$, plus $q > n$ SVD-ridge and $\ell_0$ biomarker panels) and `grda_multinom()` (exact reduced-rank multinomial softmax via Baker's Poisson–Multinomial equivalence).
5. **Nonnegative constrained factorisations, inference, and `ggplot2` ordination plotting** — nonnegative `C` and/or `V`, split-sample likelihood-ratio axis tests (`validate_axes()`), Freedman–Lane permutation tests (`permute_axes()`), and `ggplot2`-based biplots, triplots, and discriminant plots (`ordplot()`, `plot()`, `autoplot()`).

---

## Repository Structure

| Path | Contents |
|---|---|
| [`bestrankGRDA/`](bestrankGRDA/) | Installable R/C++17 OpenMP package (`src/`, `R/`, `man/`, `tests/`, `vignettes/`) |
| [`bestrankGRDA-paper/`](bestrankGRDA-paper/) | *Biometrics* manuscript (`bestrankGRDA.pdf`, self-contained LaTeX `source/`, and `bestrankGRDA-LaTeX.zip`) |
| [`benchmarks/`](benchmarks/) | Reproducible simulation, ecology, microbiome, multi-omics genomics, and scaling benchmarks + figure generation |
| [`docs/`](docs/) | Pre-built `pkgdown` documentation website served on GitHub Pages |

---

## Selected Results Across Simulations, Ecology, and Multi-Omics Genomics

### 1. Exact Rank Calibration, Prediction Risk, and High-Dimensional $q > n$ Recovery

![Simulation calibration: exact rank recovery, held-out test MSE, and high-dimensional q > n sparse GRDA](bestrankGRDA/man/figures/fig1_simulation_calibration.png)

- **Gaussian RDA SNR sweep ($n = 120, p = 50, q = 15, k = 3$)**: All `bestrankGRDA` criteria achieve **100% exact null control** (`0%` false positives at $s_0 = 0$). Across every positive signal strength, `ic = "prediction"` with optimal singular-value shrinkage (`predict(..., shrink = TRUE)`) delivers the **lowest held-out test MSE (`0.039–0.043`)**, outperforming `vegan::rda + anova` (`0.046–0.055`), `pls::plsr` 5-fold CV (`0.049–0.080`), and BIC (`0.042–0.161`). Finite-sample bidiagonal Wishart calibration (`ic = "support", null_draws = 199`) matches `vegan::rda + anova` in weak-SNR rank detection (**95%–100%** exact for $s_0 \ge 1.15$) while running **more than 100× faster** (`~2 ms` vs `251–381 ms`).
- **High-dimensional $q = 200 > n = 100$ sparse GRDA**: Recovering 12 active predictors out of 200 with $k = 3$ latent axes, `bestrankGRDA(..., sparse = "predictors")` achieves **100% exact rank**, held-out signal **$R^2 = 0.978\text{–}0.995$**, and predictor selection **$F_1 = 0.964\text{–}0.993$** in `0.14–0.16 s`, outperforming oracle-rank `mixOmics::spls` ($R^2 = 0.823\text{–}0.865$), dense `bestrankGRDA` ($R^2 = 0.442\text{–}0.473$), and `pls::plsr` ($R^2 = 0.370\text{–}0.400$).

### 2. Real Community Ecology & Soil Microbiome Applications

![Ecology and microbiome benchmarks: Oribatid mites Partial NB2 triplot, wood-decaying fungi binary ordination, and Arctic soil 16S microbiome](bestrankGRDA/man/figures/fig2_ecology_microbiome.png)

- **Oribatid mites (`vegan::mite`, $70 \times 35$ counts)**: With per-species NB2 overdispersion (`dispersion_mode = "column"`), `bestrankGRDA` automatically selects $k = 4$ in **`1.07 s`** (**11.7× faster** than `gllvm` AIC selection over ranks 1–4 at `12.54 s`) and delivers higher 5-fold CV held-out NB2 log-likelihood gain (**`+436`** vs **`+359`** for `gllvm`). Conditioning on four spatial PCNM eigenvectors (`W = mite.pcnm[, 1:4]`) removes one spatially confounded axis ($k = 4 \to 3$) in **`0.88 s`**.
- **Wood-decaying fungi (`gllvm::fungi`, $1{,}666 \times 166$ binary = $276{,}556$ cells)**: `bestrankGRDA` Bernoulli-logit automatically recovers $k = 6$ canonical axes in **`20.8 s`** (**3.4× faster** than `gllvm` fitting a single fixed rank $k = 3$ in **`71.2 s`**), achieves **higher held-out ROC AUC (`0.8916` vs `0.8743`)** and **lower held-out log-loss (`0.1722` vs `0.1800`)**, and confirms all 6 axes on the independent test split via `validate_axes()` ($p < 10^{-53}$).
- **Arctic soil 16S microbiome (`gllvm::microbialdata`, $56 \times 985$ sparse `dgCMatrix` OTUs, `63.4%` zeros)**: Incorporating log library-size offsets and per-taxon $\theta_j$, `bestrankGRDA` recovers $k = 4$ canonical axes in **`6.58 s`** (5-fold CV $\log(1+y)$ $R^2 = 0.585$); enabling `sparse = "responses"` isolates **406 indicator OTUs** (`58.8%` pruned) in **`4.27 s`**.

### 3. Real Multi-Omics Genomics & Nine Exponential-Family Models

![Multi-omics genomics on TCGA breast cancer and 9-family exponential-family simulation grid](bestrankGRDA/man/figures/fig3_genomics_and_edf.png)

- **TCGA breast cancer multi-omics (`mixOmics::breast.TCGA`, $n_{\mathrm{train}} = 150, n_{\mathrm{test}} = 70$, $q = 184$ miRNAs $> n \to p = 200$ mRNAs)**: `bestrankGRDA (sparse = "predictors", ridge_c = 0.5)` achieves the **highest held-out mRNA prediction $R^2$ (`0.2485`)** in `0.37 s` (beating `mixOmics::spls` at `0.2384` and `pls::plsr` at `0.2389`), while `bestrankGRDA (sparse = "both")` achieves the **highest unsupervised subtype 5-NN accuracy (`90.0%` = 63/70 Basal/Her2/LumA patients)** in `0.36 s`.
- **Rat liver toxicity (`mixOmics::liver.toxicity`, $64 \times 3{,}116$ genes $\leftarrow 10$ clinical markers)**: Correlation RDA runs in **`0.01 s`** (~40× faster than `pls::plsr` at `0.43 s`), with singular-value shrinkage lifting 5-fold CV gene $R^2$ by `+46.2%` (`0.1533 → 0.2242`; `pls::plsr` with CV reaches `0.2496`).
- **Nine exponential-family models (162 matrices)**: **54/54 (`100%`) exact nulls** and **107/108 (`99.1%`) exact signal ranks** (mean $R^2 = 0.963\text{–}0.998$).

### 4. Matrix-Free Sparse `dgCMatrix` Scaling (500M Cells) & Deterministic OpenMP Speedup

![Matrix-free sparse dgCMatrix scaling up to 500M cells and deterministic OpenMP speedup](bestrankGRDA/man/figures/fig4_sparse_and_openmp_scaling.png)

- **Zero-densification sparse RDA**: Up to **`50,000 × 10,000` (`500M` cells, `30 MB` sparse vs `4,000 MB` dense)**, `bestrankGRDA` recovers exact $k = 3$ in **`0.14 s`** (Partial Covariance RDA) and **`0.13 s`** (Partial Correlation RDA) — already **>100× faster** than dense `vegan::rda` at `2,000 × 1,000` (`<0.01 s` vs `1.22 s`).
- **Bit-for-bit deterministic OpenMP parallelism**: **`4.90×`** speedup on Poisson-log GRDA (`21.42 s → 4.37 s`), **`4.80×`** on NB2-log GRDA (`17.49 s → 3.64 s`), and **`4.51×`** on Bernoulli-logit GRDA (`10.87 s → 2.41 s`) across `1–8` threads with identical rank $k = 3$.

### 5. Pseudocount-Free Compositional GRDA & High-Dimensional Discriminant Analysis

![Compositional GRDA benchmarks across overdispersed simulation and Arctic soil 16S microbiome](bestrankGRDA/man/figures/fig5_coda_grda_benchmark.png)

- **Compositional microbiome simulation ($120 \times 200$, NB2 $\theta = 4$, 20× depth + bloom)**: `grda_nb()` with `row_intercept = TRUE, column_intercept = TRUE` recovers **100% exact rank** ($k = 2$, CLR $R^2 = 0.9964$) with the lowest held-out compositional error (**Bray–Curtis `0.0301`, JSD `0.00080`**), nearly halving fixed-offset NB2 JSD (`0.00146`, only `40%` exact rank under blooms) and beating CLR-RDA (`0.00126–0.00205`), ILR-RDA (`0.00103`), and CAC-RDA (`0.02904`).
- **Arctic soil 16S (`gllvm::microbialdata`, $56 \times 985$ OTUs)**: Compositional NB2 GRDA cuts 5-fold CV JSD by **14.1%** over CLR-RDA (`0.1267` vs `0.1475`) in `9.06 s`; `sparse = "responses"` isolates **406 indicator OTUs** in `5.70 s`. On `compositions::ArcticLake`, `Gamma("log")` Compositional GRDA reaches simplex $R^2 = 0.8005$ (vs `0.7945` for ILR-RDA).
- **Multi-class discriminant analysis (`grda_lda()` & `grda_multinom()`)**: On SRBCT ($63 \times 2{,}308$, 4 classes), `grda_lda(ridge_c = 1.0)` reaches **`98.2%`** 5-fold CV accuracy (`k = 3.0`, **`0.03 s`**) and `grda_multinom(ridge_c = 1.0)` reaches **`96.8%`** (`0.274` log-loss, **`0.14 s`**), beating `mixOmics::splsda` (`93.0%`) and PCA-LDA (`94.9%`). On TCGA breast cancer mRNA ($150/70 \times 200$), `grda_lda(ridge_c = 1.0)` reaches **`98.6%`** (`69/70` patients) in **`0.01 s`**.

![SRBCT paediatric tumours Reduced-Rank Multinomial Logistic DA via ordplot](bestrankGRDA/man/figures/ordplot_srbct_multinom.png)

---

## Installation

```r
install.packages(c("remotes", "Matrix", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGRDA", subdir = "bestrankGRDA")
```

---

## Citation

```r
citation("bestrankGRDA")
```

> Wenseleers, T. (2026). *bestrankGRDA: Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery*. R package version 0.2.0. https://tomwenseleers.github.io/bestrankGRDA/

---

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon was used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors’ own, and the authors take full responsibility for the work presented here.
