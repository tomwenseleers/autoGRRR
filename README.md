# bestrankGRDA

**Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery**

[Documentation Website](https://tomwenseleers.github.io/bestrankGRDA/) · [Examples](https://tomwenseleers.github.io/bestrankGRDA/articles/examples.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGRDA/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGRDA/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGRDA/reference/index.html) · [Paper (LaTeX & PDF)](bestrankGRDA-paper/)

---

`bestrankGRDA` unifies classical and generalised constrained ordination and multivariate reduced-rank regression under a single Fisher-information penalised-deviance framework, recovering the optimal canonical rank automatically in one warm-started pass on both dense matrices and sparse `Matrix::dgCMatrix` inputs. Built for biostatisticians, community ecologists, evolutionary biologists, and multi-omics bioinformaticians, the same `bestrankGRDA()` (or alias `glm_rrr()`) call covers:

1. **Classical, partial, and correlation redundancy analysis (RDA)** — exact Gaussian covariance RDA, correlation RDA (`scale_Y = TRUE`), and partial RDA conditioning out spatial, phylogenetic, or batch nuisance covariates `W`, including matrix-free sparse `Matrix::dgCMatrix` computation with zero densification up to hundreds of millions of cells.
2. **High-dimensional sparse RDA and supervised biclustering ($q > n$)** — Kraft-coded entrywise $\ell_0$ support selection on predictors (`sparse = "predictors"`), responses (`sparse = "responses"`), or both (`sparse = "both"`), with scale-invariant ridge stabilisation (`ridge_c`) for collinear omics blocks.
3. **Generalised exponential-family GLM reduced-rank regression (GLM-RRR) and constrained ordination** — Poisson, Bernoulli/binomial presence-absence, negative-binomial NB2 (`grda_nb()`, with common or per-species overdispersion $\theta_j$), Gamma, inverse-Gaussian, and quasi-likelihoods with known offsets (such as library size or sampling effort), conditioning covariates `W`, and native missing response entries (`NA`).
4. **Nonnegative constrained factorisations** — nonnegative canonical predictor weights and/or response loadings (`nonnegative = TRUE` or `"predictors"` / `"responses"`) across any exponential dispersion family and smooth link.
5. **Independent axis confirmation and permutation inference** — split-sample likelihood-ratio axis tests (`validate_axes()`) and Freedman–Lane partial permutation tests (`permute_axes()`), both operating matrix-free on sparse `dgCMatrix` inputs.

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

- **Gaussian RDA SNR sweep ($n = 120, p = 50, q = 15, k = 3$)**: All `bestrankGRDA` criteria achieve **100% exact null control** (`0%` false positives at $s_0 = 0$). Across every positive signal strength, `ic = "prediction"` with optimal singular-value shrinkage (`predict(..., shrink = TRUE)`) delivers the **lowest held-out test MSE (`0.039–0.043`)**, outperforming `vegan::rda + anova` (`0.046–0.055`), `pls::plsr` 5-fold CV (`0.049–0.080`), and BIC (`0.042–0.161`). Finite-sample bidiagonal Wishart calibration (`ic = "support", null_draws = 199`) matches `vegan::rda + anova` in weak-SNR rank detection (**95%–100%** exact for $s_0 \ge 1.15$) while running **~150× faster** (`2–3 ms` vs `363–458 ms`).
- **High-dimensional $q = 200 > n = 100$ sparse GRDA**: Recovering 12 active predictors out of 200 with $k = 3$ latent axes, `bestrankGRDA(..., sparse = "predictors")` achieves **100% exact rank**, held-out signal **$R^2 = 0.978\text{–}0.995$**, and predictor selection **$F_1 = 0.964\text{–}0.993$** in `0.20 s`, outperforming oracle-rank `mixOmics::spls` ($R^2 = 0.823\text{–}0.865$), dense `bestrankGRDA` ($R^2 = 0.442\text{–}0.473$), and `pls::plsr` ($R^2 = 0.370\text{–}0.400$).

### 2. Real Community Ecology & Soil Microbiome Applications

![Ecology and microbiome benchmarks: Oribatid mites Partial NB2 triplot, wood-decaying fungi binary ordination, and Arctic soil 16S microbiome](bestrankGRDA/man/figures/fig2_ecology_microbiome.png)

- **Oribatid mites (`vegan::mite`, $70 \times 35$ counts)**: With per-species NB2 overdispersion (`dispersion_mode = "column"`), `bestrankGRDA` automatically selects $k = 4$ in **`1.12 s`** (**11.0× faster** than `gllvm` AIC selection over ranks 1–4 at `12.31 s`) and delivers higher 5-fold CV held-out NB2 log-likelihood gain (**`+436`** vs **`+359`** for `gllvm`). Conditioning on four spatial PCNM eigenvectors (`W = mite.pcnm[, 1:4]`) removes one spatially confounded axis ($k = 4 \to 3$) in **`0.86 s`**.
- **Wood-decaying fungi (`gllvm::fungi`, $1{,}666 \times 166$ binary = $276{,}556$ cells)**: `bestrankGRDA` Bernoulli-logit automatically recovers $k = 6$ canonical axes in **`28.1 s`** (**2.4× faster** than `gllvm` fitting a single fixed rank $k = 3$ in **`68.3 s`**), achieves **higher held-out ROC AUC (`0.8916` vs `0.8743`)** and **lower held-out log-loss (`0.1722` vs `0.1800`)**, and confirms all 6 axes on the independent test split via `validate_axes()` ($p < 10^{-53}$).
- **Arctic soil 16S microbiome (`gllvm::microbialdata`, $56 \times 985$ sparse `dgCMatrix` OTUs, `63.4%` zeros)**: Incorporating log library-size offsets and per-taxon $\theta_j$, `bestrankGRDA` recovers $k = 4$ canonical axes in **`7.60 s`** (5-fold CV $\log(1+y)$ $R^2 = 0.585$); enabling `sparse = "responses"` isolates **406 indicator OTUs** (`58.8%` pruned) in **`4.97 s`**.

### 3. Real Multi-Omics Genomics & Nine Exponential-Family Models

![Multi-omics genomics on TCGA breast cancer and 9-family exponential-family simulation grid](bestrankGRDA/man/figures/fig3_genomics_and_edf.png)

- **TCGA breast cancer multi-omics (`mixOmics::breast.TCGA`, $n_{\mathrm{train}} = 150, n_{\mathrm{test}} = 70$, $q = 184$ miRNAs $> n \to p = 200$ mRNAs)**: `bestrankGRDA (sparse = "predictors", ridge_c = 0.5)` achieves the **highest held-out mRNA prediction $R^2$ (`0.2485`)** in `0.41 s` (beating `mixOmics::spls` at `0.2384` and `pls::plsr` at `0.2389`), while `bestrankGRDA (sparse = "both")` achieves the **highest unsupervised subtype 5-NN accuracy (`90.0%` = 63/70 Basal/Her2/LumA patients)** in `0.38 s`.
- **Rat liver toxicity (`mixOmics::liver.toxicity`, $64 \times 3{,}116$ genes $\leftarrow 10$ clinical markers)**: Correlation RDA runs in **`0.01 s`** (>30× faster than `pls::plsr`), with singular-value shrinkage lifting 5-fold CV gene $R^2$ by `+33.8%` (`0.1543 → 0.2064`).
- **Nine exponential-family models (162 matrices)**: **54/54 (`100%`) exact nulls** and **107/108 (`99.1%`) exact signal ranks** (mean $R^2 = 0.963\text{–}0.998$).

### 4. Matrix-Free Sparse `dgCMatrix` Scaling (500M Cells) & Deterministic OpenMP Speedup

![Matrix-free sparse dgCMatrix scaling up to 500M cells and deterministic OpenMP speedup](bestrankGRDA/man/figures/fig4_sparse_and_openmp_scaling.png)

- **Zero-densification sparse RDA**: Up to **`50,000 × 10,000` (`500M` cells, `30 MB` sparse vs `4,000 MB` dense)**, `bestrankGRDA` recovers exact $k = 3$ in **`1.04 s`** (Partial Covariance RDA) and **`1.31 s`** (Partial Correlation RDA) — already **>100× faster** than dense `vegan::rda` at `2,000 × 1,000` (`0.01 s` vs `1.49 s`).
- **Bit-for-bit deterministic OpenMP parallelism**: **`4.29×`** speedup on NB2-log GRDA (`22.39 s → 5.22 s`), **`4.11×`** on Poisson-log GRDA (`24.34 s → 5.92 s`), and **`4.05×`** on Bernoulli-logit GRDA (`10.32 s → 2.55 s`) across `1–8` threads with identical rank $k = 3$.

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

> Wenseleers, T. (2026). *bestrankGRDA: Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery*. R package version 0.1.0. https://tomwenseleers.github.io/bestrankGRDA/

---

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon was used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors’ own, and the authors take full responsibility for the work presented here.
