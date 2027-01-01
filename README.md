# autoGRRR

**One unified exponential-family reduced-rank regression and constrained ordination framework — classical/partial/db-RDA, $q > n$ sparse & SVD-ridge multi-omics, zero-pseudocount microbiome CoDA, high-dimensional discriminant analysis, phylogenetic GLS RRR, and native missing-response completion**

[Examples](https://tomwenseleers.github.io/autoGRRR/articles/examples.html) · [CoDA & Ordination](https://tomwenseleers.github.io/autoGRRR/articles/compositional-and-discriminant.html) · [Theory](https://tomwenseleers.github.io/autoGRRR/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/autoGRRR/articles/benchmarks.html) · [Inference](https://tomwenseleers.github.io/autoGRRR/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGRRR/reference/index.html) · [Preliminary Draft (PDF)](https://github.com/tomwenseleers/autoGRRR/blob/main/autoGRRR-paper/autoGRRR.pdf)

---

## Why `autoGRRR`? One Statistical Engine Across `vegan`, `gllvm`, `mixOmics`, `pls`, and `MASS`

Predicting a correlated response table $Y$ from covariates $X$ through a low-rank bottleneck $F = XC$ goes by different names across fields—*redundancy analysis* (RDA) in ecology, *partial least squares* (PLS / sPLS) in multi-omics, *reduced-rank regression* (RRR) in statistics, and *canonical variate / linear discriminant analysis* in classification. `autoGRRR::grrr()` (and its identical aliases `grda()` and `glm_rrr()`) unifies **all of them** under one exponential-family bottleneck, one projected-Wishart / Fisher-calibrated objective, and a matrix-free spectral + OpenMP C++17 cyclic solver that selects the optimal canonical rank in a **single pass**:

| Supervised Family | Legacy Packages Replaced / Unified | One-Line `autoGRRR` Call | Scientific Domains |
|---|---|---|---|
| **1. Classical, Partial, Corr. & db-RDA** | `vegan::rda`, `vegan::capscale` (>150× faster, zero permutations needed for rank) | `grrr(Y, X, W = W, scale_Y = TRUE)` / `grda_dbrda(D, X, W)` | Community ecology, 500M-cell sparse transcriptomics, trait evolution |
| **2. $q > n$ Sparse & SVD-Ridge RRR** | `mixOmics::spls`, `pls::plsr` (Kraft $\ell_0$ support + SVD-ridge without CV grids) | `grrr(Y, X, sparse = "predictors", ridge_c = 0.5)` | Multi-omics cross-assay prediction (miRNA/genes → mRNA/proteins/lipids) |
| **3. 9-Family GLM-RRR (Common / Per-Species $\theta_j$)** | `gllvm` constrained ordination (11× faster on `mite`, 3.6× faster on `fungi`) | `grrr(Y, X, W = W, family = grda_nb(), dispersion_mode = "column")` | Species counts, presence–absence surveys, non-Gaussian responses |
| **4. Zero-Pseudocount Compositional CoDA** | CLR/ILR/CAC-RDA (exact Baker multinomial & NB2 CoDA with zero pseudocounts) | `grrr(Y, X, family = grda_nb(), row_intercept = TRUE)` | 16S/shotgun soil & gut microbiomes, continuous sediment fractions |
| **5. High-Dim. Discriminant Analysis** | `MASS::lda`, `mixOmics::splsda`, `glmnet` (matches `MASS::lda` for $q<n$; scales to $q \gg n$) | `grda_lda(X, class, ridge_c = 0.5)` / `grda_multinom(X, class, sparse = "predictors")` | Multi-class cancer subtype classification (SRBCT, TCGA), biomarker panels |
| **6. Phylogenetic GLS RRR & Missing Responses** | Complete-case ad-hoc imputation + Revell phylogenetic GLS | `grrr(Y_with_NA, X, scale_Y = TRUE)` / Cholesky-whitened `(Y, X, 1)` | Naturally incomplete comparative life histories (`ape::carnivora`), missing omics |
| **7. Harmonised Extended Families & Thinning** | ZIP/ZINB (`grda_zinb()`), overdispersed DM (`grda_dm()`), Student-$t$ (`grda_student_t()`), single-matrix `confirm_thinning()` | `grrr(Y, X, family = grda_zinb())` / `grda_dm()` | scRNA-seq dropout, overdispersed microbiomes, outlier-robust RRR |

---

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  c("autoGRRR", "RSpectra"),
  repos = c("https://tomwenseleers.github.io/autoGRRR",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoGRRR)
```

**autoGRRR 0.3.0** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoGRRR/bin/windows/contrib/4.5/autoGRRR_0.3.0.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoGRRR/bin/windows/contrib/4.6/autoGRRR_0.3.0.zip) · [Source](https://tomwenseleers.github.io/autoGRRR/src/contrib/autoGRRR_0.3.0.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGRRR", subdir = "autoGRRR")
```

---

## Showcase 1: Zero-Pseudocount Compositional Microbiome & Ecological Ordination

Fitting NB2 Compositional GRDA (`row_intercept = TRUE, column_intercept = TRUE`) models sequencing-depth differences exactly on the log scale without arbitrary pseudocounts, and renders clean biplots/triplots directly with `ordplot()`.

* **Arctic soil 16S microbiome (56 tundra plots × 985 OTUs, 63.4% zeros):** NB2 Compositional GRDA substantially outperforms pseudocount CLR-RDA (`CV JSD = 0.1250 / 0.1226` vs. `0.1447`; Bray–Curtis `0.357` vs. `0.384`), while continuous Gamma-log Compositional GRDA beats ILR-RDA on `ArcticLake` sediments (`simplex R² = 0.8005` vs. `0.7945`).
* **Oribatid mites (`vegan::mite`, 70 × 35) & wood-inhabiting fungi (`gllvm::fungi`, 1,666 × 159 across 53 forest reserves):** Per-species NB2 GRDA runs **11× faster** than `gllvm` AIC grids (`1.45 s` vs. `15.89 s`) with higher CV log-likelihood (`+435.4` vs. `+349.2`); Bernoulli-logit GRDA improves log-loss in **every reserve fold** (`0.1944` vs. `0.2087`), lifting within-species AUC from `0.500` to **0.706** (pooled AUC **0.850**; random split AUC **0.889** in `22.5 s`, 3.6× faster than `gllvm`).

![Zero-Pseudocount NB2 Compositional GRDA Triplot of the Arctic Soil 16S Microbiome](autoGRRR/man/figures/ordplot_arctic_coda.png)

```r
library(autoGRRR)

# Pseudocount-free NB2 compositional constrained ordination + ggplot2 triplot
fit_mic <- grrr(otu_counts, X_soil, family = grda_nb(),
                row_intercept = TRUE, column_intercept = TRUE)
ordplot(fit_mic, groups = site, ellipses = TRUE,
        predictors = TRUE, loadings = FALSE)

# Extract zero-sum CLR species loadings and predicted simplex compositions
clr_loadings(fit_mic)
fitted_compositions(fit_mic, newdata = X_new)
```

---

## Showcase 2: High-Dimensional ($q \gg n$) Cancer Discriminant Ordination

Encoding $J$ classes as an indicator matrix turns `grrr()` into exact reduced-rank Fisher LDA (`grda_lda()`) and Baker multinomial logistic discriminant analysis (`grda_multinom()`), scaling effortlessly to $q = 2{,}308 \gg n = 63$ via SVD-ridge smoothing or Kraft $\ell_0$ biomarker selection:

* **SRBCT paediatric tumours (63 tumours × 2,308 genes, 4 classes):** SVD-ridge `grda_lda()` automatically selects exact canonical rank $\widehat k = 3$ and reaches **98.2% 5-fold CV accuracy in 0.03 s** (beating `mixOmics::splsda` `93.0%` and PCA-10 + `MASS::lda` `94.9%`).
* **TCGA breast-cancer mRNA subtypes (150/70 × 200 genes, 3 subtypes):** SVD-ridge `grda_lda()` achieves **98.6% test accuracy in 0.02 s** (beating 5-fold CV `glmnet` `95.7%` and `splsda` `95.7%`), while sparse $\ell_0$ `grda_multinom()` extracts a compact **6-gene panel** retaining `84.3%` accuracy!

![Canonical Discriminant Ordination of Four Paediatric Tumour Classes in SRBCT](autoGRRR/man/figures/ordplot_srbct_multinom.png)

```r
# High-dimensional reduced-rank LDA & sparse multinomial discriminant analysis
fit_lda  <- grda_lda(X_genes, tumour_class, ridge_c = 0.5)
fit_mlog <- grda_multinom(X_genes, tumour_class, ridge_c = 0.5)
ordplot(fit_mlog, groups = tumour_class, ellipses = TRUE, centroids = TRUE)
```

---

## Showcase 3: Multi-Omics Cross-Assay Completion & Evolutionary Comparative Biology

Leave missing entries in $Y$ natively as `NA` across **all 9 exponential families AND `scale_Y = TRUE` Correlation RDA**:

* **0–60% NA multi-family response completion:** **160/160 signal fits (100% exact rank)** and **20/20 null fits** across Gaussian RDA, Correlation RDA (`scale_Y = TRUE`), Poisson-log, NB2-log (auto $\theta$), and Binomial-logit up to 60% missingness ($R^2 \in [0.953, 0.988]$).
* **TCGA 3-omics & `nutrimouse` cross-assay prediction:** SVD-ridge GRRR predicts 142 RPPA proteins from 384 miRNAs+mRNAs at test $R^2 = \mathbf{0.295}$ complete and **$0.230$ with 25% missing training proteomics** (vs. `0.050` mean); on `nutrimouse`, Sparse-$X$ GRRR selects just `33.8/125` hepatic genes/diet predictors and reaches $R^2 = \mathbf{0.937}$ (`0.906` at 25% NA).
* **Evolutionary comparative biology (`ape::carnivora`, 39.7% natural NAs):** Predicts 6 naturally incomplete life-history traits across 112 carnivore species from body/brain allometry without discarding a single species (5-fold species CV $R^2 = \mathbf{0.375}$, taxonomic-partial $W=\text{Family}$ $R^2 = 0.317$, vs. mean $-0.016$). Pre-multiplying $(Y, X, \mathbf{1})$ by the inverse Cholesky factor $L^{-1}$ of the Grafen phylogenetic covariance matrix $C_{\mathrm{phylo}} = L L^\top$ gives exact **Revell Phylogenetic GLS RRR**, uncovering $\widehat k = 2$ independent evolutionary allometry axes once shared clade ancestry is whitened out!

![Multi-Family Response Completion, Multi-Omics Cross-Assay Prediction, and Evolutionary Traits](autoGRRR/man/figures/multiomics_phylo_grrr.png)

---

## Showcase 4: 500-Million-Cell Matrix-Free Speed, Studentized Wishart & Universal Inference

* **500-million-cell sparse `dgCMatrix` spectral RDA in 0.13–0.14 seconds:** On complete Gaussian responses, `autoGRRR` projects $M = Q_X^\top Y$ directly via sparse cross-products without densifying—processing $50{,}000 \times 10{,}000$ (`30 MB` sparse vs. `4.0 GB` dense OOM) in **0.14 s** (covariance RDA) and **0.13 s** (correlation RDA), while compiled C++17 OpenMP sweeps deliver **4.51–4.90× deterministic speedups** on non-Gaussian GRDA!
* **Exact Studentized white-Wishart calibration:** Accounting for estimated orthogonal residual variance $\widehat\phi$ via $T = \|G\|_{\mathrm{op}}^2 / (D_\nu/\nu)$ corrects 10,000-replicate nominal 5% null false positives from **11.33%** (naïve plug-in) down to **4.82%**!
* **Split-sample universal inference (`validate_axes()`, `validate_rank()`):** Exact finite-sample FWER (weighted Bonferroni) and FDR (weighted e-BH) under composite nulls (`"fixed"`, `"scale"`/`"size"`, `"subspace"`, `"conditional"`, and global rank caps), kept strictly separate from exploratory Freedman–Lane permutations (`permute_axes()`).

![Matrix-Free 500M-Cell Sparse dgCMatrix Scaling and OpenMP C++17 Speedups](autoGRRR/man/figures/fig4_sparse_and_openmp_scaling.png)

```r
library(autoGRRR)
set.seed(329)
X <- matrix(rnorm(90 * 3), 90, 3)
Y <- outer(X[, 1], c(-3, -2, -1, 1, 2, 3)) + rnorm(90 * 6)

fit <- grrr(Y[1:60, ], X[1:60, ], ic = "support", null_draws = 199L)  # Studentized Wishart
validate_axes(fit, Y[61:90, ], X[61:90, ], null = "subspace", control = "FWER")
validate_rank(Y[61:90, ], predict(fit, newdata = X[61:90, ]),
              ranks = 0:2, design = X[61:90, ], nuisance = matrix(1, 30, 1))
```

---

## Showcase 5: Harmonised Zero-Inflated, Overdispersed Compositional, Robust & Count-Thinning Extensions

* **ZINB constrained ordination (`grda_zinb()`, `grda_zip()`):** Recovers exact rank ($\widehat k = 2$), true 35% dropout rate (`mean_pi0 = 0.34`), and linear predictor structure at `r = 0.9963` in `0.36 s`.
* **Overdispersed Dirichlet–Multinomial CoDA (`grda_dm()`):** Exact CRT-Poisson MM constrained microbiome ordination without pseudocounts (`simplex r = 0.9944` in `0.40 s`).
* **Outlier-robust Student-$t$ RRR (`grda_student_t(4)`) & single-matrix thinning (`confirm_thinning()`):** Resists 7% $\pm 28\sigma$ spikes (`r = 0.9996`, exact $\widehat k = 2$) and validates Poisson axes without a separate validation matrix.

## The Unified `auto`-Suite

* **[autoGMF](https://tomwenseleers.github.io/autoGMF/)** — Unsupervised two-way exponential-family matrix factorisation, mixed-type GLRMs, sparse PCA, compositional GLM-PCA, Bregman/simplex/archetypal NMF, ordered mixtures, and matrix completion.
* **[autoGTF](https://tomwenseleers.github.io/autoGTF/)** — Order-$M$ exponential-family tensor factorisation (CP/PARAFAC, sparse CP, sparse COO tensors, NTF, ordered 3-way PARAFAC, and complete/masked EM-HOOI Tucker completion).
* **[autoGRRR](https://tomwenseleers.github.io/autoGRRR/)** — Supervised exponential-family reduced-rank regression, constrained & partial ordination, $q > n$ sparse/ridge multi-omics, discriminant analysis, phylogenetic GLS RRR, and missing-response completion.
* **[autoGLM](https://tomwenseleers.github.io/autoGLM/)** — Unified best subset and best subset of groups selection across GLMs, GLMMs, phylogenetic GLS/GLMMs, clustered/phylogenetic GEEs, and sparse deconvolution with selective and universal inference.
* **[autoCluster](https://tomwenseleers.github.io/autoCluster/)** — Exponential-family mixture clustering, sparse feature-selecting clustering, Latent Block Model co-clustering, and Bregman hierarchical channel aggregation unified as constrained matrix factorisation.

## Citation

To cite **autoGRRR** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoGRRR")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoGRRR/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoGRRR: Generalised Reduced-Rank Regression and Redundancy Analysis*. R package version 0.3.0, <https://tomwenseleers.github.io/autoGRRR/>.

```bibtex
@Manual{autogrrr_pkg,
  title  = {autoGRRR: Generalised Reduced-Rank Regression and Redundancy Analysis},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.3.0},
  url    = {https://tomwenseleers.github.io/autoGRRR/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoGRRR: A Unified Generalised Reduced-Rank Regression and Constrained Ordination Framework with Automatic Rank Selection, Missing Responses, and Universal Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoGRRR/blob/main/autoGRRR-paper/autoGRRR.pdf>.

```bibtex
@Misc{autogrrr_paper,
  title        = {autoGRRR: A Unified Generalised Reduced-Rank Regression and Constrained Ordination Framework with Automatic Rank Selection, Missing Responses, and Universal Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoGRRR/blob/main/autoGRRR-paper/autoGRRR.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.