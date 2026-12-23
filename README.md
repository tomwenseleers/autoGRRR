# autoGRRR

**Generalised reduced-rank regression and redundancy analysis**

[Examples](https://tomwenseleers.github.io/autoGRRR/articles/examples.html) · [Inference](https://tomwenseleers.github.io/autoGRRR/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGRRR/reference/index.html) · [Paper](https://github.com/tomwenseleers/autoGRRR/blob/main/autoGRRR-paper/autoGRRR.pdf) · [Source](https://github.com/tomwenseleers/autoGRRR/tree/main/autoGRRR-paper/source)

`grrr(Y, X)` relates several responses to the same predictors through a small number of fitted axes. Use `grda()` for the identical redundancy analysis interface. Both names fit the same model. Add `W` to adjust for other variables such as batch or spatial covariates.

* Use Gaussian responses for ordinary or partial redundancy analysis and `scale_Y = TRUE` for correlation RDA. For counts try `grrr_nb()`, also available as `grda_nb()`.
* In wide designs, use `sparse = "predictors"` or `sparse = "both"`. Check how results change when the selected rank reaches `max_rank`.
* Explore ordinations with `ordplot()` and fitted compositions with `fitted_compositions()`. The package also provides `grda_lda()`, `grda_multinom()` and `grda_dbrda()`.

## Installation

The source package requires R 4.1 or later and a C++17 toolchain.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGRRR", subdir = "autoGRRR")
```

Users of `bestrankGRDA` can switch to `library(autoGRRR)` and `grrr()`. The old fitting function is retained as an alias. Refit previously serialised models to obtain current metadata and validation behaviour.

## A reproducible example

```r
library(autoGRRR)
set.seed(329)
x <- matrix(rnorm(270), 90, 3)
y <- outer(x[, 1], c(-3, -2, -1, 1, 2, 3)) + rnorm(90 * 6)
fit <- grrr(y[1:60, ], x[1:60, ], dispersion = 1)
xt <- x[61:90, ]
yt <- y[61:90, ]
fit$k
validate_axes(fit, yt, xt, control = "FWER")
validate_rank(yt, predict(fit, newdata = xt), 0:2, dispersion = 1,
              design = xt, nuisance = matrix(1, nrow(xt), 1))
```

The `prediction` criterion targets reconstruction. The `support` criterion targets detection of components and active entries. A selected rank is conditional on the model, noise calibration, criterion and search limit. It can change when the scientific question changes.

## Predicting mRNA abundance from microRNA in held-out breast tumours

In the prefiltered mixOmics breast cancer panels from The Cancer Genome Atlas, we predicted 200 messenger RNA measurements from 184 microRNAs. The six-axis sparse fit used 127 predictors and reduced squared error by 24.9% in 70 held-out tumours. Training-tuned full ridge achieved 28.8%. Increasing the sparse rank cap to 24 selected eight axes with a 23.0% reduction. Much of the predictability was between tumour subtypes. These associations do not demonstrate regulation.

![Predicting mRNA abundance from microRNA in held-out breast tumours](autoGRRR/man/figures/breast-expression.png)

[Reproduce the analysis](https://github.com/tomwenseleers/autoGRRR/blob/main/benchmarks/breast_expression.R) · [Download the vector figure](https://github.com/tomwenseleers/autoGRRR/blob/main/autoGRRR-paper/source/figures/breast-expression.pdf) · [Browse the benchmark tables](https://github.com/tomwenseleers/autoGRRR/tree/main/benchmarks/results)

## What can be tested?

`validate_axes()` compares the frozen prediction with a deletion on independent observations. `validate_rank()` tests Gaussian rank caps while allowing the directions to vary. For a supervised rank test, `design` holds the predictors and `nuisance` can allow free intercepts. Set `control = "FWER"` to bound the probability of any false rejection or `control = "FDR"` to control the expected false discovery proportion. Choose the rule, weights and split in advance.

A positive `gain` favours retention. `confirmed` reports the decision for the stated null. Unknown nuisance parameters require a valid profile or likelihood upper bound. See the [inference guide](https://tomwenseleers.github.io/autoGRRR/articles/validation.html) for the assumptions, including the limits of independent-cell likelihoods in biological data.

## Related models

[autoGMF](https://tomwenseleers.github.io/autoGMF/) fits matrices, [autoGTF](https://tomwenseleers.github.io/autoGTF/) fits tensors, and [autoGRRR](https://tomwenseleers.github.io/autoGRRR/) relates multivariate responses to predictors. Qualify shared function names with the package namespace if several packages are attached.

## Citation

Use `citation("autoGRRR")` in R for the package citation. The [manuscript and source files](https://github.com/tomwenseleers/autoGRRR/tree/main/autoGRRR-paper) describe the method, assumptions and case studies.

## Acknowledgements

OpenAI Codex and Gemini assisted with code development and drafting the documentation. The author is responsible for the scientific claims and implementation.
