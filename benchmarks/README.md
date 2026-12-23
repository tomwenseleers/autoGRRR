## Reproducing the regression analyses

Run from the repository root with `autoGRRR` installed. The [paper](../autoGRRR-paper/autoGRRR.pdf) and [validation guide](https://tomwenseleers.github.io/autoGRRR/articles/validation.html) describe what is tested. To check the saved summaries without fitting the models run

```sh
Rscript --vanilla benchmarks/check_results.R
```

### Analyses in the paper

```sh
Rscript --vanilla benchmarks/breast_expression.R
Rscript --vanilla benchmarks/fungal_reserves.R
Rscript --vanilla benchmarks/prediction_geometry.R
Rscript --vanilla benchmarks/rank_and_shrinkage.R
Rscript --vanilla benchmarks/orthogonal_calibration.R
Rscript --vanilla benchmarks/split_validation.R
Rscript --vanilla benchmarks/plot_regression_diagnostics.R
```

* [The preprocessed TCGA breast cancer panel](https://github.com/mixOmicsTeam/mixOmics/blob/6e148b5912fe8f4da73e8cc0413c0c3e9638589f/data/breast.TCGA.rda) has 184 microRNAs and 200 transcripts in 150 training and 70 test tumours. The panel and split were supplied by `mixOmics`. The script checks MD5 `3910a4e4c17072f14c563716a2d22e12`, tunes on training data and reports held-out error against the training means. Within-subtype summaries use test labels for a descriptive decomposition. Paired bootstrap intervals condition on the trained fits.
* [The fungal occurrence data](https://github.com/cran/gllvm/blob/9c0fd00ac87b399daad1b29bd7985bf1f6a4ec44/data/fungi.RData) are from [Abrego et al.](https://doi.org/10.5061/dryad.t76hdr82r), distributed with `gllvm` (MD5 `2f8906852ab747a908c0dad52ecc0e25`). Splits keep whole reserves together. The species filter uses training logs only. Both study scripts accept a cache directory as an optional first argument. The raw data are retrieved separately.
* `prediction_geometry.R` checks the effect of predictor variation on rank-constrained prediction. `rank_and_shrinkage.R` compares fitted and shrunken amplitudes with paired simulations. `orthogonal_calibration.R` contrasts known, estimated and correctly studentised noise references. `split_validation.R` tests rank caps on an independent response with the same design. This last experiment concerns independent Gaussian observations. The two biological studies use descriptive changes in prediction error.

Run `plot_breast_expression.R` and `plot_regression_diagnostics.R` against the supplied tables to redraw all four figures offline. They produce vector figures for the manuscript and PNGs for the site.

### Supplementary experiments

Scripts 01 to 03 generate simulations and secondary examples, including a different fungal benchmark based on a single split of logs. Script 04 draws those results. Script 05 compares compositions, distances and classification. Its Arctic microbiome analysis estimates the OTU panel separately in each of five training folds and records the panel sizes in `results/coda_arctic_folds.csv`. Its tumour classification uses the same preprocessed 200-transcript panel as above. Classification of known subtypes and prediction of an expression assay are distinct tasks.

For these scripts install `Matrix`, `MASS`, `vegan`, `gllvm`, `pls`, `glmnet`, `compositions`, `ggplot2`, `gridExtra` and the Bioconductor package `mixOmics` with the 200-transcript breast panel. Timings depend on the hardware and packages. Regeneration overwrites the corresponding summaries or figures. Use a separate checkout when comparing versions.

## Building the documentation

Use `Rscript --vanilla tools/build_site.R` from the repository root with `pkgdown` and the current package installed. This regenerates `docs/`, including the validation vignette, repository links and reference redirects.
