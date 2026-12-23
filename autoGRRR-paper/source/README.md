# Automatic rank selection in generalised reduced-rank regression and redundancy analysis

Single-column working manuscript for Biometrics. Version 0.3.0 of the accompanying R package is used for the new analyses.

## Build

In this directory run `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex`. The inputs include a local BibTeX database and all figures. A clean TeX Live installation with the usual mathematics and graphics collections, BibTeX and latexmk is sufficient. The archive `autoGRRR-LaTeX.zip` contains a flattened main file and only its required inputs. The repository keeps separate source sections for editing.

## Reproduce the main analyses

Install [autoGRRR](https://github.com/tomwenseleers/autoGRRR/tree/main/autoGRRR) first. From the repository root run

```sh
Rscript --vanilla benchmarks/breast_expression.R
Rscript --vanilla benchmarks/fungal_reserves.R
Rscript --vanilla benchmarks/prediction_geometry.R
Rscript --vanilla benchmarks/rank_and_shrinkage.R
Rscript --vanilla benchmarks/orthogonal_calibration.R
Rscript --vanilla benchmarks/split_validation.R
Rscript --vanilla benchmarks/check_results.R
```

The breast tumour panel has 184 microRNAs and 200 messenger RNAs, as in the [200-transcript mixOmics case study](https://mixomics.org/wp-content/uploads/2025/01/DIABLO-TCGA-Case-Study.html). Grouping of fungal observations is by reserve, with a different training-species filter in each fold. The main data scripts accept an optional cache directory as their first argument and check input file hashes. Raw public data are retrieved from the providers. Small result tables under `benchmarks/results` and the plotting scripts allow figure regeneration without another data download. Existing simulation and timing tables are retained as reproducibility records. Hardware and library versions affect timings.

After the data scripts and split simulation, run `Rscript --vanilla benchmarks/plot_regression_diagnostics.R` for the predictor, forest and independent-validation figures. `benchmarks/plot_breast_expression.R` draws the molecular panels. All plots use the saved analysis tables. Numbered scripts 01 to 05 contain the supplementary simulations, computational benchmarks and secondary package comparisons. See the repository for the optional R packages required by these scripts. The source archive includes the figure files needed by LaTeX. The calibration and rank-validation simulation scripts use the installed package only.
