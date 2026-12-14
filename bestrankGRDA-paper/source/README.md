# LaTeX Source — *bestrankGRDA* Manuscript (*Biometrics*)

This directory contains the complete, self-contained LaTeX source and vector PDF figures for:

> **Unified Generalised Exponential-Family Redundancy Analysis and GLM Reduced-Rank Regression with Automatic Best Rank Recovery**

## Building the PDF

Run three passes of `pdflatex` inside this directory:

```bash
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

The compiled PDF is also committed one level up as `../bestrankGRDA.pdf`, and a self-contained source archive is provided as `../bestrankGRDA-LaTeX.zip`.
