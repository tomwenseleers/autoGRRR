# Run from the repository root with this version of autoGRRR installed.
# Rscript --vanilla tools/build_site.R
pkg <- "autoGRRR"
stopifnot(file.exists(file.path(pkg, "DESCRIPTION")),
          requireNamespace(pkg, quietly = TRUE),
          packageVersion(pkg) == read.dcf(file.path(pkg, "DESCRIPTION"))[1, "Version"])
options(width = 82, repos = c(CRAN = "https://cloud.r-project.org"))
if (!"--finish-only" %in% commandArgs(TRUE)) {
    pkgdown::build_site(pkg, preview = FALSE, install = FALSE, new_process = FALSE,
                        examples = TRUE)
}
stopifnot(file.exists("docs/index.html"), file.exists("docs/articles/validation.html"))
if (!file.exists("docs/.nojekyll")) stopifnot(file.create("docs/.nojekyll"))

# R distinguishes the fitted object x and the predictor matrix X. Some
# pkgdown versions give them the same anchor. Retain the lower-case id
# for the object and make each upper-case label link to its own term.
for (p in file.path("docs", "reference", c("ordplot.autoGRRR.html",
          "ordplot.grda_lda.html", "ordplot.grda_multinom.html"))) {
    h <- readLines(p, warn = FALSE, encoding = "UTF-8")
    use <- grepl('<dt id="arg-x">X<', h, fixed = TRUE)
    if (any(use)) {
        h[use] <- gsub('arg-x"', 'arg-X"', h[use], fixed = TRUE)
        writeLines(enc2utf8(h), p, useBytes = TRUE)
    }
}

# Preserve links to former S3 method names within the new site.
ref <- file.path("docs", "reference")
former <- c("glm_rrr.html",
            "autoplot.bestrankGRDA.html",
            "coef.bestrankGRDA.html",
            "ordplot.bestrankGRDA.html",
            "plot.bestrankGRDA.html",
            "predict.bestrankGRDA.html",
            "print.bestrankGRDA.html",
            "summary.bestrankGRDA.html")
for (name in former) {
    dest <- if (name == "glm_rrr.html") "grrr.html" else sub("bestrankGRDA", pkg, name, fixed = TRUE)
    stopifnot(file.exists(file.path(ref, dest)))
    h <- sprintf(paste0('<!doctype html><html lang="en"><head><meta charset="utf-8">',
        '<title>Moved to %1$s</title><link rel="canonical" href="%1$s">',
        '<meta http-equiv="refresh" content="0;url=%1$s"></head>',
        '<body><p>See <a href="%1$s">%1$s</a>.</p></body></html>'), dest)
    writeLines(h, file.path(ref, name), useBytes = TRUE)
}

# pkgdown can leave lines of indentation between HTML blocks.
for (page in list.files("docs/articles", pattern = "\\.html$", full.names = TRUE)) {
    html <- readLines(page, encoding = "UTF-8", warn = FALSE)
    blank <- grepl("^[ \t]+$", html)
    if (any(blank)) {
        html[blank] <- ""
        writeBin(charToRaw(paste0(paste(enc2utf8(html), collapse = "\n"), "\n")), page)
    }
}
