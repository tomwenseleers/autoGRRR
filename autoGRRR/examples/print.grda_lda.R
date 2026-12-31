# Compact summary display for a Fisher LDA fit
fit_lda <- grda_lda(as.matrix(iris[, 1:4]), iris$Species, ncores = 1L)
print(fit_lda)
