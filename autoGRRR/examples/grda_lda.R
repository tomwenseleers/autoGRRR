# Fisher LDA and high-dimensional q > n sparse LDA via optimal scoring GRDA
set.seed(111)
# 1. Classical 3-class morphological classification (Fisher's iris)
X_iris <- as.matrix(iris[, 1:4])
fit_lda <- grda_lda(X_iris, iris$Species, ncores = 1L)
print(fit_lda)
mean(predict(fit_lda, type = "class") == iris$Species)

# 2. High-dimensional q > n sparse LDA recovering informative biomarkers
n_hd <- 60; q_hd <- 75
grp <- factor(rep(c("Control", "SubtypeA", "SubtypeB"), each = 20L))
X_hd <- matrix(rnorm(n_hd * q_hd), n_hd, q_hd)
colnames(X_hd) <- paste0("Gene", seq_len(q_hd))
X_hd[grp == "SubtypeA", 1:4] <- X_hd[grp == "SubtypeA", 1:4] + 2.2
X_hd[grp == "SubtypeB", 5:8] <- X_hd[grp == "SubtypeB", 5:8] - 2.2

fit_slda <- grda_lda(X_hd, grp, sparse = "predictors", ridge_c = 0.05, ncores = 1L)
c(rank = fit_slda$k,
  active_genes = sum(rowSums(fit_slda$C != 0) > 0),
  train_acc = round(mean(predict(fit_slda) == grp), 3))
