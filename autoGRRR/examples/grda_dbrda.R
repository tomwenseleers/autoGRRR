# Distance-based redundancy analysis (db-RDA) on Bray-Curtis ecological dissimilarities
set.seed(115)
n <- 50; q <- 4; p <- 15
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Elevation", "Moisture", "SoilP", "Shade")
C_tr <- cbind(c(1.1, -0.8, 0.4, 0), c(0, 0.7, -0.9, 0.3))
V_tr <- cbind(seq(-1.0, 1.0, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.8)
Y_abun <- matrix(rpois(n * p, exp(1.5 + 0.65 * tcrossprod(X %*% C_tr, V_tr))), n, p)

# Compute pairwise Bray-Curtis dissimilarity matrix in base R (zero extra deps)
D_bc <- matrix(0, n, n)
for (i in seq_len(n - 1L)) {
  for (j in (i + 1L):n) {
    denom <- sum(Y_abun[i, ] + Y_abun[j, ])
    D_bc[i, j] <- D_bc[j, i] <- if (denom > 0) sum(abs(Y_abun[i, ] - Y_abun[j, ])) / denom else 0
  }
}

# Fit db-RDA with Lingoes correction for non-Euclidean negative Gower eigenvalues
fit_db <- grda_dbrda(stats::as.dist(D_bc), X, add = "lingoes", max_rank = 4L, ncores = 1L)
print(fit_db)
c(rank = fit_db$k, neg_eig_frac = round(fit_db$neg_eig_frac, 4),
  lingoes_const = round(fit_db$add_const, 4))
p_db <- ordplot(fit_db, X = X, title = "Bray-Curtis Distance-Based RDA")
print(p_db)
