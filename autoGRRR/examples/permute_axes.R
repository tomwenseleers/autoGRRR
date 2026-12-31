# Exploratory permutation diagnostics for canonical constrained axes (Gaussian & Poisson)
set.seed(119)
n <- 65; q <- 5; p <- 12
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Temp", "Moisture", "pH", "OrganicC", "Noise")
W <- matrix(rnorm(n), n, 1L, dimnames = list(NULL, "Block"))
C_tr <- cbind(c(1.3, -1.0, 0.5, 0, 0), c(0, 0.6, 1.0, -0.9, 0))
V_tr <- cbind(seq(-1.0, 1.0, length.out = p), sin(seq(0, 2 * pi, length.out = p)) * 0.8)

# 1. Partial Gaussian RDA permutation test (conditioning on W)
Y_g <- 0.5 * W %*% matrix(rnorm(p), 1L, p) + tcrossprod(X %*% C_tr, V_tr) +
  matrix(rnorm(n * p, sd = 0.9), n, p)
fit_g <- grrr(Y_g, X, W = W, max_rank = 4L, ncores = 1L)
permute_axes(fit_g, Y_g, X, W = W, permutations = 99L, seed = 1L)

# 2. Compositional Poisson GRDA permutation diagnostic on Pearson residuals
Y_p <- matrix(rpois(n * p, exp(1.4 + 0.55 * tcrossprod(X %*% C_tr, V_tr))), n, p)
fit_p <- grrr(Y_p, X, family = poisson("log"),
              row_intercept = TRUE, column_intercept = TRUE,
              max_rank = 3L, ncores = 1L)
permute_axes(fit_p, Y_p, X, permutations = 99L, seed = 2L)
