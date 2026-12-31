# Unified GRDA / GLM-RRR across partial RDA, compositional counts, and q > n sparse RRR
set.seed(101)
n <- 75; q <- 6; p <- 18
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Temp", "pH", "Moisture", "Nitrogen", "Canopy", "Noise")
W <- matrix(rnorm(n * 2), n, 2, dimnames = list(NULL, c("Lat", "Lon")))

# Low-rank ecological response driven by 2 canonical gradients + spatial nuisance W
C_true <- cbind(c(1.1, -0.9, 0.7, 0, 0, 0), c(0, 0.6, 0.9, -1.0, 0.5, 0))
V_true <- cbind(seq(-1.0, 1.0, length.out = p), cos(seq(0, 2 * pi, length.out = p)))
Gamma_w <- matrix(rnorm(p * 2, sd = 0.4), p, 2)
eta <- tcrossprod(W, Gamma_w) + tcrossprod(X %*% C_true, V_true)

# 1. Partial correlation RDA conditioning out spatial coordinates W
Y_gauss <- eta + matrix(rnorm(n * p, sd = 0.9), n, p)
colnames(Y_gauss) <- paste0("Sp", seq_len(p))
fit_rda <- grrr(Y_gauss, X, W = W, scale_Y = TRUE, max_rank = 5L, ncores = 1L)
c(rda_rank = fit_rda$k, constrained_frac = round(fit_rda$constrained_var_frac, 3))

# 2. Pseudocount-free compositional Poisson GRDA (with variable sequencing depth)
depth <- rnorm(n, 0, 0.5)
eta_coda <- outer(depth, rep(1, p)) + outer(rep(1, n), runif(p, 0.8, 2.0)) + 0.45 * eta
Y_counts <- matrix(rpois(n * p, exp(eta_coda)), n, p, dimnames = dimnames(Y_gauss))
fit_coda <- grda(Y_counts, X, W = W, family = poisson("log"),
                 row_intercept = TRUE, column_intercept = TRUE,
                 max_rank = 4L, ncores = 1L)
fit_coda$k

# 3. High-dimensional q > n sparse reduced-rank regression (variable selection)
n_hd <- 45; q_hd <- 60; p_hd <- 14
X_hd <- matrix(rnorm(n_hd * q_hd), n_hd, q_hd)
C_hd <- matrix(0, q_hd, 1L); C_hd[1:4, 1L] <- c(1.5, -1.3, 1.2, -1.0)
V_hd <- matrix(seq(-1.0, 1.0, length.out = p_hd), p_hd, 1L)
Y_hd <- tcrossprod(X_hd %*% C_hd, V_hd) + matrix(rnorm(n_hd * p_hd, sd = 0.8), n_hd, p_hd)
fit_sp <- glm_rrr(Y_hd, X_hd, sparse = "predictors", ridge_c = 0.05,
                  dispersion = 0.64, max_rank = 3L, ncores = 1L)
c(hd_rank = fit_sp$k, active_predictors = sum(rowSums(fit_sp$C != 0) > 0))
