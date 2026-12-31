# Single-matrix Poisson count thinning confirming constrained axes without held-out sites
set.seed(2)
n <- 70; q <- 4; p <- 14
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Temp", "Moisture", "pH", "Canopy")
C_tr <- cbind(c(1.1, -0.9, 0.5, 0), c(0, 0.7, 0.9, -0.6))
V_tr <- cbind(seq(-0.85, 0.85, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.7)
eta <- 1.6 + tcrossprod(X %*% C_tr, V_tr)
Y_counts <- matrix(rpois(n * p, exp(eta)), n, p)

# Binomial thinning splits Y into strictly independent training and validation counts
res <- confirm_thinning(Y_counts, X, train_frac = 0.5, max_rank = 4L,
                        control = "FWER", alpha = 0.05, seed = 2L, ncores = 1L)
res$fit
res$validation[, c("axis", "deviance_drop", "p_value", "confirmed")]
res$confirmed_axes
