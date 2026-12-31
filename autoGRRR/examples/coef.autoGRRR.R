# Extracting reduced-rank regression coefficient matrix B = C V' (raw vs shrunk)
set.seed(105)
n <- 70; q <- 5; p <- 12
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Temp", "Rain", "Elevation", "SoilN", "Shade")
C_true <- cbind(c(1.1, -0.8, 0.6, 0, 0), c(0, 0.5, -0.7, 0.9, 0))
V_true <- cbind(seq(-0.8, 0.8, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.7)
B_true <- tcrossprod(C_true, V_true)
Y <- X %*% B_true + matrix(rnorm(n * p, sd = 1.0), n, p)
colnames(Y) <- paste0("Trait", seq_len(p))

fit <- grrr(Y, X, dispersion = 1.0, max_rank = 4L, ncores = 1L)
B_hat <- coef(fit)
B_shr <- coef(fit, shrink = TRUE)

dim(B_hat)
c(cor_raw    = round(cor(c(B_hat), c(B_true)), 3),
  rmse_raw   = round(sqrt(mean((B_hat - B_true)^2)), 4),
  rmse_shrunk = round(sqrt(mean((B_shr - B_true)^2)), 4))
round(B_shr[, 1:5], 3)
