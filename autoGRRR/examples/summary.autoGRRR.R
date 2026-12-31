# Detailed axis-by-axis summary of constrained variance and calibration penalties
set.seed(107)
n <- 80; q <- 6; p <- 15
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Temp", "Moisture", "pH", "OrganicC", "Light", "Noise")
C_tr <- cbind(c(1.3, -0.9, 0.6, 0, 0, 0), c(0, 0.7, 0.9, -1.0, 0, 0))
V_tr <- cbind(seq(-1.0, 1.0, length.out = p), sin(seq(0, 2 * pi, length.out = p)))
Y <- tcrossprod(X %*% C_tr, V_tr) + matrix(rnorm(n * p, sd = 0.8), n, p)
colnames(Y) <- paste0("Sp", seq_len(p))

fit <- grrr(Y, X, ic = "prediction", max_rank = 5L, ncores = 1L)
summary(fit)
