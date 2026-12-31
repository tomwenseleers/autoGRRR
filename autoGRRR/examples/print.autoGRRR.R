# Concise printing of a partial compositional Poisson GRDA fit with missing cells
set.seed(106)
n <- 55; q <- 4; p <- 12
X <- matrix(rnorm(n * q), n, q, dimnames = list(NULL, paste0("Env", seq_len(q))))
W <- matrix(rnorm(n), n, 1L, dimnames = list(NULL, "Depth"))
eta <- 1.4 + 0.5 * W %*% matrix(rnorm(p), 1L, p) +
  outer(X[, 1L] - 0.7 * X[, 2L], seq(-0.8, 0.8, length.out = p))
Y <- matrix(rpois(n * p, exp(eta)), n, p)
# Introduce 10% missing response entries handled natively
Y[sample.int(length(Y), round(0.10 * length(Y)))] <- NA

fit <- grrr(Y, X, W = W, family = poisson("log"),
            row_intercept = TRUE, column_intercept = TRUE,
            max_rank = 3L, ncores = 1L)
print(fit)
