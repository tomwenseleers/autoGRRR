# Universal inference testing composite Gaussian regression rank caps on held-out data
set.seed(13)
n_tr <- 35; n_va <- 35; q <- 5; p <- 10
X_all <- matrix(rnorm((n_tr + n_va) * q), n_tr + n_va, q)
C_tr <- cbind(c(1.6, -1.2, 0.8, 0, 0), c(0, 0.9, 1.2, -1.1, 0))
V_tr <- cbind(seq(-1.2, 1.2, length.out = p), sin(seq(0, 2 * pi, length.out = p)) * 1.0)
B_tr <- tcrossprod(C_tr, V_tr)
Y_all <- 2.5 + X_all %*% B_tr + matrix(rnorm((n_tr + n_va) * p, sd = 1), n_tr + n_va, p)

idx_tr <- seq_len(n_tr); idx_va <- (n_tr + 1L):(n_tr + n_va)
fit <- grrr(Y_all[idx_tr, ], X_all[idx_tr, ], dispersion = 1, max_rank = 4L, ncores = 1L)
pred_va <- predict(fit, newdata = X_all[idx_va, ], type = "response")

# Test null hypotheses rank(B) <= 0, 1, 2 projecting out the nuisance intercept column
validate_rank(Y_all[idx_va, ], pred_va, ranks = 0:2, dispersion = 1,
              design = X_all[idx_va, ], nuisance = matrix(1, n_va, 1L),
              control = "FWER")
