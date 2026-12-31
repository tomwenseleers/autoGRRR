# Out-of-sample prediction and Gavish-Donoho singular-value shrinkage in GRRR
set.seed(104)
n_tr <- 60; n_te <- 25; q <- 6; p <- 16
X_all <- matrix(rnorm((n_tr + n_te) * q), n_tr + n_te, q)
colnames(X_all) <- paste0("Env", seq_len(q))
W_all <- matrix(rnorm((n_tr + n_te) * 2), n_tr + n_te, 2,
                dimnames = list(NULL, c("Batch1", "Batch2")))
C_tr <- cbind(c(1.0, -0.8, 0.6, 0, 0, 0), c(0, 0.5, 0.8, -0.9, 0, 0))
V_tr <- cbind(seq(-0.9, 0.9, length.out = p), sin(seq(0, 2 * pi, length.out = p)))
Gamma_tr <- matrix(rnorm(p * 2, sd = 0.5), p, 2)
mu_all <- tcrossprod(W_all, Gamma_tr) + tcrossprod(X_all %*% C_tr, V_tr)
Y_all <- mu_all + matrix(rnorm((n_tr + n_te) * p, sd = 1.2), n_tr + n_te, p)

idx_tr <- seq_len(n_tr); idx_te <- (n_tr + 1L):(n_tr + n_te)
fit <- grrr(Y_all[idx_tr, ], X_all[idx_tr, ], W = W_all[idx_tr, ],
            dispersion = 1.44, ic = "prediction", max_rank = 5L, ncores = 1L)

# Compare out-of-sample RMSE with vs without optimal singular-value shrinkage
pred_raw <- predict(fit, newdata = X_all[idx_te, ], W_new = W_all[idx_te, ], shrink = FALSE)
pred_shr <- predict(fit, newdata = X_all[idx_te, ], W_new = W_all[idx_te, ], shrink = TRUE)
c(rmse_unshrunk = round(sqrt(mean((pred_raw - mu_all[idx_te, ])^2)), 4),
  rmse_shrunk   = round(sqrt(mean((pred_shr - mu_all[idx_te, ])^2)), 4))
