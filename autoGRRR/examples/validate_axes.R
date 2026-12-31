# Split-sample Universal Inference confirming constrained RDA axes on held-out sites
set.seed(81)
n_tr <- 45; n_va <- 35; q <- 5; p <- 10
X_all <- matrix(rnorm((n_tr + n_va) * q), n_tr + n_va, q)
colnames(X_all) <- c("Temp", "Moisture", "pH", "Nitrogen", "Noise")
C_tr <- cbind(c(1.5, -1.2, 0.8, 0, 0), c(0, 0.9, 1.1, -1.3, 0))
V_tr <- cbind(seq(-1.4, 1.4, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 1.1)
Y_all <- tcrossprod(X_all %*% C_tr, V_tr) + matrix(rnorm((n_tr + n_va) * p), n_tr + n_va, p)

idx_tr <- seq_len(n_tr); idx_va <- (n_tr + 1L):(n_tr + n_va)
fit <- grrr(Y_all[idx_tr, ], X_all[idx_tr, ], dispersion = 1, max_rank = 4L, ncores = 1L)

# 1. Exact FWER control (weighted Bonferroni) on independent held-out sites
validate_axes(fit, Y_all[idx_va, ], X_all[idx_va, ], control = "FWER")

# 2. Composite subspace null with e-BH FDR control (via validate_terms alias)
validate_terms(fit, Y_all[idx_va, ], X_all[idx_va, ],
               control = "FDR", null = "subspace")
