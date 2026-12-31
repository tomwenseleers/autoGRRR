# Predicting relative-abundance compositions for new samples without sequencing depth
set.seed(109)
n_tr <- 60; n_te <- 15; q <- 3; p <- 12
X_all <- matrix(rnorm((n_tr + n_te) * q), n_tr + n_te, q,
                dimnames = list(paste0("S", seq_len(n_tr + n_te)), c("pH", "Temp", "Nutrients")))
C_tr <- cbind(c(1.0, -0.8, 0.4), c(0.3, 0.6, -0.9))
V_tr <- cbind(seq(-0.9, 0.9, length.out = p), sin(seq(0, 2 * pi, length.out = p)) * 0.7)
log_prop <- outer(rep(1, n_tr + n_te), runif(p, 0.5, 2.0)) + tcrossprod(X_all %*% C_tr, V_tr)
P_true <- exp(log_prop) / rowSums(exp(log_prop))

# Training counts sampled at highly unequal sequencing depths (100..600 reads)
depths <- round(seq(100, 600, length.out = n_tr))
Y_tr <- t(vapply(seq_len(n_tr), function(i) rmultinom(1L, depths[i], P_true[i, ]), numeric(p)))
colnames(Y_tr) <- paste0("OTU", seq_len(p))

fit <- grrr(Y_tr, X_all[seq_len(n_tr), ], family = poisson("log"),
            row_intercept = TRUE, column_intercept = TRUE,
            max_rank = 3L, ncores = 1L)

# Out-of-sample simplex predictions: row intercepts cancel identically in the softmax
P_new <- fitted_compositions(fit, newdata = X_all[(n_tr + 1L):(n_tr + n_te), ])
c(max_rowsum_err = max(abs(rowSums(P_new) - 1)),
  out_of_sample_cor = round(cor(c(P_new), c(P_true[(n_tr + 1L):(n_tr + n_te), ])), 3))
round(P_new[1:4, 1:5], 3)
