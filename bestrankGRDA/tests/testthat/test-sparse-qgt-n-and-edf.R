test_that("High-dimensional sparse GRDA (q > n) recovers rank, active predictors, and test predictions", {
  set.seed(201)
  n <- 80L; q <- 120L; p <- 40L
  X <- matrix(rnorm(n * q), n, q)
  C_tr <- matrix(0, q, 2L)
  C_tr[1:5, 1L] <- c(1.2, -1.0, 0.9, -0.8, 0.7)
  C_tr[6:10, 2L] <- c(-1.1, 1.0, -0.9, 0.8, -0.7)
  V_tr <- matrix(rnorm(p * 2L, sd = 0.8), p, 2L)
  Y <- X %*% C_tr %*% t(V_tr) + matrix(rnorm(n * p), n, p)

  f_sp <- bestrankGRDA(Y, X, sparse = "predictors", ic = "prediction", max_rank = 5L, ncores = 2L)
  expect_identical(f_sp$k, 2L)
  active_pred <- which(rowSums(abs(f_sp$C)) > 0)
  # Most recovered predictors should be within true 1..10
  expect_gte(length(intersect(active_pred, 1:10)), 8L)
  expect_lte(length(active_pred), 20L)

  # Out-of-sample test R2
  X_te <- matrix(rnorm(60 * q), 60, q)
  S_te <- X_te %*% C_tr %*% t(V_tr)
  pred_te <- predict(f_sp, newdata = X_te)
  expect_gt(1 - sum((S_te - pred_te)^2) / sum(S_te^2), 0.75)

  # Bi-sparse GRDA (sparse = "both")
  V_sp <- matrix(0, p, 2L)
  V_sp[1:8, 1L] <- rnorm(8, sd = 1.5); V_sp[9:16, 2L] <- rnorm(8, sd = 1.5)
  Y_bi <- X %*% C_tr %*% t(V_sp) + matrix(rnorm(n * p), n, p)
  f_bi <- bestrankGRDA(Y_bi, X, sparse = "both", ic = "prediction", max_rank = 5L, ncores = 2L)
  expect_identical(f_bi$k, 2L)
  expect_lte(sum(rowSums(abs(f_bi$V)) > 0), 24L)
})

test_that("Exponential-family GLM-RRR works across Poisson, NB2 (common & column), Binomial, Gamma, missing NA, and R fallback", {
  set.seed(202)
  n <- 120L; p <- 30L; q <- 8L; r <- 2L
  X <- matrix(rnorm(n * q), n, q)
  W <- matrix(rnorm(n * r), n, r)
  C_tr <- qr.Q(qr(matrix(rnorm(q * 2L), q, 2L)))
  V_tr <- qr.Q(qr(matrix(rnorm(p * 2L), p, 2L)))
  F_tr <- scale(X %*% C_tr)
  eta_sig <- F_tr %*% diag(c(0.75, 0.55)) %*% t(V_tr * sqrt(p))
  alpha_tr <- rnorm(p, mean = 1.5, sd = 0.5)
  Gamma_tr <- matrix(rnorm(p * r, sd = 0.25), p, r)
  eta_full <- matrix(rep(alpha_tr, each = n), n, p) + W %*% t(Gamma_tr) + eta_sig

  # 1. Poisson-log with conditioning W + sparse dgCMatrix Y input!
  Yp <- matrix(rpois(n * p, exp(eta_full)), n, p)
  Yp_sp <- Matrix::Matrix(Yp, sparse = TRUE)
  fp <- bestrankGRDA(Yp_sp, X, W = W, family = poisson("log"), ic = "prediction", ncores = 2L)
  expect_identical(fp$k, 2L)
  expect_gt(cor(c(eta_full), c(fp$eta)), 0.90)

  # 2. NB2 with common theta AND column-specific theta_j!
  th_true <- exp(runif(p, log(2), log(15)))
  Ynb <- sapply(seq_len(p), function(j) rnbinom(n, mu = exp(eta_full[, j]), size = th_true[j]))
  fnb_c <- bestrankGRDA(Ynb, X, W = W, family = grda_nb(), dispersion_mode = "common", ic = "prediction", ncores = 2L)
  fnb_j <- bestrankGRDA(Ynb, X, W = W, family = grda_nb(), dispersion_mode = "column", ic = "prediction", ncores = 2L)
  expect_identical(fnb_c$k, 2L)
  expect_identical(fnb_j$k, 2L)
  expect_equal(length(fnb_j$theta_vec), p)

  # 3. Binomial-logit (trials = 10) + 15% missing NA entries
  eta_b <- matrix(rep(rnorm(p, 0, 0.4), each = n), n, p) + eta_sig * 1.4
  Yb <- matrix(rbinom(n * p, 10L, plogis(eta_b)) / 10, n, p)
  mask <- sample.int(n * p, round(0.15 * n * p))
  Yb_na <- Yb; Yb_na[mask] <- NA
  fb <- bestrankGRDA(Yb_na, X, family = binomial("logit"), trials = 10L, ic = "prediction", ncores = 2L)
  expect_identical(fb$k, 2L)
  expect_gt(cor(plogis(eta_b[mask]), fb$mu[mask]), 0.80)

  # 4. Gamma-log
  eta_g <- 1.5 + eta_sig * 0.5
  Yg <- matrix(rgamma(n * p, shape = 25, scale = exp(eta_g) / 25), n, p)
  fg <- glm_rrr(Yg, X, family = Gamma("log"), ic = "prediction", ncores = 2L)
  expect_identical(fg$k, 2L)

  # 5. OpenMP determinism, validate_axes, permute_axes, print, summary, R fallback
  fp1 <- bestrankGRDA(Yp, X, W = W, family = poisson("log"), ic = "prediction", ncores = 1L)
  fp2 <- bestrankGRDA(Yp, X, W = W, family = poisson("log"), ic = "prediction", ncores = 2L)
  expect_equal(fp1$eta, fp2$eta, tolerance = 1e-12)

  # Independent test set validation
  X_val <- matrix(rnorm(80 * q), 80, q)
  W_val <- matrix(rnorm(80 * r), 80, r)
  eta_val <- matrix(rep(alpha_tr, each = 80), 80, p) + W_val %*% t(Gamma_tr) +
    (X_val %*% C_tr) %*% diag(c(0.75, 0.55)) %*% t(V_tr * sqrt(p))
  Yp_val <- matrix(rpois(80 * p, exp(eta_val)), 80, p)
  va <- validate_axes(fp, Yp_val, X_val, W_new = W_val)
  expect_equal(nrow(va), 2L)
  expect_true(all(va$confirmed))

  pa <- permute_axes(fp, Yp, X, W = W, permutations = 49L, seed = 1L)
  expect_equal(nrow(pa), 2L)
  expect_true(all(pa$p_value < 0.05))

  expect_output(print(fp), "bestrankGRDA")
  expect_output(summary(fp), "Dispersion")

  # Pure R fallback (compiled = FALSE) on small Poisson matrix
  f_r <- bestrankGRDA(Yp[1:40, 1:10], X[1:40, 1:4], family = poisson("log"), compiled = FALSE, ncores = 1L)
  expect_s3_class(f_r, "bestrankGRDA")
})
