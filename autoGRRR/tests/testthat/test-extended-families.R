test_that("Harmonised ZIP, ZINB, DM, Student-t, and confirm_thinning work in autoGRRR", {
  set.seed(202)
  n <- 70; q <- 6; p <- 20
  X <- matrix(rnorm(n * q), n, q, dimnames = list(NULL, paste0("x", 1:q)))
  C_t <- matrix(rnorm(q * 2), q, 2); V_t <- matrix(rnorm(p * 2), p, 2)
  eta <- (X %*% C_t) %*% t(V_t)

  # 1. ZINB constrained ordination with 35% dropout + NAs
  Y_zinb <- matrix(rnbinom(n * p, mu = exp(1.0 + 0.4 * eta), size = 2.5), n, p)
  Y_zinb[runif(n * p) < 0.35] <- 0
  Y_zinb[sample.int(n * p, 25)] <- NA
  f_z <- grrr(Y_zinb, X, family = grda_zinb(), max_rank = 4, ncores = 2)
  expect_s3_class(f_z, "autoGRRR")
  expect_gte(f_z$k, 1L)
  expect_true(!is.null(f_z$pi0))

  # 2. ZIP
  Y_zip <- matrix(rpois(n * p, exp(0.9 + 0.4 * eta)), n, p)
  Y_zip[runif(n * p) < 0.3] <- 0
  f_zip <- grrr(Y_zip, X, family = grda_zip(), max_rank = 4, ncores = 2)
  expect_gte(f_zip$k, 1L)

  # 3. Dirichlet-Multinomial constrained compositional ordination
  A_dm <- exp(0.5 + 0.35 * eta)
  Y_dm <- matrix(0, n, p)
  for (i in seq_len(n)) {
    g <- rgamma(p, shape = A_dm[i, ], rate = 1)
    Y_dm[i, ] <- as.numeric(rmultinom(1, 500, g / sum(g)))
  }
  f_dm <- grrr(Y_dm, X, family = grda_dm(), max_rank = 4, ncores = 2)
  expect_gte(f_dm$k, 1L)
  expect_true(all(abs(rowSums(f_dm$mu) - 1) < 1e-6))

  # 4. Outlier-robust Student-t RRR
  Y_t <- 1.5 * eta + matrix(rnorm(n * p, sd = 0.4), n, p)
  Y_t[sample.int(n * p, 35)] <- Y_t[sample.int(n * p, 35)] + 25
  f_t <- grrr(Y_t, X, family = grda_student_t(df = 4), max_rank = 4, ncores = 2)
  expect_equal(f_t$k, 2L)

  # 5. Single-matrix Poisson count thinning
  Y_p <- matrix(rpois(n * p, exp(1.4 + 0.5 * eta)), n, p)
  ct <- confirm_thinning(Y_p, X, train_frac = 0.5, family = poisson("log"), max_rank = 3, ncores = 2)
  expect_gte(length(ct$confirmed_axes), 1L)
})
