test_that("autoGRRR handles missing response entries with scale_Y = TRUE and across EDFs", {
  set.seed(301)
  n <- 80L; q <- 6L; p <- 24L; k0 <- 2L
  X <- matrix(rnorm(n * q), n, q)
  C0 <- matrix(rnorm(q * k0), q, k0)
  V0 <- matrix(rnorm(p * k0), p, k0)
  M <- (X %*% C0) %*% t(V0) * 0.9
  # Heterogeneous column scales
  scales <- seq(0.5, 4.0, length.out = p)
  M_sc <- sweep(M, 2L, scales, "*")
  Y <- M_sc + sweep(matrix(rnorm(n * p, sd = 0.6), n, p), 2L, scales, "*")
  mask <- matrix(runif(n * p) < 0.25, n, p)
  Y_na <- Y; Y_na[mask] <- NA_real_

  fit_sc <- grrr(Y_na, X, family = gaussian(), scale_Y = TRUE, ic = "prediction", ncores = 1L)
  expect_true(fit_sc$has_na)
  expect_equal(fit_sc$k, k0)
  pred_sc <- predict(fit_sc)
  expect_true(all(is.finite(pred_sc)))
  r2_held <- 1 - sum((M_sc[mask] - pred_sc[mask])^2) / sum((M_sc[mask] - mean(M_sc[mask]))^2)
  expect_gt(r2_held, 0.85)

  # Binomial trials matrix with NA at missing response positions
  set.seed(302)
  eta_b <- (X %*% C0) %*% t(V0) * 0.5
  tr <- matrix(10L, n, p)
  Y_b <- matrix(rbinom(n * p, size = 10L, prob = plogis(eta_b)) / 10, n, p)
  Y_b[mask] <- NA_real_
  tr[mask] <- NA_integer_
  fit_b <- grrr(Y_b, X, family = binomial("logit"), trials = tr, ic = "prediction", ncores = 1L)
  expect_true(fit_b$has_na)
  expect_equal(fit_b$k, k0)
  expect_gt(cor(plogis(eta_b[mask]), predict(fit_b)[mask]), 0.85)
})
