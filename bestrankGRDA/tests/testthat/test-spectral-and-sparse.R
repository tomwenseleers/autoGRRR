test_that("grda_component_price matches exact Gavish-Donoho and Wishart is deterministic", {
  for (n in c(15, 40, 100)) {
    S_gd <- (16 / 3) * n
    p <- grda_component_price(n, n, S_gd, ic = "prediction")
    expect_equal(p$component, S_gd, tolerance = 1e-10)
  }
  w1 <- grda_wishart_threshold(12L, 80L, alpha = 0.05, draws = 99L, seed = 7L, ncores = 1L)
  w2 <- grda_wishart_threshold(12L, 80L, alpha = 0.05, draws = 99L, seed = 7L, ncores = 2L)
  expect_identical(w1$draws, w2$draws)
  expect_equal(w1$threshold, w2$threshold)
})

test_that("Matrix-free sparse dgCMatrix RDA, Partial RDA, and Correlation RDA match dense exactly", {
  set.seed(101)
  n <- 120L; p <- 60L; q <- 12L; r <- 4L
  X <- matrix(rnorm(n * q), n, q)
  W <- matrix(rnorm(n * r), n, r)
  C_tr <- matrix(rnorm(q * 3L), q, 3L)
  V_tr <- matrix(rnorm(p * 3L), p, 3L)
  Gamma_tr <- matrix(rnorm(p * r, sd = 0.8), p, r)
  # Create sparse response matrix (~70% zeros) with genuine rank-3 constrained signal
  Y_dense <- X %*% C_tr %*% t(V_tr) + W %*% t(Gamma_tr) + matrix(rnorm(n * p, sd = 0.6), n, p)
  Y_dense[abs(Y_dense) < 0.7] <- 0
  Y_sp <- Matrix::Matrix(Y_dense, sparse = TRUE)
  X_sp <- Matrix::Matrix(X, sparse = TRUE)

  # 1. Standard RDA: sparse vs dense
  fd <- bestrankGRDA(Y_dense, X, ic = "prediction", ncores = 2L)
  fs <- bestrankGRDA(Y_sp, X_sp, ic = "prediction", materialize = TRUE, ncores = 2L)
  expect_identical(fd$k, fs$k)
  expect_equal(fd$d, fs$d, tolerance = 1e-10)
  expect_equal(fd$B, fs$B, tolerance = 1e-10)
  expect_equal(fd$dispersion, fs$dispersion, tolerance = 1e-10)
  expect_match(fs$solver, "matrix-free")

  # 2. Partial RDA with W + Correlation RDA (scale_Y = TRUE): sparse vs dense
  fd_p <- bestrankGRDA(Y_dense, X, W = W, scale_Y = TRUE, ic = "prediction", ncores = 2L)
  fs_p <- bestrankGRDA(Y_sp, X, W = W, scale_Y = TRUE, ic = "prediction", materialize = TRUE, ncores = 2L)
  expect_identical(fd_p$k, fs_p$k)
  expect_equal(fd_p$B, fs_p$B, tolerance = 1e-10)
  expect_equal(fd_p$mu, fs_p$mu, tolerance = 1e-10)

  # 3. Exact out-of-sample prediction & shrinkage
  X_new <- matrix(rnorm(40 * q), 40, q)
  W_new <- matrix(rnorm(40 * r), 40, r)
  pred_in <- predict(fd_p, newdata = X, W_new = W)
  expect_equal(pred_in, fd_p$mu, tolerance = 1e-10)
  pred_sh <- predict(fd_p, newdata = X_new, W_new = W_new, shrink = TRUE)
  expect_equal(dim(pred_sh), c(40L, p))
})

test_that("Gaussian spectral RDA achieves null control and exact rank recovery", {
  set.seed(102)
  n <- 150L; p <- 50L; q <- 15L
  X <- matrix(rnorm(n * q), n, q)
  Y0 <- matrix(rnorm(n * p), n, p)
  expect_identical(bestrankGRDA(Y0, X, ic = "prediction")$k, 0L)
  expect_identical(bestrankGRDA(Y0, X, ic = "support")$k, 0L)
  expect_identical(bestrankGRDA(Y0, X, ic = "support", null_draws = 199L, ncores = 2L)$k, 0L)

  C_tr <- qr.Q(qr(matrix(rnorm(q * 3L), q, 3L)))
  V_tr <- qr.Q(qr(matrix(rnorm(p * 3L), p, 3L)))
  B_tr <- C_tr %*% diag(c(12, 9, 7)) %*% t(V_tr)
  Y <- X %*% B_tr + matrix(rnorm(n * p), n, p)
  fit <- bestrankGRDA(Y, X, ic = "prediction")
  expect_identical(fit$k, 3L)
  # Check shrunk prediction beats unshrunk on new test data
  X_te <- matrix(rnorm(100 * q), 100, q)
  S_te <- X_te %*% B_tr
  mse_raw <- mean((S_te - predict(fit, newdata = X_te, shrink = FALSE))^2)
  mse_shr <- mean((S_te - predict(fit, newdata = X_te, shrink = TRUE))^2)
  expect_lte(mse_shr, mse_raw + 1e-3)
  expect_equal(coef(fit), fit$B)
})
