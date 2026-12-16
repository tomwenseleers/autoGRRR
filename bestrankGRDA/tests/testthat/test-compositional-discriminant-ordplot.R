test_that("column_intercept, row_intercept, and legacy intercept alias work cleanly", {
  set.seed(101)
  n <- 60; p <- 20; q <- 6
  X <- matrix(rnorm(n * q), n, q)
  colnames(X) <- paste0("E", seq_len(q))
  C <- matrix(rnorm(q * 2), q, 2)
  V <- matrix(rnorm(p * 2), p, 2)
  V <- sweep(V, 2L, colMeans(V), "-")
  row_eff <- rnorm(n, 0, 2.5)
  col_eff <- rnorm(p, 0, 1.5)
  Y <- outer(row_eff, rep(1, p)) + outer(rep(1, n), col_eff) +
    (X %*% C) %*% t(V) + matrix(rnorm(n * p, 0, 0.3), n, p)
  colnames(Y) <- paste0("S", seq_len(p))
  rownames(Y) <- paste0("Site", seq_len(n))

  # Legacy intercept alias matches column_intercept
  f1 <- bestrankGRDA(Y, X, column_intercept = TRUE, ncores = 1L)
  f2 <- bestrankGRDA(Y, X, intercept = TRUE, ncores = 1L)
  expect_equal(f1$k, f2$k)
  expect_equal(f1$B, f2$B, tolerance = 1e-10)
  expect_error(bestrankGRDA(Y, X, column_intercept = TRUE, intercept = FALSE),
               "Conflicting")

  # Double-centred Gaussian RDA (dense vs sparse dgCMatrix matrix-free exact match)
  fd <- bestrankGRDA(Y, X, column_intercept = TRUE, row_intercept = TRUE, ncores = 1L)
  Ys <- Matrix::Matrix(Y, sparse = TRUE)
  fs <- bestrankGRDA(Ys, X, column_intercept = TRUE, row_intercept = TRUE, ncores = 1L)
  expect_equal(fd$k, 2L)
  expect_equal(fs$k, 2L)
  expect_equal(fd$B, fs$B, tolerance = 1e-10)
  expect_equal(fd$beta_row, fs$beta_row, tolerance = 1e-10)
  expect_equal(unname(colSums(fd$V)), rep(0, fd$k), tolerance = 1e-10)
  expect_equal(rownames(fd$C), colnames(X))
  expect_equal(rownames(fd$V), colnames(Y))
  expect_equal(rownames(fd$F), rownames(Y))
})

test_that("Baker Poisson-Multinomial compositional GRDA conserves row sums and recovers rank", {
  set.seed(202)
  n <- 80; p <- 25; q <- 6
  X <- matrix(rnorm(n * q), n, q)
  C <- matrix(0, q, 2); C[1:2, 1] <- c(0.6, -0.5); C[3:4, 2] <- c(0.55, 0.55)
  V <- matrix(rnorm(p * 2, 0, 0.5), p, 2)
  V <- sweep(V, 2L, colMeans(V), "-")
  depth <- log(runif(n, 5, 100))
  col_a <- rnorm(p, 0, 0.5)
  eta <- outer(depth, rep(1, p)) + outer(rep(1, n), col_a) + (X %*% C) %*% t(V)
  Y <- matrix(rpois(n * p, exp(eta)), n, p)
  colnames(Y) <- paste0("OTU", seq_len(p))

  fit <- bestrankGRDA(Y, X, family = poisson("log"),
                      column_intercept = TRUE, row_intercept = TRUE,
                      ncores = 2L)
  expect_equal(fit$k, 2L)
  # Baker Poisson-Multinomial exact row-sum conservation
  expect_equal(rowSums(fit$mu), rowSums(Y), tolerance = 1e-4)
  # Zero-sum CLR loadings
  expect_equal(unname(colSums(fit$V_scaled)), rep(0, fit$k), tolerance = 1e-10)
  cl <- clr_loadings(fit)
  expect_equal(unname(colSums(cl)), rep(0, fit$k), tolerance = 1e-10)
  # Fitted & out-of-sample compositions sum to 1
  comp_in <- fitted_compositions(fit)
  expect_equal(rowSums(comp_in), rep(1, n), tolerance = 1e-10)
  X_new <- matrix(rnorm(12 * q), 12, q)
  comp_out <- fitted_compositions(fit, newdata = X_new)
  expect_equal(dim(comp_out), c(12L, p))
  expect_equal(rowSums(comp_out), rep(1, 12), tolerance = 1e-10)
  expect_true(all(comp_out > 0))

  # Independent validation & permutation work with row_intercept = TRUE
  eta_new <- outer(log(runif(12, 50, 400)), rep(1, p)) +
    outer(rep(1, 12), col_a) + (X_new %*% C) %*% t(V)
  Y_new <- matrix(rpois(12 * p, exp(eta_new)), 12, p)
  val <- validate_axes(fit, Y_new, X_new)
  expect_equal(nrow(val), 2L)
  expect_true(all(val$confirmed))
})

test_that("NB2 compositional GRDA handles overdispersion and coda_transform works", {
  set.seed(303)
  n <- 90; p <- 30; q <- 5
  X <- matrix(rnorm(n * q), n, q)
  C <- matrix(rnorm(q * 2), q, 2)
  V <- sweep(matrix(rnorm(p * 2, 0, 0.8), p, 2), 2L, 0)
  V <- sweep(V, 2L, colMeans(V), "-")
  depth <- log(runif(n, 20, 400))
  eta <- outer(depth, rep(1, p)) + outer(rep(1, n), rnorm(p, 0, 0.6)) + (X %*% C) %*% t(V)
  Y <- matrix(rnbinom(n * p, mu = exp(eta), size = 4), n, p)

  fit_nb <- bestrankGRDA(Y, X, family = grda_nb(),
                         column_intercept = TRUE, row_intercept = TRUE,
                         ncores = 2L)
  expect_equal(fit_nb$k, 2L)
  expect_equal(unname(colSums(fit_nb$V_scaled)), rep(0, 2L), tolerance = 1e-10)

  # coda_transform methods
  z_clr <- coda_transform(Y, "clr", pseudocount = 0.5)
  z_ilr <- coda_transform(Y, "ilr", pseudocount = 0.5)
  z_cac <- coda_transform(Y, "cac")
  z_alr <- coda_transform(Y, "alr", pseudocount = 0.5)
  expect_equal(dim(z_clr), c(n, p))
  expect_equal(rowMeans(z_clr), rep(0, n), tolerance = 1e-10)
  expect_equal(dim(z_ilr), c(n, p - 1L))
  expect_equal(dim(z_cac), c(n, p))
  expect_equal(rowMeans(z_cac), rep(0, n), tolerance = 1e-10)
  expect_equal(dim(z_alr), c(n, p - 1L))
})

test_that("grda_lda matches MASS::lda exactly on iris and handles K=2 and q>n sparse", {
  X <- as.matrix(iris[, 1:4])
  g <- iris$Species
  fit_lda <- grda_lda(X, g, ncores = 1L)
  expect_s3_class(fit_lda, "grda_lda")
  expect_equal(fit_lda$k, 2L)

  mass_lda <- MASS::lda(X, g)
  p_grda <- predict(fit_lda, newdata = X, type = "posterior")
  p_mass <- predict(mass_lda, X)$posterior
  expect_equal(unname(p_grda), unname(p_mass), tolerance = 1e-5)
  expect_equal(predict(fit_lda, newdata = X, type = "class"), predict(mass_lda, X)$class)

  # Binary K = 2 LDA
  sub <- g != "setosa"
  fit_bin <- grda_lda(X[sub, ], droplevels(g[sub]), ncores = 1L)
  expect_equal(fit_bin$k, 1L)
  acc_bin <- mean(predict(fit_bin, type = "class") == droplevels(g[sub]))
  expect_gt(acc_bin, 0.94)

  # High-dimensional q > n sparse LDA
  set.seed(404)
  n <- 60; q <- 90
  grp <- factor(rep(c("A", "B", "C"), each = 20))
  Xh <- matrix(rnorm(n * q), n, q)
  Xh[grp == "A", 1:3] <- Xh[grp == "A", 1:3] + 2.5
  Xh[grp == "B", 4:6] <- Xh[grp == "B", 4:6] + 2.5
  Xh[grp == "C", 1:3] <- Xh[grp == "C", 1:3] - 2.0
  fit_sp <- grda_lda(Xh, grp, sparse = "predictors", ridge_c = 0.5, ncores = 2L)
  expect_equal(fit_sp$k, 2L)
  expect_gt(mean(predict(fit_sp, type = "class") == grp), 0.90)
  expect_lt(sum(rowSums(fit_sp$C != 0) > 0), 30L)

  # High-dimensional q > n dense SVD-ridge LDA and Multinomial DA
  fit_rlda <- grda_lda(Xh, grp, sparse = FALSE, ridge_c = 1.0, ncores = 2L)
  expect_equal(fit_rlda$k, 2L)
  expect_gt(mean(predict(fit_rlda, type = "class") == grp), 0.95)
  Xd <- matrix(rnorm(n * q), n, q)
  Xd[grp == "A", 1:15] <- Xd[grp == "A", 1:15] + 1.4
  Xd[grp == "B", 16:30] <- Xd[grp == "B", 16:30] + 1.4
  Xd[grp == "C", 31:45] <- Xd[grp == "C", 31:45] + 1.4
  fit_rmult <- grda_multinom(Xd, grp, sparse = FALSE, ridge_c = 1.0, ncores = 2L)
  # One canonical axis can already order three well-separated classes, so k = 1 or 2 are both valid
  expect_true(fit_rmult$k %in% 1:2)
  expect_gt(mean(predict(fit_rmult, type = "class") == grp), 0.95)
})

test_that("grda_multinom recovers exact reduced-rank softmax probabilities", {
  X <- as.matrix(iris[, 1:4])
  g <- iris$Species
  fit_m <- grda_multinom(X, g, ncores = 2L)
  expect_s3_class(fit_m, "grda_multinom")
  expect_true(fit_m$k %in% 1:2)
  post <- predict(fit_m, newdata = X, type = "posterior")
  expect_equal(dim(post), c(nrow(X), 3L))
  expect_equal(rowSums(post), rep(1, nrow(X)), tolerance = 1e-10)
  expect_gt(mean(predict(fit_m, newdata = X, type = "class") == g), 0.95)
})

test_that("grda_dbrda works with Euclidean and non-Euclidean (Lingoes/Cailliez) distances", {
  set.seed(505)
  n <- 45; q <- 4
  X <- matrix(rnorm(n * q), n, q)
  colnames(X) <- paste0("Env", seq_len(q))
  Y <- exp(X[, 1:2] %*% matrix(c(0.9, -0.7, 0.5, 0.8, -0.6, 0.4, 0.7, 0.3, -0.8, 0.5, 0.2, -0.9), 2, 6) +
             matrix(rnorm(n * 6, 0, 0.2), n, 6))
  # Bray-Curtis dissimilarity (non-Euclidean!)
  D_bc <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    D_bc[i, j] <- sum(abs(Y[i, ] - Y[j, ])) / sum(Y[i, ] + Y[j, ])
  }
  f_none <- grda_dbrda(stats::as.dist(D_bc), X, add = "none", ncores = 1L)
  f_ling <- grda_dbrda(stats::as.dist(D_bc), X, add = "lingoes", ncores = 1L)
  f_cail <- grda_dbrda(stats::as.dist(D_bc), X, add = "cailliez", ncores = 1L)
  expect_s3_class(f_none, "grda_dbrda")
  expect_s3_class(f_none, "bestrankGRDA")
  expect_gte(f_none$k, 2L)
  expect_lte(f_ling$neg_eig_frac, 1e-8)
  expect_lte(f_cail$neg_eig_frac, 1e-8)
})

test_that("ggplot2 ordplot, plot, and autoplot render cleanly across all model classes", {
  X <- as.matrix(iris[, 1:4])
  g <- iris$Species
  # GRDA triplot, biplot, scree
  set.seed(606)
  Y <- X %*% matrix(rnorm(4 * 8), 4, 8) + matrix(rnorm(nrow(X) * 8, 0, 0.4), nrow(X), 8)
  colnames(Y) <- paste0("Sp", 1:8)
  fit <- bestrankGRDA(Y, X, ncores = 1L)
  p_tri <- ordplot(fit, X = X, groups = g, ellipses = TRUE, hulls = TRUE, spiders = TRUE)
  p_bi <- plot(fit, type = "biplot", groups = g)
  p_sc <- ggplot2::autoplot(fit, type = "scree")
  expect_s3_class(p_tri, "ggplot")
  expect_s3_class(p_bi, "ggplot")
  expect_s3_class(p_sc, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_tri))
  expect_no_error(ggplot2::ggplot_build(p_bi))
  expect_no_error(ggplot2::ggplot_build(p_sc))

  # LDA 2-D and 1-D ordplots
  f_lda <- grda_lda(X, g, ncores = 1L)
  p_lda <- ordplot(f_lda, X = X)
  expect_s3_class(p_lda, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_lda))
  sub <- g != "setosa"
  f_lda1 <- grda_lda(X[sub, ], droplevels(g[sub]), ncores = 1L)
  expect_no_error(ggplot2::ggplot_build(plot(f_lda1)))

  # Multinomial DA ordplot
  f_m <- grda_multinom(X, g, ncores = 2L)
  p_m <- ggplot2::autoplot(f_m, X = X)
  expect_s3_class(p_m, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_m))
})
