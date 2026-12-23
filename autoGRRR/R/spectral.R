# Matrix-free exact Gaussian RDA / Partial RDA / Correlation RDA.
# Supports BOTH dense matrix and sparse Matrix::dgCMatrix for Y and X
# without EVER densifying a sparse response matrix Y.

# Orthonormal basis for [1, W_cond] and residualised predictor matrix X_perp.
.prepare_designs <- function(X, W_cond, n, intercept, scale_X) {
  X_is_sparse <- inherits(X, "sparseMatrix")
  if (X_is_sparse) {
    if (!inherits(X, "dgCMatrix")) X <- methods::as(X, "dgCMatrix")
    X_mat <- as.matrix(X) # q is typically moderate; kept exact for QR / standardisation
  } else {
    X_mat <- as.matrix(X)
    storage.mode(X_mat) <- "double"
  }
  q <- ncol(X_mat)
  stopifnot(nrow(X_mat) == n, q >= 1L, all(is.finite(X_mat)))

  # Standardise predictors X (column mean 0, SD 1 if scale_X = TRUE)
  x_center <- if (intercept) colMeans(X_mat) else rep(0, q)
  Xc <- sweep(X_mat, 2L, x_center, "-")
  if (scale_X) {
    x_sd <- sqrt(colSums(Xc^2) / max(1, n - as.integer(intercept)))
    active_x <- is.finite(x_sd) & x_sd > 1e-12
    x_scale <- ifelse(active_x, x_sd, 1)
    Xs <- sweep(Xc, 2L, ifelse(active_x, 1 / x_scale, 0), "*")
  } else {
    x_scale <- rep(1, q)
    Xs <- Xc
  }

  # Conditioning basis Q_W spanning [1 (if intercept), W_cond]
  if (!is.null(W_cond)) {
    Wm <- as.matrix(W_cond)
    storage.mode(Wm) <- "double"
    stopifnot(nrow(Wm) == n, all(is.finite(Wm)))
    r_raw <- ncol(Wm)
  } else {
    Wm <- matrix(0, n, 0L)
    r_raw <- 0L
  }
  W_full <- if (intercept) cbind(rep(1, n), Wm) else Wm
  if (ncol(W_full) > 0L) {
    sv_w <- svd(W_full)
    keep_w <- sv_w$d > 1e-10 * max(1, sv_w$d[1L])
    Q_W <- sv_w$u[, keep_w, drop = FALSE]
  } else {
    Q_W <- matrix(0, n, 0L)
  }
  r_eff <- ncol(Q_W)
  # Separate orthonormal basis for W_cond orthogonal to 1 (for coefficient back-mapping)
  if (r_raw > 0L) {
    Wc_only <- if (intercept) sweep(Wm, 2L, colMeans(Wm), "-") else Wm
    qr_wc <- qr(Wc_only)
    rk_wc <- qr_wc$rank
    Q_Wc <- if (rk_wc > 0L) qr.Q(qr_wc)[, seq_len(rk_wc), drop = FALSE] else matrix(0, n, 0L)
  } else {
    Q_Wc <- matrix(0, n, 0L)
  }

  # Project Xs orthogonally to Q_W -> X_perp
  X_perp <- if (r_eff > 0L) Xs - Q_W %*% crossprod(Q_W, Xs) else Xs

  # Compact SVD of X_perp gives exact orthonormal basis Q_X (n x q_eff)
  # and minimum-norm back-mapping T_X (q x q_eff) such that X_perp %*% T_X = Q_X
  sv_x <- svd(X_perp)
  keep_x <- sv_x$d > 1e-10 * max(1, sv_x$d[1L])
  q_eff <- sum(keep_x)
  if (q_eff == 0L) stop("Predictor matrix X has zero residual rank after conditioning.")
  Q_X <- sv_x$u[, keep_x, drop = FALSE]
  d_X <- sv_x$d[keep_x]
  V_X <- sv_x$v[, keep_x, drop = FALSE]
  T_X <- sweep(V_X, 2L, d_X, "/")

  list(
    X_raw = X_mat, X_std = Xs, X_perp = X_perp,
    x_center = x_center, x_scale = x_scale,
    W_raw = Wm, Q_W = Q_W, Q_Wc = Q_Wc, r_eff = r_eff, r_raw = r_raw,
    Q_X = Q_X, d_X = d_X, V_X = V_X, T_X = T_X, q = q, q_eff = q_eff,
    n_eff = n - r_eff
  )
}

# Matrix-free projection A' Y for dense or sparse dgCMatrix Y
.crossprod_Y <- function(A, Y) {
  if (inherits(Y, "sparseMatrix")) {
    as.matrix(Matrix::crossprod(A, Y))
  } else {
    crossprod(A, Y)
  }
}

.spectral_grda <- function(Y, des, max_rank, dispersion, ic, alpha, scale_Y,
                           column_intercept, row_intercept, ridge_c, null_draws,
                           materialize, ncores) {
  n <- nrow(Y); p <- ncol(Y)
  thin <- inherits(Y, "sparseMatrix")
  q_eff <- des$q_eff
  r_eff <- des$r_eff
  p_eff <- if (row_intercept) max(1L, p - 1L) else p
  use_ridge <- !is.null(ridge_c) && is.finite(ridge_c) && ridge_c > 0
  if (use_ridge) {
    lam <- as.numeric(ridge_c) * mean(des$d_X^2)
    w_r <- des$d_X / sqrt(des$d_X^2 + lam)
    q_df <- sum(des$d_X^2 / (des$d_X^2 + lam))
  } else {
    lam <- 0
    w_r <- rep(1, q_eff)
    q_df <- as.numeric(q_eff)
  }

  # 1. Matrix-free nuisance projection N_W = Q_W' Y (r_eff x p) and column SSQ
  N_W <- if (r_eff > 0L) .crossprod_Y(des$Q_W, Y) else matrix(0, 0L, p)
  col_ssq_raw <- if (thin) {
    grda_sparse_col_ssq(Y@x, Y@p, p, as.integer(ncores))
  } else {
    colSums(Y * Y)
  }
  col_ssq_nuis <- if (r_eff > 0L) colSums(N_W * N_W) else rep(0, p)
  col_ssq_res0 <- pmax(0, col_ssq_raw - col_ssq_nuis)

  # Optional column standardisation (correlation RDA, matrix-free!)
  if (scale_Y) {
    df_sc <- max(1, n - r_eff)
    y_sd <- sqrt(col_ssq_res0 / df_sc)
    active_y <- is.finite(y_sd) & y_sd > 1e-12
    y_scale <- ifelse(active_y, y_sd, 1)
    inv_y <- ifelse(active_y, 1 / y_scale, 0)
  } else {
    y_scale <- rep(1, p)
    inv_y <- rep(1, p)
  }

  # 2. Matrix-free constrained projection M = diag(w_r) Q_X' Y diag(inv_y) (q_eff x p!)
  M <- .crossprod_Y(des$Q_X, Y)
  if (scale_Y) M <- sweep(M, 2L, inv_y, "*")
  if (use_ridge) M <- sweep(M, 1L, w_r, "*")

  # Total residual SSQ after conditioning [1, W] (on scaled Y scale)
  ssq_null <- sum(col_ssq_res0 * (inv_y^2))

  # Optional matrix-free row intercept projection (double-centring on Y)
  if (row_intercept) {
    r_mean <- if (thin) as.numeric(Matrix::rowSums(Y)) / p else rowMeans(Y)
    beta_row <- if (r_eff > 0L) r_mean - as.numeric(des$Q_W %*% crossprod(des$Q_W, r_mean)) else r_mean
    ssq_null <- max(0, ssq_null - p * sum(beta_row^2))
    M <- M - rowMeans(M)
  } else {
    beta_row <- rep(0, n)
  }

  ssq_constrained <- sum(M * M)
  ssq_orth <- max(0, ssq_null - ssq_constrained)

  # 3. Orthogonal residual on the unregularised path. Ridge replaces
  # the projection by a smoother, so the resulting scale is approximate.
  df_orth <- (n - r_eff - q_df) * p_eff
  if (is.null(dispersion)) {
    if (n - r_eff - q_df >= 5 && ssq_orth > 0) {
      phi <- max(1e-12, ssq_orth / df_orth)
      disp_method <- if (use_ridge) "ridge orthogonal residual" else "orthogonal residual"
    } else {
      # High-dimensional q ~ n: use Gavish-Donoho median singular value of M
      sv_m <- svd(M, nu = 0L, nv = 0L)$d[seq_len(min(q_eff, p_eff))]
      a_m <- min(q_df, p_eff); b_m <- max(q_df, p_eff)
      phi <- max(1e-12, (stats::median(sv_m)^2) / (b_m * .mp_median(a_m / b_m)))
      disp_method <- "spectral median"
    }
  } else {
    phi <- dispersion
    disp_method <- "fixed"
  }

  # The residual variance has a chi-square pivot only in the unscaled,
  # unregularised model. Other plug-in calibrations remain approximate.
  scale_df <- if (!use_ridge && !scale_Y && disp_method == "orthogonal residual")
    df_orth else Inf
  # 4. Singular values of the projected q_eff x p matrix M
  rmax <- min(max_rank, q_eff, p_eff)
  sv <- if (rmax < min(q_eff, p) && min(q_eff, p) > 40L && requireNamespace("RSpectra", quietly = TRUE)) {
    tryCatch(RSpectra::svds(M, k = rmax, nu = rmax, nv = rmax), error = function(e) svd(M, nu = rmax, nv = rmax))
  } else {
    svd(M, nu = rmax, nv = rmax)
  }
  d_all <- sv$d[seq_len(rmax)]
  s2_all <- (d_all^2) / phi

  # Optional finite-sample bidiagonal Wishart calibration
  w_thr <- NULL
  w_draws <- numeric(0)
  if (null_draws > 0L) {
    wt <- grda_wishart_threshold(max(1L, as.integer(round(q_df))), p_eff, alpha = alpha,
                                 draws = as.integer(null_draws),
                                 seed = as.integer(sample.int(1e7L, 1L)), ncores = ncores, scale_df = scale_df)
    w_thr <- wt$threshold
    w_draws <- wt$draws
  }

  # 5. Compare every rank on the projected spectral path 0..rmax
  if (ic %in% c("prediction", "support")) {
    cal_all <- grda_component_price(q_df, p_eff, s2_all, ic, 1, 1, 0, alpha,
                                    wishart_threshold = w_thr, scale_df = scale_df)
    pen_each <- cal_all$component
  } else if (ic == "bic") {
    pen_each <- rep((q_df + p_eff - 1) * log(n * p), rmax)
  } else {
    pen_each <- rep(max(q_df, p_eff) * log(max(2, min(q_df, p_eff))), rmax)
  }

  # Evaluate global GIC for k = 0..rmax
  loss_0 <- ssq_null / phi
  loss_path <- c(loss_0, pmax(0, loss_0 - cumsum(s2_all)))
  pen_path <- c(0, cumsum(pen_each))
  gic_path <- loss_path + pen_path
  k_hat <- which.min(gic_path) - 1L
  trace <- data.frame(k = 0:rmax, loss = loss_path, penalty = pen_path, gic = gic_path)

  # 6. Recover canonical weights C (in standardised X), LC scores F = X_perp C_std, loadings V
  if (k_hat > 0L) {
    U_k <- sv$u[, seq_len(k_hat), drop = FALSE]
    V_k <- sv$v[, seq_len(k_hat), drop = FALSE]
    d_k <- d_all[seq_len(k_hat)]
    if (use_ridge) {
      F_k <- des$Q_X %*% sweep(U_k, 1L, w_r, "*")
      C_std <- des$V_X %*% sweep(U_k, 1L, 1 / sqrt(des$d_X^2 + lam), "*")
    } else {
      F_k <- des$Q_X %*% U_k
      C_std <- des$T_X %*% U_k
    }
    V_orig <- sweep(V_k, 1L, y_scale, "*")
    V_scaled <- sweep(V_orig, 2L, d_k, "*")
    sh_w <- .gd_shrink_weights(s2_all[seq_len(k_hat)], q_df, p_eff)
    cal_kept <- if (ic %in% c("prediction", "support")) cal_all[seq_len(k_hat), , drop = FALSE] else NULL
  } else {
    F_k <- matrix(0, n, 0L)
    C_std <- matrix(0, des$q, 0L)
    V_k <- matrix(0, p, 0L)
    V_orig <- matrix(0, p, 0L)
    V_scaled <- matrix(0, p, 0L)
    d_k <- numeric(0)
    sh_w <- numeric(0)
    cal_kept <- NULL
  }

  # Recover exact response intercepts alpha & conditioning slopes Gamma (in original Y units)
  # Solve [1, W_raw] %*% [alpha'; Gamma'] = Q_W %*% N_W
  if (r_eff > 0L) {
    W_full_orig <- if (column_intercept) cbind(rep(1, n), des$W_raw) else des$W_raw
    sv_wo <- svd(W_full_orig)
    kw <- sv_wo$d > 1e-10 * max(1, sv_wo$d[1L])
    pinv_W <- sweep(sv_wo$v[, kw, drop = FALSE], 2L, sv_wo$d[kw], "/") %*% crossprod(sv_wo$u[, kw, drop = FALSE], des$Q_W)
    coef_nuis <- pinv_W %*% N_W # (column_intercept + r_raw) x p
    if (column_intercept) {
      alpha_vec <- as.numeric(coef_nuis[1L, ])
      Gamma_mat <- if (des$r_raw > 0L) t(coef_nuis[-1L, , drop = FALSE]) else matrix(0, p, 0L)
    } else {
      alpha_vec <- rep(0, p)
      Gamma_mat <- if (des$r_raw > 0L) t(coef_nuis) else matrix(0, p, 0L)
    }
  } else {
    alpha_vec <- rep(0, p)
    Gamma_mat <- matrix(0, p, des$r_raw)
  }

  # Carry the fitted projection of the predictor columns to new observations.
  beta_XW <- if (r_eff > 0L) pinv_W %*% crossprod(des$Q_W, des$X_std) else matrix(0, 0L, des$q)

  # Map C back to original X units: C_orig = diag(1 / x_scale) %*% C_std
  C_orig <- sweep(C_std, 1L, des$x_scale, "/")
  B_coef <- if (k_hat > 0L) tcrossprod(C_orig, V_scaled) else matrix(0, des$q, p)

  eta_mat <- if (materialize) {
    out <- matrix(rep(alpha_vec, each = n), n, p)
    if (row_intercept) out <- out + matrix(beta_row, n, p)
    if (des$r_raw > 0L) out <- out + tcrossprod(des$W_raw, Gamma_mat)
    if (k_hat > 0L) out <- out + tcrossprod(F_k, V_scaled)
    out
  } else NULL

  list(
    k = as.integer(k_hat),
    d = d_k,
    C = C_orig,
    C_std = C_std,
    V = V_orig,
    V_scaled = V_scaled,
    F = F_k,
    B = B_coef,
    alpha = alpha_vec,
    beta_row = beta_row,
    Gamma = Gamma_mat,
    shrink_weights = sh_w,
    x_center = des$x_center,
    x_scale = des$x_scale,
    y_scale = y_scale,
    scale_Y = scale_Y,
    beta_XW = beta_XW,
    column_intercept = column_intercept,
    row_intercept = row_intercept,
    intercept = column_intercept,
    q = des$q, q_eff = q_eff, p_eff = p_eff, r_raw = des$r_raw, r_eff = r_eff,
    n = n, p = p,
    loss = loss_path[k_hat + 1L],
    penalty = pen_path[k_hat + 1L],
    gic = gic_path[k_hat + 1L],
    constrained_var_frac = if (ssq_null > 0) ssq_constrained / ssq_null else 0,
    explained_var_frac = if (ssq_null > 0 && k_hat > 0L) sum(d_k^2) / ssq_null else 0,
    axis_var_frac = if (ssq_null > 0 && k_hat > 0L) (d_k^2) / ssq_null else numeric(0),
    calibration = cal_kept,
    trace = trace,
    dispersion = phi,
    phi_vec = rep(phi, p),
    dispersion_method = disp_method,
    wishart_draws = w_draws,
    scale_df = scale_df,
    cap_reached = (k_hat >= rmax && rmax < min(q_eff, p_eff)),
    solver = if (thin) "matrix-free sparse spectral RDA" else if (use_ridge) "ridge spectral RDA" else "exact spectral RDA",
    sparse_input_Y = thin,
    eta = eta_mat,
    mu = eta_mat
  )
}
