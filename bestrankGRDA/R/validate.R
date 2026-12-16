#' Independent held-out likelihood-ratio tests for canonical GRDA axes
#'
#' Evaluates each retained canonical axis on an independent held-out dataset
#' \code{(Y_new, X_new)} (and optional conditioning matrix \code{W_new}),
#' computing the exact out-of-sample scaled deviance increase upon deleting
#' axis \eqn{d}, with Holm-adjusted \eqn{p}-values free of post-selection bias.
#'
#' @param object A fitted \code{bestrankGRDA} object.
#' @param Y_new Held-out numeric or sparse \code{Matrix::dgCMatrix} response
#'   matrix (\code{n_new x p}). Missing entries (\code{NA}) are ignored.
#' @param X_new Held-out predictor matrix (\code{n_new x q}).
#' @param W_new Optional held-out conditioning matrix (\code{n_new x r}) when
#'   the model was fitted with \code{W}.
#' @param trials Optional binomial trial totals for \code{Y_new}.
#' @param offset Optional offset for \code{Y_new}.
#' @param alpha Significance level for Holm-adjusted confirmation flags.
#' @return Data frame with \code{axis}, \code{deviance_drop}, \code{df},
#'   \code{p_value}, \code{p_holm}, and \code{confirmed}.
#' @export
validate_axes <- function(object, Y_new, X_new, W_new = NULL, trials = NULL,
                          offset = NULL, alpha = 0.05) {
  stopifnot(inherits(object, "bestrankGRDA"))
  k <- object$k
  if (k == 0L) {
    return(data.frame(axis = integer(0), deviance_drop = numeric(0),
                      df = numeric(0), p_value = numeric(0),
                      p_holm = numeric(0), confirmed = logical(0)))
  }
  if (inherits(Y_new, "sparseMatrix")) Y_new <- as.matrix(Y_new)
  Y_new <- as.matrix(Y_new); storage.mode(Y_new) <- "double"
  n_new <- nrow(Y_new); p <- ncol(Y_new)
  stopifnot(p == object$p)
  obs <- !is.na(Y_new)
  tr <- if (is.null(trials)) 1 else trials
  w_mat <- if (length(tr) == 1L) matrix(as.numeric(tr), n_new, p) else as.matrix(tr)
  w_mat[!obs] <- 0

  eta_full <- predict.bestrankGRDA(object, newdata = X_new, W_new = W_new,
                                   offset_new = offset, type = "link")
  F_new <- .compute_new_scores(object, X_new, W_new)
  f <- object$family
  phi_vec <- object$phi_vec
  is_nb <- grepl("^negative binomial", tolower(f$family))
  theta_vec <- if (is_nb) object$theta_vec else rep(1, p)
  profile_row <- isTRUE(object$row_intercept)

  profile_eta <- function(eta_m) {
    if (!profile_row) return(eta_m)
    if (f$family == "gaussian" && f$link == "identity") {
      # Exact weighted row-intercept profiling
      res <- ifelse(obs, Y_new - eta_m, 0)
      wt <- ifelse(obs, sweep(w_mat, 2L, phi_vec, "/"), 0)
      shift <- rowSums(wt * res) / pmax(1e-12, rowSums(wt))
      return(eta_m + matrix(shift, n_new, p))
    }
    if (f$link == "log" && f$family %in% c("poisson", "quasipoisson")) {
      # Exact Baker closed-form row profiling for Poisson / Multinomial
      wt <- ifelse(obs, sweep(w_mat, 2L, phi_vec, "/"), 0)
      sy <- rowSums(wt * ifelse(obs, Y_new, 0))
      smu <- rowSums(wt * exp(pmin(30, pmax(-30, eta_m))))
      shift <- ifelse(sy > 0 & smu > 0, log(sy / smu), 0)
      return(eta_m + matrix(shift, n_new, p))
    }
    # 3 safeguarded Newton steps for general EDF row intercepts (NB2, Gamma, etc.)
    em <- eta_m
    for (it in 1:4) {
      mu_m <- matrix(f$linkinv(c(em)), n_new, p)
      dm <- matrix(f$mu.eta(c(em)), n_new, p)
      vm <- if (is_nb) mu_m * (1 + sweep(mu_m, 2L, theta_vec, "/")) else matrix(f$variance(c(mu_m)), n_new, p)
      wt <- ifelse(obs, sweep(w_mat, 2L, phi_vec, "/") * dm / pmax(1e-12, vm), 0)
      g <- rowSums(wt * ifelse(obs, Y_new - mu_m, 0))
      h <- rowSums(wt * dm)
      st <- ifelse(h > 0, pmax(-1.5, pmin(1.5, g / h)), 0)
      em <- em + matrix(st, n_new, p)
      if (max(abs(st)) < 1e-6) break
    }
    em
  }

  dev_fn <- function(eta_m) {
    eta_p <- profile_eta(eta_m)
    mu_m <- matrix(f$linkinv(c(eta_p)), n_new, p)
    tot <- 0
    for (j in seq_len(p)) {
      oj <- obs[, j]
      if (!any(oj)) next
      if (is_nb) {
        yj <- Y_new[oj, j]; mj <- mu_m[oj, j]; wj <- w_mat[oj, j]; th <- theta_vec[j]
        t1 <- ifelse(yj > 0, yj * log(yj / mj), 0)
        tot <- tot + sum(wj * 2 * (t1 - (yj + th) * log1p((yj - mj) / (mj + th)))) / phi_vec[j]
      } else {
        tot <- tot + sum(f$dev.resids(Y_new[oj, j], mu_m[oj, j], w_mat[oj, j])) / phi_vec[j]
      }
    }
    tot
  }

  loss_full <- dev_fn(eta_full)
  drops <- numeric(k)
  for (d in seq_len(k)) {
    term <- tcrossprod(F_new[, d], object$V_scaled[, d])
    drops[d] <- max(0, dev_fn(eta_full - term) - loss_full)
  }
  pvals <- stats::pchisq(drops, df = 1, lower.tail = FALSE)
  pholm <- stats::p.adjust(pvals, method = "holm")
  data.frame(
    axis = seq_len(k),
    deviance_drop = drops,
    df = rep(1, k),
    p_value = pvals,
    p_holm = pholm,
    confirmed = pholm <= alpha
  )
}

#' Freedman--Lane permutation test for constrained GRDA axes
#'
#' Tests the global constrained effect and individual canonical axes by
#' permuting rows of the residualised predictor matrix \eqn{X_{\perp W}}
#' (Freedman--Lane scheme, matching \code{vegan::anova.cca} on Gaussian RDA
#' and extending it to exponential-family Pearson score matrices).
#'
#' @param object A fitted \code{bestrankGRDA} object.
#' @param Y Training response matrix (dense or sparse \code{Matrix::dgCMatrix}).
#' @param X Training predictor matrix.
#' @param W Optional training conditioning matrix.
#' @param permutations Number of row permutations (default 199).
#' @param seed Optional RNG seed.
#' @return Data frame with \code{axis}, \code{statistic} (squared projected
#'   score singular value), \code{perm_mean}, and \code{p_value}.
#' @export
permute_axes <- function(object, Y, X, W = NULL, permutations = 199L, seed = NULL) {
  stopifnot(inherits(object, "bestrankGRDA"), permutations >= 19L)
  if (!is.null(seed)) set.seed(seed)
  n <- object$n; p <- object$p
  col_int <- if (!is.null(object$column_intercept)) isTRUE(object$column_intercept) else isTRUE(object$intercept)
  row_int <- isTRUE(object$row_intercept)
  des <- .prepare_designs(X, W, n, col_int, scale_X = TRUE)
  # Compute null-model whitened residual score matrix R (n x p)
  if (object$family$family == "gaussian" && object$family$link == "identity" && !isTRUE(object$has_na)) {
    thin <- inherits(Y, "sparseMatrix")
    # Project Y onto Q_X directly (matrix-free on sparse Y!)
    if (thin) {
      Q_W <- des$Q_W
      M_obs <- .crossprod_Y(des$Q_X, Y)
      if (isTRUE(object$scale_Y)) M_obs <- sweep(M_obs, 2L, ifelse(object$y_scale > 0, 1 / object$y_scale, 0), "*")
      if (row_int) M_obs <- M_obs - rowMeans(M_obs)
      sv_obs <- svd(M_obs, nu = 0L, nv = 0L)$d^2
      k_test <- max(1L, object$k)
      k_test <- min(k_test, length(sv_obs))
      stat_obs <- sv_obs[seq_len(k_test)]
      # Permute rows of Q_X (exact Freedman-Lane on residualised predictors, zero densification of Y!)
      perm_stats <- replicate(permutations, {
        idx <- sample.int(n)
        Q_p <- des$Q_X[idx, , drop = FALSE]
        if (ncol(Q_W) > 0L) Q_p <- Q_p - Q_W %*% crossprod(Q_W, Q_p)
        M_p <- .crossprod_Y(Q_p, Y)
        if (isTRUE(object$scale_Y)) M_p <- sweep(M_p, 2L, ifelse(object$y_scale > 0, 1 / object$y_scale, 0), "*")
        if (row_int) M_p <- M_p - rowMeans(M_p)
        svd(M_p, nu = 0L, nv = 0L)$d[seq_len(k_test)]^2
      })
    } else {
      Ym <- as.matrix(Y)
      if (ncol(des$Q_W) > 0L) Ym <- Ym - des$Q_W %*% crossprod(des$Q_W, Ym)
      if (row_int) Ym <- Ym - rowMeans(Ym)
      if (isTRUE(object$scale_Y)) Ym <- sweep(Ym, 2L, ifelse(object$y_scale > 0, 1 / object$y_scale, 0), "*")
      sv_obs <- svd(crossprod(des$Q_X, Ym), nu = 0L, nv = 0L)$d^2
      k_test <- min(max(1L, object$k), length(sv_obs))
      stat_obs <- sv_obs[seq_len(k_test)]
      perm_stats <- replicate(permutations, {
        idx <- sample.int(n)
        svd(crossprod(des$Q_X[idx, , drop = FALSE], Ym), nu = 0L, nv = 0L)$d[seq_len(k_test)]^2
      })
    }
  } else {
    # General EDF: null Pearson residual score matrix R = w*(Y - mu0)/sqrt(phi*V(mu0))
    if (inherits(Y, "sparseMatrix")) Y <- as.matrix(Y)
    Ym <- as.matrix(Y); obs <- !is.na(Ym); Ym[!obs] <- 0
    eta0 <- matrix(rep(object$alpha, each = n), n, p)
    if (row_int && !is.null(object$beta_row)) eta0 <- eta0 + matrix(object$beta_row, n, p)
    if (ncol(object$Gamma) > 0L && !is.null(W)) {
      eta0 <- eta0 + tcrossprod(as.matrix(W), object$Gamma)
    }
    if (length(object$offset) == 1L) eta0 <- eta0 + object$offset else eta0 <- eta0 + object$offset
    mu0 <- matrix(object$family$linkinv(c(eta0)), n, p)
    d0 <- matrix(object$family$mu.eta(c(eta0)), n, p)
    v0 <- if (grepl("^negative binomial", tolower(object$family$family))) {
      mu0 * (1 + sweep(mu0, 2L, object$theta_vec, "/"))
    } else {
      matrix(object$family$variance(c(mu0)), n, p)
    }
    R <- ifelse(obs, (Ym - mu0) * d0 / sqrt(pmax(1e-12, sweep(v0, 2L, object$phi_vec, "*"))), 0)
    sv_obs <- svd(crossprod(des$Q_X, R), nu = 0L, nv = 0L)$d^2
    k_test <- min(max(1L, object$k), length(sv_obs))
    stat_obs <- sv_obs[seq_len(k_test)]
    perm_stats <- replicate(permutations, {
      idx <- sample.int(n)
      svd(crossprod(des$Q_X[idx, , drop = FALSE], R), nu = 0L, nv = 0L)$d[seq_len(k_test)]^2
    })
  }
  if (!is.matrix(perm_stats)) perm_stats <- matrix(perm_stats, nrow = 1L)
  pvals <- vapply(seq_len(k_test), function(d) (1 + sum(perm_stats[d, ] >= stat_obs[d])) / (permutations + 1), 0.)
  data.frame(
    axis = seq_len(k_test),
    statistic = stat_obs,
    perm_mean = rowMeans(perm_stats),
    p_value = pvals
  )
}
