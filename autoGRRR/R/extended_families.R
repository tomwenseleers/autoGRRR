#' Extended Harmonised Noise Families for autoGRRR
#'
#' Harmonises \pkg{autoGRRR} with the broader \pkg{auto}-suite by adding:
#' \itemize{
#'   \item \code{grda_zip()}: Zero-Inflated Poisson constrained ordination /
#'     reduced-rank regression via exact structural-zero EM wrapping compiled
#'     OpenMP \code{grda_sweep_cpp}.
#'   \item \code{grda_zinb()}: Zero-Inflated Negative Binomial constrained
#'     ordination (fixed or automatic \eqn{\theta}; ideal for scRNA-seq
#'     perturbation and ecological zero-inflated species counts).
#'   \item \code{grda_dm()}: Overdispersed Dirichlet-Multinomial constrained
#'     compositional ordination (microbiome / metagenomics without pseudocounts)
#'     via exact Chinese-Restaurant-Table (CRT) Poisson Majorisation--Minimisation.
#'   \item \code{grda_student_t()}: Outlier-robust Student-\eqn{t} reduced-rank
#'     regression via exact scale-mixture EM.
#' }
#'
#' @param theta Positive NB2 size parameter for \code{grda_zinb()}, or
#'   \code{NULL} to estimate automatically.
#' @param link Link function (default \code{"log"}).
#' @param df Student-\eqn{t} degrees of freedom \eqn{\nu > 1.5} (default \code{4}).
#' @return A tagged family object accepted by \code{\link{grrr}} / \code{\link{grda}}.
#' @examples
#' set.seed(1)
#' n <- 80; q <- 5; p <- 16
#' X <- matrix(rnorm(n * q), n, q)
#' eta <- (X %*% matrix(rnorm(q * 2), q, 2)) %*% t(matrix(rnorm(p * 2, sd = 0.5), p, 2))
#'
#' # 1. Zero-Inflated NB2 & Zero-Inflated Poisson constrained ordination
#' Y_zinb <- matrix(rnbinom(n * p, mu = exp(1.2 + 0.5 * eta), size = 4), n, p)
#' Y_zinb[runif(n * p) < 0.30] <- 0
#' f_z <- grrr(Y_zinb, X, family = grda_zinb(), max_rank = 3, ncores = 1)
#' c(rank = f_z$k, mean_pi0 = round(mean(f_z$pi0), 2))
#'
#' Y_zip <- matrix(rpois(n * p, exp(1.1 + 0.5 * eta)), n, p)
#' Y_zip[runif(n * p) < 0.25] <- 0
#' grrr(Y_zip, X, family = grda_zip(), max_rank = 3, ncores = 1)$k
#'
#' # 2. Overdispersed Dirichlet-Multinomial constrained microbiome ordination
#' A <- exp(0.8 + 0.5 * eta)
#' Y_dm <- t(apply(A, 1, function(a) { g <- rgamma(p, a, 1); rmultinom(1, 400, g / sum(g)) }))
#' f_dm <- grrr(Y_dm, X, family = grda_dm(), max_rank = 3, ncores = 1)
#' c(dm_rank = f_dm$k, max_rowsum_err = max(abs(rowSums(f_dm$mu) - 1)))
#'
#' # 3. Outlier-robust Student-t reduced-rank regression
#' Y_t <- 1.4 * eta + matrix(rnorm(n * p, sd = 0.4), n, p)
#' Y_t[sample.int(n * p, 45)] <- Y_t[sample.int(n * p, 45)] + 25
#' grrr(Y_t, X, family = grda_student_t(df = 4), max_rank = 3, ncores = 1)$k
#' @name grda_extended_families
#' @export
grda_zip <- function(link = "log") {
  f <- stats::poisson(link = link)
  attr(f, "grda_ext") <- "zip"
  f
}

#' @rdname grda_extended_families
#' @export
grda_zinb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  f <- grda_nb(theta = theta, link = link)
  attr(f, "grda_ext") <- "zinb"
  attr(f, "grda_auto") <- is.null(theta)
  attr(f, "grda_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' @rdname grda_extended_families
#' @export
grda_dm <- function() {
  f <- stats::poisson(link = "log")
  attr(f, "grda_ext") <- "dm"
  f
}

#' @rdname grda_extended_families
#' @export
grda_student_t <- function(df = 4) {
  stopifnot(is.numeric(df), length(df) == 1L, is.finite(df), df > 1.5)
  f <- stats::gaussian(link = "identity")
  attr(f, "grda_ext") <- "student_t"
  attr(f, "grda_df") <- as.numeric(df)
  f
}

.grrr_extended <- function(Y, X, W = NULL, family, nonnegative = FALSE,
                           sparse = FALSE, max_rank = NULL,
                           column_intercept = TRUE, row_intercept = FALSE,
                           offset = NULL, trials = 1, dispersion = NULL,
                           ic = "prediction", alpha = 0.05, scale_X = TRUE,
                           sweeps = 8L, cycles = 2L, ridge_c = NULL,
                           tol = 1e-6, ncores = 1L) {
  Y <- as.matrix(Y); storage.mode(Y) <- "double"
  n <- nrow(Y); p <- ncol(Y)
  obs <- is.finite(Y)
  if (is.data.frame(X)) X <- as.matrix(X)
  if (is.data.frame(W)) W <- as.matrix(W)
  des <- .prepare_designs(X, W, n, column_intercept, isTRUE(scale_X))
  q <- ncol(des$X_std); r_w <- ncol(des$W_raw)
  if (is.null(max_rank)) max_rank <- min(10L, q, p)
  max_rank <- min(as.integer(max_rank), q, p)
  sp_pair <- .parse_sparse_grda(sparse)
  nn_pair <- .parse_nn_grda(nonnegative)
  W_base <- matrix(1.0, n, p)
  if (length(trials) > 1L || trials != 1) W_base <- W_base * as.numeric(trials)
  W_base[!obs] <- 0.0
  off_mat <- if (is.null(offset)) matrix(0.0, n, p) else matrix(as.numeric(offset), n, p)
  ext_type <- attr(family, "grda_ext")
  rdg <- if (is.null(ridge_c)) 1e-4 else as.numeric(ridge_c)

  # Projected rank penalty on scaled deviance scale (Bunea-She-Wegkamp / Gordon)
  price_k <- if (ic == "chen_li") {
    max(q, p) * log(max(2, min(n, p)))
  } else if (ic == "support") {
    (sqrt(q) + sqrt(p) + sqrt(2 * log(1 / alpha)))^2
  } else {
    (sqrt(q) + sqrt(p))^2 * 1.15
  }

  make_grrr_fit <- function(C_std, V, alpha_v, beta_r, Gamma, eta, mu, loss, pen, phi_v, extra = list()) {
    k <- ncol(C_std)
    C_orig <- if (k > 0L) sweep(C_std, 1L, des$x_scale, "/") else matrix(0, q, 0)
    ax_nm <- if (k > 0L) paste0("GRDA", seq_len(k)) else character(0)
    if (k > 0L) {
      rownames(C_orig) <- rownames(C_std) <- colnames(des$X_raw)
      colnames(C_orig) <- colnames(C_std) <- ax_nm
      rownames(V) <- colnames(Y); colnames(V) <- ax_nm
    }
    F_sc <- if (k > 0L) des$X_std %*% C_std else matrix(0, n, 0)
    if (k > 0L) { rownames(F_sc) <- rownames(Y); colnames(F_sc) <- ax_nm }
    out <- c(list(
      k = as.integer(k), C = C_orig, C_std = C_std, V = V, F = F_sc,
      alpha = alpha_v, beta_row = beta_r, Gamma = Gamma,
      eta = eta, mu = mu, loss = loss, penalty = pen, gic = loss + pen,
      dispersion = phi_v, family = family, trials = trials,
      offset = if (is.null(offset)) 0 else offset,
      scale_X = isTRUE(scale_X), X_center = des$x_center, X_sd = des$x_scale,
      criterion = ic, alpha_level = alpha, ncores = ncores,
      sparse = sp_pair, nonnegative = nn_pair, has_na = !all(obs),
      column_intercept = column_intercept, row_intercept = row_intercept,
      intercept = column_intercept,
      row_names_Y = rownames(Y), col_names_X = colnames(des$X_raw), col_names_Y = colnames(Y),
      cap_reached = (k >= max_rank)
    ), extra)
    class(out) <- "autoGRRR"
    out
  }

  # Helper: projected SVD seed from working score residual matrix R (n x p)
  qrX <- qr(des$X_std)
  seed_axis <- function(R_mat) {
    Proj <- qr.fitted(qrX, R_mat)
    sv <- svd(Proj, nu = 1L, nv = 1L)
    c1 <- qr.coef(qrX, sv$u[, 1L]); c1[!is.finite(c1)] <- 0
    cn <- sqrt(sum(c1^2)); if (cn > 1e-12) c1 <- c1 / cn
    v1 <- sv$v[, 1L] * sqrt(max(1e-6, sv$d[1L])) * 0.15
    if (nn_pair[1L]) c1 <- abs(c1)
    if (nn_pair[2L]) v1 <- abs(v1)
    list(c = c1, v = v1)
  }

  # 1. ZIP / ZINB Constrained Ordination
  if (ext_type %in% c("zip", "zinb")) {
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    is_zero <- obs & (Y0 <= 1e-12)
    is_zinb <- (ext_type == "zinb")
    theta <- if (!is_zinb) Inf else if (!is.null(attr(family, "grda_theta"))) attr(family, "grda_theta") else 3.0
    auto_th <- is_zinb && isTRUE(attr(family, "grda_auto"))
    col_pos <- apply(Y0, 2L, function(v) { vp <- v[v > 0]; if (length(vp)) mean(vp) else 0.5 })
    alpha_v <- log(pmax(col_pos, 1e-3))
    beta_r <- rep(0.0, n)
    pi0 <- pmax(pmin(colMeans(is_zero) - exp(-col_pos), 0.85), 0.01)
    cfg <- c(if (is_zinb) 5L else 1L, 1L, -18.0, 18.0)
    phi_v <- rep(1.0, p); th_v <- rep(if (is_zinb) theta else 1.0, p)

    eval_zi <- function(eta_m, p0_v, th = theta) {
      mu_m <- exp(pmax(pmin(eta_m, 18), -18))
      p0_m <- matrix(p0_v, n, p, byrow = TRUE)
      lc0 <- if (is_zinb) th * log(th / (th + mu_m)) else -mu_m
      lz <- log(pmax(p0_m + (1 - p0_m) * exp(lc0), 1e-15))
      lp <- if (is_zinb) {
        log(pmax(1 - p0_m, 1e-15)) + lgamma(Y0 + th) - lgamma(th) - lgamma(Y0 + 1) +
          lc0 + Y0 * log(pmax(mu_m / (th + mu_m), 1e-15))
      } else {
        log(pmax(1 - p0_m, 1e-15)) + Y0 * log(pmax(mu_m, 1e-15)) - mu_m - lgamma(Y0 + 1)
      }
      -2.0 * sum(W_base * ifelse(is_zero, lz, ifelse(obs, lp, 0.0)))
    }

    C_cur <- matrix(0, q, 0); V_cur <- matrix(0, p, 0)
    Gamma_cur <- matrix(0, p, r_w)
    eta <- off_mat + matrix(alpha_v, n, p, byrow = TRUE)
    best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta, exp(eta),
                          eval_zi(eta, pi0), 0, 1.0,
                          extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))

    for (k_c in seq_len(max_rank)) {
      mu_c <- exp(pmax(pmin(eta, 18), -18))
      p0_m <- matrix(pi0, n, p, byrow = TRUE)
      pc0 <- if (is_zinb) (theta / (theta + mu_c))^theta else exp(-mu_c)
      tau <- ifelse(is_zero, p0_m / pmax(p0_m + (1 - p0_m) * pc0, 1e-15), 0.0)
      W_em <- W_base * (1 - tau)
      ax <- seed_axis(W_em * (Y0 - mu_c) / sqrt(pmax(mu_c, 1e-4)))
      C_try <- cbind(C_cur, ax$c); V_try <- cbind(V_cur, ax$v)
      F_try <- des$X_std %*% C_try
      eta_try <- eta + tcrossprod(des$X_std %*% ax$c, ax$v)
      a_try <- alpha_v; b_try <- beta_r; G_try <- Gamma_cur; p0_try <- pi0; th_try <- theta
      for (em_it in seq_len(max(5L, sweeps))) {
        mu_t <- exp(pmax(pmin(eta_try, 18), -18))
        p0_m <- matrix(p0_try, n, p, byrow = TRUE)
        pc0 <- if (is_zinb) (th_try / (th_try + mu_t))^th_try else exp(-mu_t)
        tau <- ifelse(is_zero, p0_m / pmax(p0_m + (1 - p0_m) * pc0, 1e-15), 0.0)
        W_em <- W_base * (1 - tau)
        p0_try <- pmax(pmin(colSums(tau) / pmax(colSums(obs), 1L), 0.95), 1e-4)
        if (auto_th && em_it >= 2L) {
          ok_w <- W_em > 1e-6
          y_w <- Y0[ok_w]; m_w <- mu_t[ok_w]; wt_w <- W_em[ok_w]
          opt_th <- tryCatch(stats::optimize(function(lt) {
            -sum(wt_w * stats::dnbinom(round(y_w), mu = m_w, size = exp(lt), log = TRUE))
          }, c(-0.5, 4.5), tol = 1e-2), error = function(e) list(minimum = log(th_try)))
          th_try <- exp(opt_th$minimum); th_v <- rep(th_try, p)
        }
        sw <- grda_sweep_cpp(Y0, W_em, eta_try, des$X_std, C_try, V_try, F_try,
                             a_try, b_try, des$W_raw, G_try, cfg, phi_v, th_v,
                             c(0, 0), column_intercept, row_intercept, nn_pair[1L], nn_pair[2L],
                             rdg, cycles, 0L, ncores)
        C_try <- sw$C; V_try <- sw$V; F_try <- sw$F; a_try <- sw$alpha
        b_try <- sw$beta_row; G_try <- sw$Gamma; eta_try <- sw$eta
      }
      lk <- eval_zi(eta_try, p0_try, th_try); pk <- k_c * price_k
      if (lk + pk < best$gic) {
        C_cur <- C_try; V_cur <- V_try; alpha_v <- a_try; beta_r <- b_try
        Gamma_cur <- G_try; eta <- eta_try; pi0 <- p0_try; theta <- th_try
        best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta, exp(eta),
                              lk, pk, 1.0, extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))
      } else break
    }
    return(best)
  }

  # 2. Overdispersed Dirichlet-Multinomial Constrained Ordination (CRT-Poisson MM!)
  if (ext_type == "dm") {
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    N_row <- rowSums(Y0)
    p_bar <- pmax(colSums(Y0) / max(1, sum(Y0)), 1e-4)
    init_A <- min(40, max(2, p * 0.4))
    alpha_v <- log(init_A * p_bar)
    beta_r <- rep(0.0, n)
    cfg <- c(1L, 1L, -14.0, 14.0)
    phi_v <- rep(1.0, p); th_v <- rep(1.0, p)

    eval_dm <- function(eta_m) {
      A_m <- exp(pmax(pmin(eta_m, 12), -12)) * obs
      A_r <- pmax(rowSums(A_m), 1e-8)
      ll <- lgamma(N_row + 1) - rowSums(ifelse(obs, lgamma(Y0 + 1), 0)) +
            lgamma(A_r) - lgamma(N_row + A_r) +
            rowSums(ifelse(obs, lgamma(Y0 + A_m) - lgamma(pmax(A_m, 1e-12)), 0))
      -2.0 * sum(ll)
    }

    C_cur <- matrix(0, q, 0); V_cur <- matrix(0, p, 0); Gamma_cur <- matrix(0, p, r_w)
    eta <- matrix(alpha_v, n, p, byrow = TRUE)
    A0 <- exp(eta)
    best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta,
                          sweep(A0, 1, rowSums(A0), "/"), eval_dm(eta), 0, 1.0,
                          extra = list(alpha_dm = A0))

    for (k_c in seq_len(max_rank)) {
      A_c <- exp(pmax(pmin(eta, 12), -12))
      A_r <- pmax(rowSums(A_c * obs), 1e-8)
      y_crt <- ifelse(obs & Y0 > 0, A_c * (digamma(Y0 + A_c) - digamma(A_c)), 0.0)
      e_crt <- pmax(digamma(N_row + A_r) - digamma(A_r), 1e-8)
      ax <- seed_axis(y_crt - sweep(A_c, 1, e_crt, "*"))
      C_try <- cbind(C_cur, ax$c); V_try <- cbind(V_cur, ax$v)
      F_try <- des$X_std %*% C_try
      eta_try <- eta + tcrossprod(des$X_std %*% ax$c, ax$v)
      a_try <- alpha_v; b_try <- beta_r; G_try <- Gamma_cur
      for (mm_it in seq_len(max(6L, sweeps))) {
        A_t <- exp(pmax(pmin(eta_try, 12), -12))
        A_r <- pmax(rowSums(A_t * obs), 1e-8)
        y_crt <- ifelse(obs & Y0 > 0, A_t * (digamma(Y0 + A_t) - digamma(A_t)), 0.0)
        e_crt <- pmax(digamma(N_row + A_r) - digamma(A_r), 1e-8)
        eta_sh <- sweep(eta_try, 1, log(e_crt), "+")
        sw <- grda_sweep_cpp(y_crt, W_base, eta_sh, des$X_std, C_try, V_try, F_try,
                             a_try, b_try, des$W_raw, G_try, cfg, phi_v, th_v,
                             c(0, 0), column_intercept, FALSE, nn_pair[1L], nn_pair[2L],
                             rdg, cycles, 0L, ncores)
        C_try <- sw$C; V_try <- sw$V; F_try <- sw$F; a_try <- sw$alpha; G_try <- sw$Gamma
        eta_try <- sweep(sw$eta, 1, log(e_crt), "-")
      }
      lk <- eval_dm(eta_try); pk <- k_c * price_k
      if (lk + pk < best$gic) {
        C_cur <- C_try; V_cur <- V_try; alpha_v <- a_try; Gamma_cur <- G_try; eta <- eta_try
        A_f <- exp(pmax(pmin(eta, 12), -12))
        best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta,
                              sweep(A_f, 1, rowSums(A_f), "/"), lk, pk, 1.0,
                              extra = list(alpha_dm = A_f))
      } else break
    }
    return(best)
  }

  # 3. Outlier-Robust Student-t Constrained Ordination / RRR
  nu <- attr(family, "grda_df")
  alpha_v <- if (column_intercept) apply(Y, 2L, stats::median, na.rm = TRUE) else rep(0.0, p)
  alpha_v[!is.finite(alpha_v)] <- 0
  beta_r <- rep(0.0, n)
  eta <- off_mat + matrix(alpha_v, n, p, byrow = TRUE)
  phi_use <- if (!is.null(dispersion)) as.numeric(dispersion[1L]) else {
    max(1e-4, stats::mad((Y - eta)[obs], constant = 1.4826)^2)
  }
  cfg <- c(0L, 0L, -Inf, Inf)
  phi_v <- rep(phi_use, p); th_v <- rep(1.0, p)
  eval_t <- function(eta_m) {
    r <- Y - eta_m
    sum(W_base * ifelse(obs, (nu + 1) * log1p((r * r) / (nu * phi_use)), 0.0))
  }
  C_cur <- matrix(0, q, 0); V_cur <- matrix(0, p, 0); Gamma_cur <- matrix(0, p, r_w)
  best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta, eta,
                        eval_t(eta), 0, phi_use)
  for (k_c in seq_len(max_rank)) {
    r0 <- ifelse(obs, Y - eta, 0.0)
    r0 <- r0 * (nu + 1) / (nu + r0^2 / phi_use)
    ax <- seed_axis(r0)
    C_try <- cbind(C_cur, ax$c); V_try <- cbind(V_cur, ax$v)
    F_try <- des$X_std %*% C_try
    eta_try <- eta + tcrossprod(des$X_std %*% ax$c, ax$v)
    a_try <- alpha_v; b_try <- beta_r; G_try <- Gamma_cur
    for (em_it in seq_len(max(6L, sweeps))) {
      r <- ifelse(obs, Y - eta_try, 0.0)
      W_em <- W_base * (nu + 1) / (nu + (r * r) / phi_use)
      Y_em <- ifelse(obs, Y, 0.0)
      sw <- grda_sweep_cpp(Y_em, W_em, eta_try, des$X_std, C_try, V_try, F_try,
                           a_try, b_try, des$W_raw, G_try, cfg, phi_v, th_v,
                           c(0, 0), column_intercept, row_intercept, nn_pair[1L], nn_pair[2L],
                           rdg, cycles, 0L, ncores)
      C_try <- sw$C; V_try <- sw$V; F_try <- sw$F; a_try <- sw$alpha
      b_try <- sw$beta_row; G_try <- sw$Gamma; eta_try <- sw$eta
    }
    lk <- eval_t(eta_try); pk <- k_c * price_k
    if (lk + pk < best$gic) {
      C_cur <- C_try; V_cur <- V_try; alpha_v <- a_try; beta_r <- b_try
      Gamma_cur <- G_try; eta <- eta_try
      best <- make_grrr_fit(C_cur, V_cur, alpha_v, beta_r, Gamma_cur, eta, eta, lk, pk, phi_use)
    } else break
  }
  best
}

#' Single-Matrix Poisson Count Thinning Confirmation for autoGRRR
#'
#' Splits a single nonnegative integer Poisson response matrix \code{Y} via
#' exact binomial thinning \eqn{Y_{\mathrm{tr}} \sim \mathrm{Binomial}(Y, \rho)}
#' and validates discovered canonical axes on the independent complement
#' \eqn{Y_{\mathrm{val}} = Y - Y_{\mathrm{tr}}} using \code{\link{validate_axes}}.
#'
#' @param Y Nonnegative integer count response matrix (\code{n x p}).
#' @param X Predictor matrix (\code{n x q}).
#' @param train_frac Thinning fraction \eqn{\rho \in (0, 1)} (default \code{0.5}).
#' @param family Poisson family (default \code{poisson("log")}).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{grrr}}.
#' @return A list with \code{fit}, \code{validation}, and \code{confirmed_axes}.
#' @examples
#' set.seed(2)
#' n <- 80; q <- 4; p <- 14
#' X <- matrix(rnorm(n * q), n, q)
#' eta <- outer(X[, 1], seq(-0.8, 0.8, length.out = p))
#' Y <- matrix(rpois(n * p, exp(1.5 + eta)), n, p)
#' res <- confirm_thinning(Y, X, train_frac = 0.5, max_rank = 3, control = "FWER", ncores = 1)
#' res$confirmed_axes
#' @export
confirm_thinning <- function(Y, X, train_frac = 0.5, family = stats::poisson("log"),
                             control = c("FWER", "FDR"), alpha = 0.05,
                             seed = 1L, ...) {
  control <- match.arg(control)
  Ym <- as.matrix(Y); n <- nrow(Ym); p <- ncol(Ym)
  obs <- is.finite(Ym)
  if (any(Ym[obs] < 0) || any(Ym[obs] != floor(Ym[obs]))) {
    stop("confirm_thinning() requires nonnegative integer Poisson counts.")
  }
  stopifnot(train_frac > 0, train_frac < 1)
  set.seed(seed)
  Y_tr <- matrix(NA_real_, n, p, dimnames = dimnames(Ym))
  Y_tr[obs] <- stats::rbinom(sum(obs), as.integer(Ym[obs]), train_frac)
  Y_val <- Ym - Y_tr
  ratio <- (1 - train_frac) / train_frac
  fit_tr <- grrr(Y_tr, X, family = family, ...)
  off_val <- if (family$link == "log") log(ratio) else NULL
  val <- if (fit_tr$k > 0L) {
    validate_axes(fit_tr, Y_val, X, offset = off_val, control = control, alpha = alpha, null = "fixed")
  } else data.frame(axis = integer(0), confirmed = logical(0))
  ok <- !is.na(val$confirmed) & as.logical(val$confirmed)
  list(fit = fit_tr, validation = val, confirmed_axes = val$axis[ok])
}
