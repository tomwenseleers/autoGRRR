#' Negative-binomial family with optional pilot size estimation for GRDA
#'
#' @param theta Positive NB2 size parameter. Leave \code{NULL} to estimate from
#'   a provisional pilot fit (shared or per-response depending on
#'   \code{dispersion_mode}).
#' @param link Link function accepted by \code{\link[MASS]{negative.binomial}}.
#' @return A GLM family object tagged for use in \code{\link{grrr}}.
#' @example examples/grda_nb.R
#' @export
grda_nb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(length(theta) == 1L, is.finite(theta), theta > 0)
  f <- MASS::negative.binomial(if (is.null(theta)) 1 else theta, link = link)
  attr(f, "grda_auto") <- is.null(theta)
  f
}

#' Unified GLM Reduced-Rank Regression / Generalised Exponential-Family Redundancy Analysis
#'
#' Fits supervised constrained ordination (Generalised Redundancy Analysis, GRDA)
#' and Generalised Linear Model Reduced-Rank Regression (GLM-RRR) across
#' arbitrary exponential dispersion families and quasi-likelihoods while
#' automatically choosing the canonical rank \eqn{k} in a single
#' adaptive pass. The aliases \code{glm_rrr()} and \code{grda()} use the
#' same arguments and return the same fitted model as \code{grrr()}.
#'
#' Given an \eqn{n \times p} response matrix \code{Y} (dense \code{matrix} or
#' sparse \code{Matrix::dgCMatrix}), an \eqn{n \times q} predictor matrix
#' \code{X} (supporting \eqn{q > n}), and optional \eqn{n \times r} conditioning
#' covariates \code{W}, \code{grrr()} models
#' \deqn{\mu = h(\eta), \qquad \eta = O + \mathbf{1}_n \alpha^\top + \beta_{\mathrm{row}} \mathbf{1}_p^\top + W \Gamma^\top + (X C) V^\top}
#' and selects the canonical rank \eqn{k} (and optional entrywise \eqn{\ell_0}
#' predictor/response supports) by minimising Fisher-information penalised
#' scaled deviance.
#'
#' Setting \code{row_intercept = TRUE} in a Poisson log model with
#' free row effects gives the conditional multinomial likelihood after
#' profiling out row totals. Normalising negative-binomial or Gamma means
#' gives descriptive compositions without that multinomial identity.
#' See also \code{\link{grda_multinom}} for classification.
#'
#' Complete unrestricted Gaussian identity fits use a projection onto the
#' residualised predictor space. This can operate without densifying a
#' sparse response. With no ridge and fixed scales the prediction criterion
#' applies the Gavish--Donoho hard threshold to this projection. For
#' general exponential families, high-dimensional sparse predictors (\eqn{q > n}),
#' nonnegative constrained factorisations, per-species overdispersion, and
#' missing response cells (\code{NA}), it runs OpenMP-parallelised C++17
#' monotone cyclic scoring.
#'
#' @param Y Numeric \code{matrix} or sparse \code{Matrix::dgCMatrix} of
#'   responses (\eqn{n \times p}). Missing entries (\code{NA}) are supported
#'   natively on the general C++17 path.
#' @param X Numeric \code{matrix}, \code{data.frame} (numeric columns), or
#'   sparse \code{Matrix::dgCMatrix} of explanatory predictors (\eqn{n \times q}).
#' @param W Optional conditioning / nuisance covariate matrix (\eqn{n \times r})
#'   for partial GRDA / batch adjustment (analogous to \code{Condition(W)} in
#'   \pkg{vegan}).
#' @param family A scalar R GLM family object or constructor, or
#'   \code{\link{grda_nb}()}.
#' @param nonnegative Logical of length 1 or 2 (\code{c(nn_C, nn_V)}) enforcing
#'   nonnegativity on canonical weights \code{C} and/or response loadings \code{V}.
#' @param sparse Entrywise \eqn{\ell_0} sparsity specification: \code{FALSE} or
#'   \code{"none"} (dense), \code{"predictors"} (sparse canonical weights \code{C},
#'   enabling \eqn{q > n} variable selection), \code{"responses"} (sparse response
#'   loadings \code{V}), \code{"both"} / \code{TRUE} (bi-sparse GRDA), or a
#'   length-2 logical vector \code{c(sparse_C, sparse_V)}.
#' @param max_rank Positive integer search ceiling. Defaults to
#'   \code{min(q_eff, p_eff)} on the spectral path and
#'   \code{min(15L, q_eff, p_eff)} on the general path.
#' @param column_intercept Logical; include response-specific (column) intercepts
#'   \eqn{\alpha_j} (default \code{TRUE}; in Gaussian RDA this corresponds to
#'   column-centring \code{Y}).
#' @param row_intercept Logical; include sample-specific (row) intercepts
#'   \eqn{\beta_{\mathrm{row}, i}} (default \code{FALSE}). Combine with
#'   \code{column_intercept = TRUE} and \code{poisson("log")},
#'   \code{\link{grda_nb}()}, or \code{Gamma("log")} for pseudocount-free
#'   compositional GRDA or multinomial logistic reduced-rank regression.
#' @param intercept Deprecated backward-compatible alias for
#'   \code{column_intercept}. Leave \code{NULL} to use \code{column_intercept}.
#' @param offset Optional scalar or \eqn{n \times p} matrix on the link scale
#'   (e.g., log library size / sampling effort).
#' @param trials Positive integer binomial trial totals (scalar or \eqn{n \times p}).
#' @param dispersion Optional positive dispersion scalar or length-\eqn{p} vector.
#'   Leave \code{NULL} to estimate automatically.
#' @param dispersion_mode Either \code{"common"} (shared dispersion \eqn{\phi} or
#'   NB2 size \eqn{\theta}, default) or \code{"column"} (per-response
#'   \eqn{\phi_j} or per-species NB2 \eqn{\theta_j}, matching \pkg{gllvm}).
#' @param ic Information criterion: \code{"prediction"} (projected
#'   Gavish--Donoho / Bunea--She--Wegkamp prediction risk, default),
#'   \code{"support"} (axis detection with analytic Gordon or finite-sample
#'   bidiagonal Wishart calibration), \code{"bic"}, or \code{"chen_li"}.
#' @param alpha Upper tail level in \code{(0, 1)} for \code{ic = "support"}.
#' @param scale_X Logical; standardise predictors \code{X} to unit SD before
#'   fitting (default \code{TRUE}; coefficients \code{C} and \code{B} are mapped
#'   back to the original \code{X} units).
#' @param scale_Y Logical; standardise response columns \code{Y} to unit residual
#'   SD (correlation RDA) for signed Gaussian identity fits (including incomplete
#'   matrices with \code{NA} entries, computed over observed cells).
#'   Executed matrix-free on complete sparse \code{dgCMatrix} inputs.
#' @param null_draws Number of bidiagonal white-Wishart Monte Carlo draws for
#'   Monte Carlo \code{ic = "support"} calibration on dense fits.
#'   In unregularised Gaussian spectral models without response scaling,
#'   a variance estimated from the orthogonal complement is included via
#'   a separate chi-square draw. The corresponding analytic screen uses
#'   an upper bound accounting for both sources of uncertainty. Ridge,
#'   empirical column scaling, spectral-median scales and non-Gaussian
#'   calibration remain approximate.
#' @param sweeps Maximum joint cyclic refit passes per stage.
#' @param cycles Mode-update cycles per cyclic sweep.
#' @param anchors Number of extra starting directions per birth step.
#' @param ridge_c Optional small ridge penalty on \code{C} for collinear or
#'   \eqn{q > n} sparse fits.
#' @param init Optional list of initial matrices \code{C} and \code{V}.
#'   Both have one column per initial axis. Supply one row per response for
#'   \code{V}. For \code{C}, use the residual design's left singular basis
#'   for dense signed predictor weights, or the standardised predictor
#'   columns for sparse or nonnegative weights.
#' @param tol Relative stopping tolerance.
#' @param materialize Logical or \code{NULL}. Store full \eqn{n \times p} fitted
#'   matrices \code{eta} and \code{mu}. Defaults to \code{FALSE} for sparse
#'   \code{dgCMatrix} inputs on the spectral path.
#' @param compiled Logical; use compiled C++17 OpenMP kernels when available.
#' @param bounds Optional length-2 numeric predictor bounds \code{c(lo, hi)}.
#' @param ncores Positive integer number of OpenMP threads (defaults to half
#'   the detected CPU cores).
#' @return An object of class \code{"autoGRRR"}.
#' @example examples/grrr.R
#' @export
grrr <- function(Y, X, W = NULL, family = gaussian(),
                         nonnegative = FALSE, sparse = FALSE, max_rank = NULL,
                         column_intercept = TRUE, row_intercept = FALSE,
                         intercept = NULL, offset = NULL, trials = 1,
                         dispersion = NULL,
                         dispersion_mode = c("common", "column"),
                         ic = c("prediction", "support", "bic", "chen_li"),
                         alpha = 0.05, scale_X = TRUE, scale_Y = FALSE,
                         null_draws = 0L, sweeps = 8L, cycles = 2L,
                         anchors = 2L, ridge_c = NULL, init = NULL,
                         tol = 1e-6, materialize = NULL, compiled = TRUE,
                         bounds = NULL, ncores = NULL) {
  ic <- match.arg(ic)
  dispersion_mode <- match.arg(dispersion_mode)
  stopifnot(length(alpha) == 1L, alpha > 0, alpha < 1)
  if (!is.null(intercept)) {
    if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept))
      stop("intercept must be a single logical value (TRUE or FALSE).")
    if (!missing(column_intercept) && !identical(as.logical(column_intercept), intercept))
      stop("Conflicting values supplied to column_intercept and intercept.")
    column_intercept <- intercept
  }
  if (!is.logical(column_intercept) || length(column_intercept) != 1L || is.na(column_intercept))
    stop("column_intercept must be TRUE or FALSE.")
  if (!is.logical(row_intercept) || length(row_intercept) != 1L || is.na(row_intercept))
    stop("row_intercept must be TRUE or FALSE.")
  integer_control <- function(x, lower) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= lower &&
        x <= .Machine$integer.max && x == floor(x)
  }
  if (!is.null(max_rank) && !integer_control(max_rank, 1))
    stop("max_rank must be a positive integer.")
  if (!integer_control(null_draws, 0) || !integer_control(anchors, 0))
    stop("null_draws and anchors must be nonnegative integers.")
  if (!integer_control(sweeps, 1) || !integer_control(cycles, 1))
    stop("sweeps and cycles must be positive integers.")
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0)
    stop("tol must be a finite nonnegative number.")
  if (!is.null(materialize) && (!is.logical(materialize) ||
      length(materialize) != 1L || is.na(materialize)))
    stop("materialize must be TRUE, FALSE or NULL.")
  if (is.null(ncores)) ncores <- .default_ncores()
  if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
      ncores < 1 || ncores != floor(ncores)) stop("ncores must be a positive integer.")
  ncores <- as.integer(ncores)
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)

  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) stop("Supply a scalar R GLM family object or grda_nb().")
  if (!is.null(attr(family, "grda_ext"))) {
    return(.grrr_extended(Y = Y, X = X, W = W, family = family,
                          nonnegative = nonnegative, sparse = sparse,
                          max_rank = max_rank, column_intercept = column_intercept,
                          row_intercept = row_intercept, offset = offset,
                          trials = trials, dispersion = dispersion, ic = ic,
                          alpha = alpha, scale_X = scale_X, sweeps = sweeps,
                          cycles = cycles, ridge_c = ridge_c, tol = tol,
                          ncores = ncores))
  }
  if (!is.function(family$valideta)) family$valideta <- function(x) TRUE
  if (!is.function(family$validmu)) family$validmu <- function(x) TRUE

  thin <- inherits(Y, "sparseMatrix")
  if (thin && !inherits(Y, "dgCMatrix")) Y <- methods::as(Y, "dgCMatrix")
  if (!thin) { Y <- as.matrix(Y); storage.mode(Y) <- "double" }
  if (length(dim(Y)) != 2L || nrow(Y) < 3L || ncol(Y) < 2L)
    stop("Supply a 2-D response matrix Y with at least 3 rows and 2 columns.")
  n <- nrow(Y); p <- ncol(Y)
  if (!is.null(dispersion) && (!is.numeric(dispersion) || !length(dispersion) ||
      !length(dispersion) %in% c(1L,p) || any(!is.finite(dispersion) | dispersion <= 0)))
    stop("Supply positive dispersion values, one common value or one per response.")
  if (!is.null(ridge_c) && (!is.numeric(ridge_c) || length(ridge_c) != 1L ||
      !is.finite(ridge_c) || ridge_c < 0))
    stop("ridge_c must be a nonnegative scalar.")
  p_eff <- if (row_intercept) max(1L, p - 1L) else p
  has_na <- if (thin) anyNA(Y@x) else anyNA(Y)
  if (if (thin) any(is.infinite(Y@x) | is.nan(Y@x)) else any(is.infinite(Y) | is.nan(Y)))
    stop("Observed entries of Y must be finite (use NA for missing).")

  sp_pair <- .parse_sparse_grda(sparse)
  nn_pair <- .parse_nn_grda(nonnegative)
  any_sparse <- any(sp_pair); any_nn <- any(nn_pair)

  if (is.data.frame(X)) X <- as.matrix(X)
  if (is.data.frame(W)) W <- as.matrix(W)
  des <- .prepare_designs(X, W, n, column_intercept, isTRUE(scale_X))

  gauss_id <- (family$family == "gaussian" && family$link == "identity")
  if (scale_Y && (!gauss_id || any_nn || !is.null(offset) || row_intercept)) {
    stop("scale_Y = TRUE (correlation RDA) is supported for signed Gaussian identity models without offsets or row intercepts.")
  }
  materialize_user <- materialize

  finish <- function(ans, f = family) {
    ans$family <- f
    ans$trials <- trials
    ans$scale_X <- isTRUE(scale_X)
    # A thin fit needs only the nuisance design, not an n x p prediction.
    ans$W_train <- if (des$r_raw && is.null(ans$eta)) des$W_raw else NULL
    ans$criterion <- ic
    ans$alpha_level <- alpha
    ans$ncores <- ncores
    ans$sparse <- sp_pair
    ans$nonnegative <- nn_pair
    ans$has_na <- has_na
    ans$column_intercept <- column_intercept
    ans$row_intercept <- row_intercept
    ans$intercept <- column_intercept
    ans$row_names_Y <- rownames(Y)
    ans$col_names_X <- colnames(des$X_raw)
    ans$col_names_Y <- colnames(Y)
    ax_nm <- if (ans$k > 0L) paste0("GRDA", seq_len(ans$k)) else character(0)
    if (!is.null(ans$C) && is.matrix(ans$C)) {
      rownames(ans$C) <- ans$col_names_X
      colnames(ans$C) <- ax_nm
    }
    if (!is.null(ans$C_std) && is.matrix(ans$C_std)) {
      rownames(ans$C_std) <- ans$col_names_X
      colnames(ans$C_std) <- ax_nm
    }
    if (!is.null(ans$V) && is.matrix(ans$V)) {
      rownames(ans$V) <- ans$col_names_Y
      colnames(ans$V) <- ax_nm
    }
    if (!is.null(ans$V_scaled) && is.matrix(ans$V_scaled)) {
      rownames(ans$V_scaled) <- ans$col_names_Y
      colnames(ans$V_scaled) <- ax_nm
    }
    if (!is.null(ans$F) && is.matrix(ans$F)) {
      rownames(ans$F) <- ans$row_names_Y
      colnames(ans$F) <- ax_nm
    }
    if (!is.null(ans$B) && is.matrix(ans$B)) {
      rownames(ans$B) <- ans$col_names_X
      colnames(ans$B) <- ans$col_names_Y
    }
    if (!is.null(ans$alpha) && !is.null(ans$col_names_Y)) names(ans$alpha) <- ans$col_names_Y
    if (!is.null(ans$beta_row) && !is.null(ans$row_names_Y)) names(ans$beta_row) <- ans$row_names_Y
    class(ans) <- "autoGRRR"
    ans
  }

  # Path 1: Fast exact matrix-free spectral RDA (dense or sparse dgCMatrix Y!)
  if (gauss_id && !any_sparse && !any_nn && !has_na && is.null(offset) &&
      is.null(init) && is.null(bounds) && dispersion_mode == "common" &&
      (is.null(dispersion) || length(dispersion) == 1L)) {
    if (!is.numeric(trials) || (length(trials) != 1L &&
        !identical(dim(trials), c(n, p))) || !all(is.finite(trials)) ||
        any(trials != 1)) stop("Gaussian fits require unit trials.")
    if (is.null(max_rank)) max_rank <- min(des$q_eff, p_eff)
    if (null_draws > 0L && (ic != "support" || alpha * (1 + null_draws) < 1))
      stop("null_draws requires ic='support' and at least 1/alpha - 1 draws.")
    ans <- .spectral_grda(Y, des, as.integer(max_rank), dispersion, ic, alpha,
                          isTRUE(scale_Y), column_intercept, row_intercept,
                          ridge_c, as.integer(null_draws),
                          if (is.null(materialize_user)) !thin else isTRUE(materialize_user), ncores)
    ans$offset <- 0
    return(finish(ans))
  }

  # Path 2: General EDF / Sparse / Nonnegative / Missing-Data C++17 cyclic path
  # Accepts sparse dgCMatrix Y cleanly (converts to double matrix for non-Gaussian/sparse scoring)
  materialize <- if (is.null(materialize_user)) TRUE else isTRUE(materialize_user)
  Y_mat <- if (thin) as.matrix(Y) else Y
  storage.mode(Y_mat) <- "double"

  # Optional column standardisation on Gaussian sparse / missing-data path
  y_scale <- rep(1, p)
  if (scale_Y) {
    if (has_na) {
      obs_sc <- !is.na(Y_mat)
      y_sd <- vapply(seq_len(p), function(j) {
        idx <- obs_sc[, j]
        nj <- sum(idx)
        if (nj <= des$r_eff + 1L) return(0)
        yj <- Y_mat[idx, j]
        if (des$r_eff > 0L) {
          W_sub <- des$Q_W[idx, , drop = FALSE]
          qrw <- qr(W_sub)
          r_sub <- qrw$rank
          if (nj <= r_sub + 1L) return(0)
          yj <- qr.resid(qrw, yj)
          return(sqrt(sum(yj^2) / max(1, nj - r_sub)))
        }
        sqrt(sum(yj^2) / max(1, nj))
      }, 0.)
    } else {
      Yc <- if (des$r_eff > 0L) Y_mat - des$Q_W %*% crossprod(des$Q_W, Y_mat) else Y_mat
      y_sd <- sqrt(colSums(Yc^2) / max(1, n - des$r_eff))
    }
    act <- is.finite(y_sd) & y_sd > 1e-12
    y_scale <- ifelse(act, y_sd, 1)
    Y_mat <- sweep(Y_mat, 2L, ifelse(act, 1 / y_scale, 0), "*")
  }

  obs_mat <- !is.na(Y_mat)
  if (!any(obs_mat)) stop("Response matrix Y has no observed entries.")
  w_mat <- if (length(trials) == 1L) matrix(as.numeric(trials), n, p) else as.matrix(trials)
  stopifnot(identical(dim(w_mat), c(n, p)), all(is.finite(w_mat[obs_mat])),
            all(w_mat[obs_mat] > 0), all(w_mat[obs_mat] == floor(w_mat[obs_mat])))
  if (has_na) w_mat[!obs_mat] <- 0

  off_mat <- if (is.null(offset)) {
    matrix(0, n, p)
  } else if (length(offset) == 1L) {
    matrix(as.numeric(offset), n, p)
  } else {
    as.matrix(offset)
  }
  stopifnot(identical(dim(off_mat), c(n, p)), all(is.finite(off_mat)))

  if (is.null(max_rank)) max_rank <- min(15L, des$q_eff, p_eff)
  if (missing(sweeps) && row_intercept) sweeps <- 12L

  P <- .model_grda(family, Y_mat, w_mat, off_mat, des, nn_pair, sp_pair, ic,
                   column_intercept, row_intercept, dispersion, dispersion_mode,
                   compiled, as.integer(sweeps), as.integer(cycles), as.integer(anchors),
                   ridge_c, tol, bounds, ncores)
  if (!is.null(init)) {
    if (!is.list(init) || !is.matrix(init$C) || !is.numeric(init$C) ||
        !is.matrix(init$V) || !is.numeric(init$V) ||
        nrow(init$C) != ncol(P$X_work) || nrow(init$V) != p ||
        ncol(init$C) != ncol(init$V) || ncol(init$C) > max_rank ||
        !all(is.finite(init$C)) || !all(is.finite(init$V)) ||
        (P$nn_c && any(init$C < 0)) || (P$nn_v && any(init$V < 0)))
      stop("init must contain compatible C and V in fitting coordinates within max_rank.")
  }
  P$alpha <- alpha

  w_draws <- numeric(0)
  if (null_draws > 0L) {
    if (ic != "support" || any_sparse || alpha * (1 + null_draws) < 1)
      stop("null_draws requires ic='support', dense factors, and at least 1/alpha - 1 draws.")
    wt <- grda_wishart_threshold(des$q_eff, p_eff, alpha = alpha, draws = as.integer(null_draws),
                                 seed = as.integer(sample.int(1e7L, 1L)), ncores = ncores)
    P$wishart_threshold <- wt$threshold
    w_draws <- wt$draws
  }

  if (P$autoPhi || P$autoNB) {
    P <- .estimate_grda(P, as.integer(max_rank))
  } else {
    P$disp_method <- "fixed"
  }

  z <- .search_grda(P, as.integer(max_rank), init = init)

  # Map canonical weights C back to standardised X and original X coordinates
  if (P$use_ortho_X && z$k > 0L) {
    C_std <- des$T_X %*% z$C
    # Store beta_XW for exact predict(newdata)
    W_full_orig <- if (column_intercept) cbind(rep(1, n), des$W_raw) else des$W_raw
    sv_wo <- if (des$r_eff > 0L) svd(W_full_orig) else list(d=numeric())
    kw <- sv_wo$d > 1e-10 * max(1, sv_wo$d[1L])
    pinv_W <- if (length(kw) && any(kw)) {
      sweep(sv_wo$v[, kw, drop = FALSE], 2L, sv_wo$d[kw], "/") %*% crossprod(sv_wo$u[, kw, drop = FALSE], des$Q_W)
    } else matrix(0, 0L, 0L)
    beta_XW <- if (des$r_eff > 0L) pinv_W %*% crossprod(des$Q_W, des$X_std) else matrix(0, 0L, des$q)
  } else {
    C_std <- if (z$k) z$C else matrix(0, des$q, 0L)
    beta_XW <- NULL
  }

  C_orig <- if (z$k > 0L) sweep(C_std, 1L, des$x_scale, "/") else matrix(0, des$q, 0L)
  V_scaled <- if (z$k > 0L) sweep(z$V, 1L, y_scale, "*") else matrix(0, p, 0L)
  d_k <- if (z$k > 0L) sqrt(colSums(V_scaled^2)) else numeric(0)
  V_unit <- if (z$k > 0L) sweep(V_scaled, 2L, pmax(d_k, 1e-14), "/") else matrix(0, p, 0L)
  B_coef <- if (z$k > 0L) tcrossprod(C_orig, V_scaled) else matrix(0, des$q, p)

  # Map Gamma from orthonormal Q_Wc back to original W_raw if present
  alpha_out <- z$alpha * y_scale
  if (des$r_raw > 0L && ncol(z$Gamma) > 0L) {
    Wc_orig <- if (column_intercept) sweep(des$W_raw, 2L, colMeans(des$W_raw), "-") else des$W_raw
    sv_wc <- svd(Wc_orig)
    kwc <- sv_wc$d > 1e-10 * max(1, sv_wc$d[1L])
    map_W <- sweep(sv_wc$v[, kwc, drop = FALSE], 2L, sv_wc$d[kwc], "/") %*% crossprod(sv_wc$u[, kwc, drop = FALSE], des$Q_Wc)
    Gamma_orig <- sweep(z$Gamma, 1L, y_scale, "*") %*% t(map_W)
    if (column_intercept) alpha_out <- alpha_out - as.numeric(Gamma_orig %*% colMeans(des$W_raw))
  } else {
    Gamma_orig <- matrix(0, p, des$r_raw)
  }

  eta_out <- if (isTRUE(materialize)) {
    e <- sweep(z$eta, 2L, y_scale, "*")
    e
  } else NULL
  mu_out <- if (isTRUE(materialize)) matrix(P$f$linkinv(c(eta_out)), n, p) else NULL

  ans <- list(
    k = as.integer(z$k),
    d = d_k,
    C = C_orig,
    C_std = C_std,
    V = V_unit,
    V_scaled = V_scaled,
    F = z$F,
    B = B_coef,
    alpha = alpha_out,
    beta_row = z$beta_row,
    Gamma = Gamma_orig,
    shrink_weights = rep(1, z$k),
    x_center = des$x_center,
    x_scale = des$x_scale,
    y_scale = y_scale,
    scale_Y = isTRUE(scale_Y),
    beta_XW = beta_XW,
    column_intercept = column_intercept,
    row_intercept = row_intercept,
    intercept = column_intercept,
    q = des$q, q_eff = des$q_eff, p_eff = p_eff, r_raw = des$r_raw, r_eff = des$r_eff,
    n = n, p = p,
    loss = z$loss,
    penalty = z$penalty,
    gic = z$gic,
    calibration = z$calibration,
    trace = z$trace,
    dispersion = stats::median(P$phi_vec),
    phi_vec = P$phi_vec,
    dispersion_mode = dispersion_mode,
    dispersion_method = P$disp_method,
    theta = if (P$id == 5L) stats::median(P$theta_vec) else NULL,
    theta_vec = if (P$id == 5L) P$theta_vec else NULL,
    theta_estimated = isTRUE(P$autoNB),
    wishart_draws = w_draws,
    missing_fraction = mean(!P$obs),
    cap_reached = z$cap_reached,
    solver = if (is.null(P$native)) "R Fisher GRDA" else "compiled Fisher GRDA",
    sparse_input_Y = thin,
    offset = if (length(unique(c(off_mat))) == 1L) off_mat[1L] else off_mat,
    eta = eta_out,
    mu = mu_out
  )
  finish(ans, P$f)
}

#' @rdname grrr
#' @export
glm_rrr <- grrr

# Compute canonical scores F_new for new predictor matrix X_new (and optional W_new)
.compute_new_scores <- function(object, X_new, W_new = NULL) {
  if (is.data.frame(X_new)) X_new <- as.matrix(X_new)
  if (inherits(X_new, "sparseMatrix")) X_new <- as.matrix(X_new)
  X_new <- as.matrix(X_new); storage.mode(X_new) <- "double"
  n_new <- nrow(X_new)
  stopifnot(ncol(X_new) == object$q)
  if (object$k == 0L) return(matrix(0, n_new, 0L))
  Xc <- sweep(X_new, 2L, object$x_center, "-")
  Xs <- sweep(Xc, 2L, ifelse(object$x_scale > 0, 1 / object$x_scale, 0), "*")
  if (!is.null(object$beta_XW) && nrow(object$beta_XW) > 0L) {
    W_full <- if (object$intercept) {
      if (object$r_raw > 0L) {
        stopifnot(!is.null(W_new), nrow(W_new) == n_new, ncol(W_new) == object$r_raw)
        cbind(rep(1, n_new), as.matrix(W_new))
      } else matrix(1, n_new, 1L)
    } else {
      stopifnot(!is.null(W_new), nrow(W_new) == n_new, ncol(W_new) == object$r_raw)
      as.matrix(W_new)
    }
    Xs <- Xs - W_full %*% object$beta_XW
  }
  Xs %*% object$C_std
}

#' Predict responses or linear predictors for training or new observations
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param newdata Optional new predictor matrix \code{X_new} (\code{n_new x q}).
#'   If \code{NULL}, returns in-sample predictions.
#' @param W_new Optional new conditioning matrix (\code{n_new x r}) when fitted
#'   with conditioning covariates \code{W}.
#' @param offset_new Optional scalar or \code{n_new x p} offset for \code{newdata}.
#' @param row_intercept_new Optional scalar or length-\code{n_new} vector of
#'   row intercepts for \code{newdata} when the model was fitted with
#'   \code{row_intercept = TRUE}. Defaults to \code{0} (note that row
#'   intercepts cancel identically in \code{\link{fitted_compositions}} and
#'   multinomial probabilities).
#' @param type Either \code{"response"} (fitted means) or \code{"link"} (linear
#'   predictors).
#' @param shrink Logical; apply optimal Gavish--Donoho singular-value shrinkage
#'   on dense signed Gaussian prediction fits.
#' @param ... Reserved for S3 compatibility.
#' @return A numeric \code{n_new x p} matrix.
#' @example examples/predict.autoGRRR.R
#' @export
predict.autoGRRR <- function(object, newdata = NULL, W_new = NULL,
                                 offset_new = NULL, row_intercept_new = NULL,
                                 type = c("response", "link"),
                                 shrink = FALSE, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    if (!is.null(object$eta) && !shrink) {
      return(if (type == "link") object$eta else object$mu)
    }
    n_out <- object$n
    F_use <- object$F
    if (shrink && object$k > 0L) {
      V_use <- sweep(object$V_scaled, 2L, object$shrink_weights, "*")
    } else {
      V_use <- object$V_scaled
    }
    if (!is.null(object$eta)) {
      eta <- object$eta
      if (shrink && object$k > 0L) {
        eta <- eta - tcrossprod(F_use, object$V_scaled - V_use)
      }
      return(if (type == "link") eta else matrix(object$family$linkinv(c(eta)), n_out, object$p))
    }
    eta <- matrix(rep(object$alpha, each = n_out), n_out, object$p)
    if (isTRUE(object$row_intercept) && !is.null(object$beta_row)) {
      eta <- eta + matrix(object$beta_row, n_out, object$p)
    }
    if (object$r_raw > 0L) {
      if (is.null(object$W_train))
        stop("This older fit does not store W. Supply newdata and W_new.")
      eta <- eta + tcrossprod(object$W_train, object$Gamma)
    }
    if (object$k > 0L) eta <- eta + tcrossprod(F_use, V_use)
    if (length(object$offset) == 1L) eta <- eta + object$offset else eta <- eta + object$offset
    return(if (type == "link") eta else matrix(object$family$linkinv(c(eta)), n_out, object$p))
  }

  # Out-of-sample prediction for newdata = X_new
  if (length(dim(newdata)) != 2L || ncol(newdata) != object$q ||
      nrow(newdata) < 1L || !all(is.finite(as.matrix(newdata))))
    stop("Supply finite newdata with the original number of predictors.")
  n_new <- nrow(newdata)
  if (object$r_raw > 0L && (is.null(W_new) ||
      !identical(dim(W_new), c(n_new, object$r_raw)) ||
      !all(is.finite(as.matrix(W_new)))))
    stop("Supply W_new matching the rows and original conditioning columns.")
  if (!is.null(offset_new) && ((length(offset_new) != 1L &&
      !identical(dim(offset_new), c(n_new, object$p))) ||
      !all(is.finite(as.matrix(offset_new)))))
    stop("Supply a finite scalar or a matching offset_new matrix.")
  F_new <- .compute_new_scores(object, newdata, W_new)
  V_use <- if (shrink && object$k > 0L) {
    sweep(object$V_scaled, 2L, object$shrink_weights, "*")
  } else {
    object$V_scaled
  }
  eta <- matrix(rep(object$alpha, each = n_new), n_new, object$p)
  if (!is.null(row_intercept_new)) {
    br_new <- if (length(row_intercept_new) == 1L) rep(as.numeric(row_intercept_new), n_new) else as.numeric(row_intercept_new)
    stopifnot(length(br_new) == n_new, all(is.finite(br_new)))
    eta <- eta + matrix(br_new, n_new, object$p)
  }
  if (object$r_raw > 0L) {
    if (is.null(W_new)) stop("Supply W_new matching the conditioning matrix W used during fitting.")
    eta <- eta + tcrossprod(as.matrix(W_new), object$Gamma)
  }
  if (object$k > 0L) eta <- eta + tcrossprod(F_new, V_use)
  if (!is.null(offset_new)) {
    eta <- eta + (if (length(offset_new) == 1L) as.numeric(offset_new) else as.matrix(offset_new))
  }
  if (!is.null(rownames(newdata))) rownames(eta) <- rownames(newdata)
  if (!is.null(object$col_names_Y)) colnames(eta) <- object$col_names_Y
  if (type == "link") return(eta)
  mu <- matrix(object$family$linkinv(c(eta)), n_new, object$p)
  dimnames(mu) <- dimnames(eta)
  mu
}

#' Extract reduced-rank regression coefficient matrix B = C V'
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param shrink Logical; apply optimal singular-value shrinkage when available.
#' @param ... Reserved for S3 compatibility.
#' @return A \code{q x p} numeric matrix of constrained regression coefficients.
#' @example examples/coef.autoGRRR.R
#' @export
coef.autoGRRR <- function(object, shrink = FALSE, ...) {
  if (object$k == 0L) return(object$B)
  if (shrink) {
    V_s <- sweep(object$V_scaled, 2L, object$shrink_weights, "*")
    return(tcrossprod(object$C, V_s))
  }
  object$B
}

#' Print a fitted autoGRRR object
#'
#' @param x A fitted \code{autoGRRR} object.
#' @param ... Reserved for S3 compatibility.
#' @return The object, invisibly.
#' @usage \method{print}{autoGRRR}(x, ...)
#' @example examples/print.autoGRRR.R
#' @export
print.autoGRRR <- function(x, ...) {
  cat("autoGRRR  ", x$family$family, " / ", x$family$link,
      " | Y: ", x$n, " x ", x$p, " | X: ", x$n, " x ", x$q,
      if (x$r_raw > 0L) paste0(" | W: ", x$r_raw) else "", "\n", sep = "")
  cat("Canonical rank k = ", x$k, " | ", x$criterion, " | ", x$solver, sep = "")
  if (isTRUE(x$row_intercept)) cat(" | row_intercept")
  if (!is.null(x$missing_fraction) && x$missing_fraction > 0)
    cat(sprintf(" | %.1f%% missing", 100 * x$missing_fraction))
  cat("\n")
  cat("Scaled deviance ", format(x$loss), "  penalty ", format(x$penalty),
      "  criterion ", format(x$gic), "\n", sep = "")
  if (isTRUE(x$cap_reached)) cat("Search ceiling reached. Check max_rank.\n")
  invisible(x)
}

#' Summarise a fitted autoGRRR object
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param ... Reserved for S3 compatibility.
#' @return The object, invisibly.
#' @usage \method{summary}{autoGRRR}(object, ...)
#' @example examples/summary.autoGRRR.R
#' @export
summary.autoGRRR <- function(object, ...) {
  print.autoGRRR(object)
  cat("Dispersion:", format(object$dispersion), paste0("(", object$dispersion_method, ")"),
      " | OpenMP threads:", object$ncores, "\n")
  if (!is.null(object$constrained_var_frac)) {
    cat(sprintf("Constrained variance: %.1f%% total | %.1f%% explained by k=%d axes\n",
                100 * object$constrained_var_frac, 100 * object$explained_var_frac, object$k))
  }
  if (object$k > 0L) {
    df <- data.frame(
      axis = seq_len(object$k),
      sing_val = object$d,
      nnz_X = colSums(object$C != 0),
      nnz_Y = colSums(object$V != 0)
    )
    if (!is.null(object$calibration)) {
      df$strength <- object$calibration$strength
      df$penalty <- object$calibration$component
    }
    print(df, digits = 4, row.names = FALSE)
  }
  invisible(object)
}

#' @rdname grrr
#' @export
grda <- grrr

#' @rdname grda_nb
#' @export
grrr_nb <- grda_nb
