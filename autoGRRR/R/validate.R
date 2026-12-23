#' Validate regression axes in independent observations
#'
#' Predict new responses from new predictors and compare each axis deletion
#' with the full, unshrunk prediction. No validation amplitude is fitted
#' in the numerator.
#' @param object A fitted \code{\link{grrr}} or \code{\link{grda}} model.
#' @param Y_new Independent validation responses, with NA for missing entries.
#' @param X_new Predictor matrix on the training scale.
#' @param W_new Matching conditioning variables when W was used in training.
#' @param trials Binomial trial totals, default one. Supply proportions in Y_new.
#' @param offset Validation offset. Defaults to zero, as for prediction on new rows.
#' @param alpha Target error rate in (0, 1).
#' @param weights Positive weights summing to one, chosen before validation.
#'   The default is equal allocation over all training-selected hypotheses.
#' @param control \code{"FWER"} uses weighted Bonferroni. \code{"FDR"} uses
#'   weighted e-BH. Control is for this family of hypotheses only.
#' @param null Type of reduced distribution, as detailed below.
#' @param null_loglik For \code{null="bound"}, a vector of certified upper
#'   bounds on the joint null log likelihood on the original response scale,
#'   including normalising constants. Provide one entry per deletion. A
#'   numerically optimised candidate gives a lower bound and is insufficient.
#' @param nuisance For \code{null="subspace"}, optional numeric matrix of
#'   additional Gaussian nuisance directions. One row per validation cell in
#'   column-major order, before masking. Fix this design independently of y.
#' @details
#' Use independent observations with independent cells under the specified
#' probability law (or the stated conditional row law). Freeze training,
#' tuning, directions, split, offsets, designs and weights before validation.
#' A mask may only be ignored if the law remains valid conditional on it.
#' Retesting the training data or searching splits for favourable evidence
#' invalidates these guarantees.
#'
#' \code{"fixed"} compares the full trained prediction to deletion of just
#' one term, with all other terms and parameters fixed. It tests a simple
#' predictive null. A positive signed deviance gain favours retention.
#' No reference chi-square distribution is used.
#'
#' \code{"scale"} leaves the reduced mean fixed but allows any positive
#' dispersion. Gaussian and inverse Gaussian use the maximised null density.
#' Gamma uses the lower Stirling bound on log Gamma to upper-bound that
#' density. Fitted column dispersions and training-based response
#' standardisation give separate variance profiles by response column.
#'
#' \code{"size"} maximises an upper bound over all positive negative-binomial
#' sizes, keeping the deletion mean fixed. At a given count both the
#' saturated log probability and half the deviance increase with size.
#' On each interval the first at its upper endpoint minus the second at its
#' lower endpoint therefore bounds the log probability throughout. Intervals
#' include both tails. Column-specific sizes are allowed for a column fit.
#'
#' \code{"subspace"} allows unrestricted scalar amplitudes for all
#' remaining trained directions plus optional nuisance columns on the link
#' scale. Other model terms remain frozen. Gaussian identity uses linear
#' projection. With unknown column scales the denominator also allows
#' different amplitudes per column, a conservative enlargement.
#' For log-linked Poisson and negative binomial or logit binomial, a score
#' and curvature bound certifies a global likelihood upper bound. An
#' unknown negative-binomial size uses additional interval bounds. A
#' singular design or failed certificate can give a saturated denominator
#' with no power. The validation vignette gives the argument and examples.
#'
#' \code{"conditional"} allows a separate unknown additive row intercept.
#' For a Poisson log link, condition on the observed total within each row.
#' For a Gaussian identity link, whiten and project out one row direction.
#' The latter requires known relative variances. Gaussian subspace tests
#' also remove row effects when a new row effect is required.
#'
#' \code{"bound"} divides the fixed full density by the supplied upper
#' bound for a user-defined composite null. Validity depends on the bound
#' holding for every possible validation response and every null parameter.
#' An upper bound may be infinite. For binomial data the sample space is
#' that of success counts. For a general Gaussian rank cap with free
#' directions, use \code{\link{validate_rank}}.
#'
#' \code{"auto"} chooses a supported conditional law for unknown new row
#' effects, a scale null for estimated continuous dispersion, a size null
#' for estimated negative-binomial size and a fixed null otherwise. Quasi
#' families, unrecognised likelihoods or unsupported row effects give
#' descriptive gains with \code{NA} decisions. An invalid deletion does not
#' free its error budget.
#'
#' The ratio of a frozen predictive density to an upper bound on the null
#' density has expectation at most one under every member of that null.
#' For weights w summing to one, FWER rejects if \eqn{w_i E_i \ge 1/\alpha}.
#' FDR orders weighted evidence from largest to smallest and rejects through
#' the last position r with \eqn{w_{(r)} E_{(r)} \ge 1/(\alpha r)}.
#' Neither rule requires independence across the component tests.
#' @return One row per trained component. \code{gain} and
#'   \code{deviance_drop} are signed predictive gains. \code{logLR} is a
#'   fixed or conditional simple log ratio. \code{log_e} and \code{e_value}
#'   give the evidence for the stated null. \code{p_value} is the capped
#'   reciprocal e-value and \code{p_holm} its unweighted Holm adjustment,
#'   provided for comparison. \code{adjusted} is the smallest nominal
#'   level at which the chosen rule rejects, capped at one. For FDR this
#'   is an e-BH decision level. \code{threshold} is the log e-value
#'   threshold at the selected step (step one when no rejection occurs).
#'   \code{confirmed} records the chosen decision, \code{predictive} the
#'   sign of the gain. \code{method} identifies the denominator calculation
#'   or conservative fallback. \code{reason} explains unavailable evidence.
#' @references Wasserman, Ramdas and Balakrishnan (2020), Universal inference,
#'   \doi{10.1073/pnas.1922664117}. Wang and Ramdas (2022), False discovery
#'   rate control with e-values, \doi{10.1111/rssb.12489}.
#' @export
#' @examples
#' set.seed(81)
#' x <- matrix(rnorm(120), 40, 3)
#' eta <- outer(x[,1], seq(-3, 3, length.out = 6))
#' y <- eta + rnorm(length(eta))
#' fit <- grrr(y[1:25,], x[1:25,], dispersion = 1, ncores = 1)
#' validate_axes(fit, y[26:40,], x[26:40,])
#' validate_axes(fit, y[26:40,], x[26:40,], control = "FDR")
validate_axes <- function(object, Y_new, X_new, W_new = NULL, trials = NULL,
                          offset = NULL, alpha = .05, weights = NULL,
                          control = c("FWER", "FDR"), null = "auto",
                          null_loglik = NULL, nuisance = NULL) {
    if (!inherits(object, "autoGRRR")) stop("Supply a grrr fit.")
    if (length(dim(Y_new)) != 2L || length(dim(X_new)) != 2L)
        stop("Supply response and predictor matrices.")
    Y_new <- as.matrix(Y_new)
    dims <- c(nrow(X_new), object$p)
    if (!identical(as.integer(dim(Y_new)), as.integer(dims)) ||
        ncol(X_new) != object$q || any(!is.finite(as.matrix(X_new))))
        stop("Check held-out design and response dimensions and predictor values.")
    if (object$r_raw > 0L && (is.null(W_new) ||
        !identical(as.integer(dim(W_new)), as.integer(c(dims[1L],object$r_raw))) ||
        any(!is.finite(as.matrix(W_new))))) stop("Supply finite W_new matching training columns.")
    if (!is.null(offset)) offset <- matrix(.ev_array(offset, dims, "offset"), dims[1L])
    eta <- as.numeric(predict.autoGRRR(object, newdata = X_new, W_new = W_new,
                                     offset_new = offset, type = "link", shrink = FALSE))
    scores <- .compute_new_scores(object, X_new, W_new)
    term <- function(i) as.numeric(tcrossprod(scores[,i], object$V_scaled[,i]))
    sc <- object[["y_scale"]]
    if (is.null(sc)) sc <- 1
    out <- .ev_validate(object, Y_new, eta, term, dims, trials, alpha, control,
                        weights, null, null_loglik, nuisance, scale = sc,
                        row_effect = isTRUE(object$row_intercept), matrix_response = TRUE)
    data.frame(axis = seq_len(object$k), out)
}

#' @rdname validate_axes
#' @export
validate_terms <- validate_axes

#' Exploratory permutation diagnostics for constrained axes
#'
#' Permute rows of the residualised predictor basis and compare ordered
#' squared singular values. Exchangeability must be justified by the design.
#' Conditioning variables, response-dependent choices of rank, structured
#' errors and generalised responses can invalidate a permutation reference.
#' These are descriptive, unadjusted permutation tail areas. Use
#' \code{\link{validate_axes}} for independent likelihood-ratio tests.
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param Y Training response matrix (dense or sparse \code{Matrix::dgCMatrix}).
#' @param X Training predictor matrix.
#' @param W Optional training conditioning matrix.
#' @param permutations Number of row permutations (default 199).
#' @param seed Optional RNG seed.
#' @return Data frame with \code{axis}, \code{statistic} (squared projected
#'   score singular value), \code{perm_mean}, and \code{p_value}.
#' @export
permute_axes <- function(object, Y, X, W = NULL, permutations = 199L, seed = NULL) {
  stopifnot(inherits(object, "autoGRRR"), permutations >= 19L)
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
      # Permute rows of Q_X (residualised predictors, retaining sparse Y)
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
