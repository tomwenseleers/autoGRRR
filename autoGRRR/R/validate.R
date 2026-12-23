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
#'   additional nuisance directions on the link scale. One row per cell in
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
#' singular design or failed certificate can give a saturated denominator.
#' With sparse directions, \code{partial saturation} keeps the likelihood
#' contribution of each cell whose mean cannot vary with the free coefficients.
#' For a row-conditioned count, this applies to a whole row of fixed
#' probabilities. The validation vignette gives the argument and examples.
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
#' Compare ordered squared singular values after permuting the rows of
#' the residualised predictor basis. For a complete Gaussian response,
#' remove offsets and conditioning terms and use the fitted response scales
#' and dispersions. The projection preserves a sparse response matrix.
#' With other families or missing values, use the Pearson residuals about
#' the fitted nuisance terms alone. A binomial proportion based on w trials
#' has variance \eqn{\phi V(\mu)/w}. Unobserved cells contribute zero.
#' The generalised calculation materialises the residual matrix.
#'
#' The output contains exploratory, unadjusted tail areas. Exchangeability
#' has to follow from the study design. Conditioning, rank selection, shared
#' errors and generalised responses can invalidate a permutation reference.
#' Use \code{\link{validate_axes}} for independent likelihood-ratio tests.
#'
#' @param object A fitted \code{autoGRRR} model.
#' @param Y Training response matrix, dense or sparse.
#' @param X Training predictor matrix in the original row order.
#' @param W Conditioning matrix used in training, if applicable.
#' @param permutations Integer number of permutations, at least 19.
#' @param seed Optional RNG seed.
#' @return A data frame with \code{axis}, \code{statistic} (squared
#'   singular value), \code{perm_mean} and \code{p_value}. For a zero-rank
#'   fit, the leading direction is shown as a diagnostic.
#' @export
permute_axes <- function(object, Y, X, W = NULL, permutations = 199L, seed = NULL) {
  if (!inherits(object, "autoGRRR")) stop("Supply a grrr fit.")
  if (!is.numeric(permutations) || length(permutations) != 1L ||
      !is.finite(permutations) || permutations < 19 ||
      permutations > .Machine$integer.max || permutations != floor(permutations))
    stop("Supply an integer number of permutations of at least 19.")
  n <- object$n
  p <- object$p
  if (!identical(dim(Y), c(n, p)) || !identical(dim(X), c(n, object$q)))
    stop("Supply the training response and predictor matrices.")
  if ((object$r_raw > 0L && !identical(dim(W), c(n, object$r_raw))) ||
      (!object$r_raw && !is.null(W) && !identical(dim(W), c(n, 0L))))
    stop("Supply the same W as in training.")
  if (is.data.frame(Y)) Y <- as.matrix(Y)
  if (!inherits(Y, "sparseMatrix") && !is.numeric(Y)) stop("Supply numeric responses.")
  yy <- if (inherits(Y, "sparseMatrix")) Y@x else Y
  if (any(is.nan(yy) | is.infinite(yy)) || anyNA(yy) != isTRUE(object$has_na))
    stop("Check observed training responses and the missing-value mask.")
  col_int <- if (is.null(object$column_intercept)) isTRUE(object$intercept) else
    isTRUE(object$column_intercept)
  row_int <- isTRUE(object$row_intercept)
  scale_x <- is.null(object[["scale_X"]]) || isTRUE(object[["scale_X"]])
  des <- .prepare_designs(X, W, n, col_int, scale_X = scale_x)
  qx <- des$Q_X
  qw <- des$Q_W
  phi <- object$phi_vec
  identity_model <- object$family$family == "gaussian" && object$family$link == "identity"
  if (identity_model && !isTRUE(object$has_na)) {
    sd_y <- sqrt(phi)
    if (isTRUE(object$scale_Y)) sd_y <- sd_y * object$y_scale
    inv <- 1/sd_y
    # Q' (I - P_W) (Y - offset) is evaluated from the left so Y can
    # stay sparse. The last projection removes free row intercepts in
    # the whitened metric. With equal variances this is row centring.
    project <- function(Q) {
      if (ncol(qw)) Q <- Q - qw %*% crossprod(qw, Q)
      M <- .crossprod_Y(Q, Y)
      if (length(object$offset) == 1L) {
        if (object$offset != 0)
          M <- sweep(M, 1L, colSums(Q) * object$offset, "-")
      } else {
        M <- M - crossprod(Q, object$offset)
      }
      M <- sweep(M, 2L, inv, "*")
      if (row_int) M <- M - tcrossprod(as.numeric(M %*% inv)/sum(inv^2), inv)
      M
    }
  } else {
    Ym <- as.matrix(Y)
    obs <- !is.na(Ym)
    eta0 <- matrix(rep(object$alpha, each = n), n, p) + object$offset
    if (row_int && !is.null(object$beta_row))
      eta0 <- eta0 + matrix(object$beta_row, n, p)
    if (object$r_raw > 0L) eta0 <- eta0 + tcrossprod(as.matrix(W), object$Gamma)
    mu0 <- matrix(object$family$linkinv(as.numeric(eta0)), n, p)
    if (startsWith(tolower(object$family$family), "negative binomial")) {
      v0 <- mu0 * (1 + sweep(mu0, 2L, object$theta_vec, "/"))
    } else {
      v0 <- matrix(object$family$variance(as.numeric(mu0)), n, p)
    }
    totals <- object$trials
    if (inherits(totals, "Matrix")) totals <- as.matrix(totals)
    variance <- sweep(v0, 2L, phi, "*") / totals
    if (any(!is.finite(mu0[obs])) ||
        any(!is.finite(variance[obs]) | variance[obs] < 0) ||
        any(variance[obs] == 0 & Ym[obs] != mu0[obs]))
      stop("The nuisance prediction does not define finite Pearson residuals.")
    use <- obs & variance > 0
    R <- matrix(0, n, p)
    R[use] <- (Ym[use] - mu0[use]) / sqrt(variance[use])
    project <- function(Q) crossprod(Q, R)
  }
  k <- min(max(1L, object$k), ncol(qx), p)
  score <- function(Q) svd(project(Q), nu = 0L, nv = 0L)$d[seq_len(k)]^2
  observed <- score(qx)
  if (!is.null(seed)) set.seed(seed)
  perm <- matrix(replicate(permutations, score(qx[sample.int(n), , drop = FALSE])),
                 nrow = k)
  data.frame(axis = seq_len(k), statistic = observed, perm_mean = rowMeans(perm),
             p_value = (1 + rowSums(perm >= observed))/(1 + permutations))
}
