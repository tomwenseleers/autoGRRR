.default_ncores <- function() {
  n <- suppressWarnings(tryCatch(parallel::detectCores(), error = function(e) 1L))
  if (is.na(n) || n < 1L) return(1L)
  k <- max(1L, as.integer(round(n / 2)))
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) k <- min(k, 2L)
  k
}

# Exact median of the Marchenko-Pastur distribution for beta in (0, 1].
.mp_median <- function(beta) {
  a <- (1 - sqrt(beta))^2
  b <- (1 + sqrt(beta))^2
  f <- function(x) {
    inside <- x > a & x < b
    out <- numeric(length(x))
    if (any(inside)) {
      xi <- x[inside]
      out[inside] <- sqrt(pmax(0, (b - xi) * (xi - a))) / (2 * pi * beta * xi)
    }
    out
  }
  cdf <- function(x) stats::integrate(f, a, x, subdivisions = 200L, rel.tol = 1e-8)$value
  stats::uniroot(function(x) cdf(x) - 0.5, c(a, b), tol = 1e-8)$root
}

#' Finite-sample bidiagonal white-Wishart threshold for canonical axis detection
#'
#' Estimates the upper-\code{alpha} quantile of the largest squared
#' singular value of an \code{m x l} standard Gaussian matrix (Roy's largest
#' root under white noise) using compiled OpenMP Edelman--Dumitriu bidiagonal
#' simulation and Sturm bisection. This is an order statistic of simulated
#' draws. Under a matching continuous white-noise null with fixed scale,
#' the test based on strict exceedance is calibrated by exchangeability.
#' With a variance estimate independent of the projected matrix and
#' proportional to a chi-square variable, specify its degrees of freedom.
#' Each draw then includes an independent random denominator.
#'
#' @param m Effective predictor rank \eqn{q_{\mathrm{eff}}}.
#' @param l Number of response variables \eqn{p}.
#' @param alpha Upper tail level in \code{(0, 1)}.
#' @param draws Number of Monte Carlo draws (must satisfy
#'   \code{alpha * (1 + draws) >= 1}).
#' @param seed Integer RNG seed for deterministic OpenMP execution.
#' @param ncores Number of OpenMP threads.
#' @param scale_df Positive residual degrees of freedom for an independent
#'   Gaussian variance estimator, or \code{Inf} for a fixed variance.
#' @return List with \code{threshold} (squared singular-value cutoff),
#'   \code{edge} (median), and \code{draws} (simulated statistics)
#'   and \code{scale_df}.
#' @example examples/grda_wishart_threshold.R
#' @export
grda_wishart_threshold <- function(m, l, alpha = 0.05, draws = 199L,
                                   seed = 1L, ncores = NULL, scale_df = Inf) {
  if (is.null(ncores)) ncores <- .default_ncores()
  ints <- list(m,l,draws,ncores,seed)
  stopifnot(all(vapply(ints,function(x) is.numeric(x) && length(x)==1L &&
            is.finite(x) && x==floor(x) && abs(x)<=.Machine$integer.max,TRUE)),
            m >= 1L, l >= 1L, ncores >= 1L, is.numeric(alpha),
            length(alpha)==1L, alpha > 0, alpha < 1,
            draws >= 1L, alpha * (1 + draws) >= 1,
            is.numeric(scale_df), length(scale_df)==1L, scale_df>=1)
  sim <- grda_wishart_edge(as.integer(m), as.integer(l), as.integer(draws),
                           as.integer(seed), as.integer(ncores),
                           if (is.finite(scale_df)) as.numeric(scale_df) else 0)
  s <- sort(sim)
  idx <- min(length(s), ceiling((1 - alpha) * (length(s) + 1)))
  list(threshold = s[idx], edge = stats::median(sim), draws = sim,
       scale_df = scale_df)
}

#' Calculate the penalty for retaining a canonical GRDA / GLM-RRR axis
#'
#' Evaluates the projected Bunea--She--Wegkamp / Gavish--Donoho prediction-risk
#' penalty (\code{ic = "prediction"}) or the Gordon--Davidson--Szarek /
#' Kraft-coded axis-detection penalty (\code{ic = "support"}) for a rank-one
#' constrained component with effective predictor dimension \code{predictors}
#' (\eqn{a_d}) and effective response dimension \code{responses} (\eqn{b_d}).
#'
#' @param predictors Positive effective predictor dimension(s) \eqn{a_d}.
#' @param responses Positive effective response dimension(s) \eqn{b_d}.
#' @param strength Squared Fisher strength(s) \eqn{S_d \ge 0}.
#' @param ic Either \code{"prediction"} or \code{"support"}.
#' @param fraction_predictors,fraction_responses Information participation
#'   fractions in \code{(0, 1]}.
#' @param code Nonnegative natural-log Kraft combinatorial code length(s).
#' @param alpha Upper tail probability in \code{(0, 1)} for \code{"support"}.
#' @param scale_df For an analytic support screen, residual degrees of freedom
#'   of the independent Gaussian variance estimate. With finite degrees of
#'   freedom each of the numerator and denominator receives half the error
#'   budget. For a Monte Carlo cutoff set this in the simulation instead.
#' @param wishart_threshold Optional finite-sample bidiagonal Wishart cutoff
#'   from \code{\link{grda_wishart_threshold}}.
#' @return Data frame with \code{strength}, \code{predictors}, \code{responses},
#'   \code{code}, and \code{component} penalty.
#' @example examples/grda_component_price.R
#' @export
grda_component_price <- function(predictors, responses, strength,
                                 ic = c("prediction", "support"),
                                 fraction_predictors = 1, fraction_responses = 1,
                                 code = 0, alpha = 0.05,
                                 wishart_threshold = NULL, scale_df = Inf) {
  ic <- match.arg(ic)
  stopifnot(is.numeric(scale_df), length(scale_df)==1L, scale_df>=1)
  args <- list(predictors, responses, strength, fraction_predictors, fraction_responses, code)
  k <- max(lengths(args))
  stopifnot(all(lengths(args) %in% c(1L, k)), all(is.finite(unlist(args))),
            all(predictors > 0), all(responses > 0), all(strength >= 0), all(code >= 0),
            all(fraction_predictors > 0 & fraction_predictors <= 1),
            all(fraction_responses > 0 & fraction_responses <= 1),
            length(alpha) == 1L, alpha > 0, alpha < 1)
  edge <- (sqrt(predictors) + sqrt(responses))^2
  omega <- pmax(0, 1 - edge / pmax(strength, .Machine$double.xmin))
  a <- predictors * (1 - omega * (1 - fraction_predictors))
  b <- responses * (1 - omega * (1 - fraction_responses))
  if (ic == "prediction") {
    gap <- pmax(2 * sqrt(a * b), strength - a - b)
    tau <- 0.5 * (gap + sqrt(pmax(0, gap^2 - 4 * a * b)))
    cost <- 2 * (a + b + 2 * a * b / pmax(tau, .Machine$double.xmin) + code)
  } else {
    if (!is.null(wishart_threshold) && all(code == 0)) {
      cost <- rep(wishart_threshold, k)
    } else {
      tail <- if (is.finite(scale_df)) alpha / 2 else alpha
      lower <- if (is.finite(scale_df)) stats::qchisq(tail, scale_df) / scale_df else 1
      cost <- (sqrt(a) + sqrt(b) + sqrt(2 * (code - log(tail))))^2 / lower
    }
  }
  data.frame(strength = strength, predictors = a, responses = b,
             code = code, component = cost)
}

# Frobenius-risk optimal singular-value shrinker on projected M = Q_X' Y.
.gd_shrink_weights <- function(s2, a, b) {
  h <- s2 - a - b
  ab <- as.double(a) * b
  ifelse(h > 2 * sqrt(ab), sqrt(pmax(0, h^2 - 4 * ab)) / pmax(s2, 1e-20), 0)
}

.adaptive_grda <- function(P, C, V, Fmat) {
  k <- ncol(C)
  if (k == 0L) return(NULL)
  q <- nrow(C); p <- nrow(V)
  p_eff <- if (!is.null(P$p_eff)) P$p_eff else p
  W <- P$information # n x p frozen null Fisher information (divided by phi_j)
  s_c <- if (P$sparse_c) colSums(C != 0) else rep(P$q_eff, k)
  s_v <- if (P$sparse_v) colSums(V != 0) else rep(p_eff, k)
  s_c <- pmax(1, pmin(s_c, P$n_eff))
  s_v <- pmax(1, s_v)

  # Squared Fisher strength S_d = sum_{i,j} W_{ij} F_{i,d}^2 V_{j,d}^2
  # and mode participation fractions across responses (V) and sites/predictors (F)
  if (isTRUE(P$uniform)) {
    strength <- W[1L] * colSums(Fmat^2) * colSums(V^2)
    ra <- rb <- rep(1, k)
  } else {
    A_site <- W %*% (V^2)            # n x k
    B_resp <- crossprod(W, Fmat^2)   # p x k
    strength <- colSums(A_site * (Fmat^2))
    # Response participation fraction across active columns j
    mask_v <- if (P$sparse_v) (V != 0) else matrix(TRUE, p, k)
    n_act_v <- pmax(1, colSums(mask_v))
    B_act <- B_resp * mask_v
    z_b <- colSums(B_act^2)
    rb <- ifelse(z_b > 0, pmin(1, pmax(1 / n_act_v, colSums(B_act)^2 / (n_act_v * z_b))), 1)
    # Predictor/site participation fraction: use predictor leverage weights if sparse_c,
    # or site weights projected onto predictor space
    if (P$sparse_c) {
      # Conditional Fisher info per active predictor l: sum_i X_{il}^2 A_site_{i,d}
      D_pred <- crossprod(P$X_work^2, A_site) * (C != 0) # q x k
      z_a <- colSums(D_pred^2)
      ra <- ifelse(z_a > 0, pmin(1, pmax(1 / s_c, colSums(D_pred)^2 / (s_c * z_a))), 1)
    } else {
      # Dense predictors: conditional Fisher info along orthonormal Q_X directions
      D_q <- crossprod(P$Q_X^2, A_site) # q_eff x k
      z_a <- colSums(D_q^2)
      ra <- ifelse(z_a > 0, pmin(1, pmax(1 / s_c, colSums(D_q)^2 / (s_c * z_a))), 1)
    }
  }

  code <- (if (P$sparse_c) log(q) + lchoose(q, colSums(C != 0)) else 0) +
          (if (P$sparse_v) log(p) + lchoose(p, colSums(V != 0)) else 0)
  w_thr <- if (!is.null(P$wishart_threshold) && P$ic == "support" && !P$any_sparse) P$wishart_threshold else NULL
  grda_component_price(s_c, s_v, strength, P$ic, ra, rb, code, P$alpha,
                       wishart_threshold = w_thr)
}
