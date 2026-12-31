# Build orthonormal contrast basis H_pi (K x (K-1)) orthogonal to sqrt(pi)
.lda_contrast_basis <- function(counts) {
  K <- length(counts)
  sp <- sqrt(counts / sum(counts))
  P_perp <- diag(K) - tcrossprod(sp)
  sv <- svd(P_perp)
  sv$u[, seq_len(K - 1L), drop = FALSE]
}

#' Fisher Linear Discriminant Analysis (and High-Dimensional Sparse LDA) via GRDA
#'
#' Fits classical Fisher linear discriminant analysis (LDA), partial LDA
#' (conditioning on nuisance covariates \code{W}), or high-dimensional sparse
#' LDA (\eqn{q > n}) with automatic canonical rank selection
#' (\eqn{k \le \min(q, K - 1)}) by optimal scoring inside
#' \code{\link{grrr}}.
#'
#' Constructing the exact orthonormal optimal-scoring response matrix
#' \eqn{Y_{\mathrm{orth}} = G D_n^{-1/2} H_\pi \in \mathbb{R}^{n \times (K-1)}}
#' (where \eqn{G} is the \eqn{n \times K} class indicator matrix and
#' \eqn{H_\pi} spans \eqn{\{\pi^{1/2}\}^\perp}), Gaussian \code{grrr()}
#' recovers the Fisher discriminant subspace when the unregularised
#' within-class covariance is nonsingular, the fit retains all discriminant
#' directions and there is no adjustment or sparsity. Reducing the selected
#' rank, conditioning on \code{W}, ridge regularisation and predictor
#' selection each change the fitted rule.
#'
#' @param X Numeric predictor matrix or data frame (\eqn{n \times q}).
#' @param group Factor (or vector coercible to factor) of length \eqn{n} giving
#'   the class labels (\eqn{K \ge 2} classes).
#' @param W Optional \eqn{n \times r} conditioning covariate matrix.
#' @param sparse Predictor sparsity specification passed to
#'   \code{\link{grrr}} (\code{FALSE} for dense Fisher LDA, or
#'   \code{"predictors"} for high-dimensional sparse LDA).
#' @param ridge_c Optional dimensionless ridge penalty on canonical weights
#'   \code{C} (helpful for collinear or \eqn{q > n} predictors).
#' @param ic Rank-selection criterion (\code{"prediction"}, \code{"support"},
#'   \code{"bic"}, or \code{"chen_li"}).
#' @param prior Optional numeric vector of class prior probabilities summing to
#'   1 (defaults to empirical training class proportions).
#' @param ... Additional arguments forwarded to \code{\link{grrr}}.
#' @return An object of class \code{"grda_lda"} containing the underlying
#'   \code{autoGRRR} fit (\code{$grda}), canonical training scores
#'   (\code{$scores}), class centroids (\code{$centroids}), pooled within-class
#'   covariance (\code{$cov_within}), class priors (\code{$prior}), and class
#'   levels (\code{$levels}).
#' @example examples/grda_lda.R
#' @export
grda_lda <- function(X, group, W = NULL, sparse = FALSE, ridge_c = NULL,
                     ic = c("prediction", "support", "bic", "chen_li"),
                     prior = NULL, ...) {
  ic <- match.arg(ic)
  if (is.data.frame(X)) X <- as.matrix(X)
  if (inherits(X, "sparseMatrix")) X <- as.matrix(X)
  X <- as.matrix(X); storage.mode(X) <- "double"
  g <- as.factor(group)
  n <- nrow(X)
  stopifnot(length(g) == n, !anyNA(g))
  lvls <- levels(g)
  K <- length(lvls)
  if (K < 2L) stop("group must contain at least 2 distinct classes.")
  counts <- as.numeric(table(g))
  if (any(counts == 0)) {
    g <- droplevels(g); lvls <- levels(g); K <- length(lvls)
    counts <- as.numeric(table(g))
  }
  if (is.null(prior)) {
    prior <- counts / sum(counts)
  } else {
    stopifnot(length(prior) == K, all(is.finite(prior)), all(prior > 0))
    prior <- prior / sum(prior)
  }
  names(prior) <- lvls

  G <- matrix(0, n, K)
  G[cbind(seq_len(n), as.integer(g))] <- 1
  H_pi <- .lda_contrast_basis(counts)
  Y_orth <- sweep(G, 2L, 1 / sqrt(counts), "*") %*% H_pi
  rownames(Y_orth) <- rownames(X)
  colnames(Y_orth) <- paste0("Contrast", seq_len(K - 1L))

  # For two classes, retain both scaled indicators. After centring
  # they carry only one contrast and meet the minimum response width.
  use_full_G <- (K == 2L)
  if (use_full_G) {
    Y_fit <- sweep(G, 2L, 1 / sqrt(counts), "*")
    rownames(Y_fit) <- rownames(X); colnames(Y_fit) <- lvls
    dots <- list(...)
    if (is.null(dots$max_rank)) dots$max_rank <- 1L
    fit <- do.call(grrr, c(list(
      Y = Y_fit, X = X, W = W, family = stats::gaussian(),
      sparse = sparse, ridge_c = ridge_c, ic = ic,
      column_intercept = TRUE, row_intercept = FALSE
    ), dots))
  } else {
    fit <- grrr(Y_orth, X, W = W, family = stats::gaussian(),
                        sparse = sparse, ridge_c = ridge_c, ic = ic,
                        column_intercept = TRUE, row_intercept = FALSE, ...)
  }

  k <- fit$k
  if (k > 0L) {
    Z_tr <- .compute_new_scores(fit, X, W)
    rownames(Z_tr) <- rownames(X)
    colnames(Z_tr) <- paste0("LD", seq_len(k))
    centroids <- matrix(0, K, k, dimnames = list(lvls, colnames(Z_tr)))
    Z_res <- Z_tr
    for (ci in seq_len(K)) {
      idx <- which(as.integer(g) == ci)
      mc <- colMeans(Z_tr[idx, , drop = FALSE])
      centroids[ci, ] <- mc
      Z_res[idx, ] <- sweep(Z_tr[idx, , drop = FALSE], 2L, mc, "-")
    }
    cov_w <- crossprod(Z_res) / max(1, n - K)
    # Minimal ridge stabiliser only if covariance is near-singular (leaves regular LDA exact)
    eig_w <- eigen(cov_w, symmetric = TRUE)
    lam_max <- max(1e-12, max(eig_w$values))
    if (min(eig_w$values) < 1e-8 * lam_max) {
      cov_w <- cov_w + diag(1e-6 * lam_max, k)
    }
    inv_cov_w <- solve(cov_w)
  } else {
    Z_tr <- matrix(0, n, 0L, dimnames = list(rownames(X), character(0)))
    centroids <- matrix(0, K, 0L, dimnames = list(lvls, character(0)))
    cov_w <- matrix(0, 0L, 0L)
    inv_cov_w <- matrix(0, 0L, 0L)
  }

  structure(list(
    grda = fit,
    k = k,
    K = K,
    levels = lvls,
    group = g,
    prior = prior,
    scores = Z_tr,
    centroids = centroids,
    cov_within = cov_w,
    inv_cov_within = inv_cov_w,
    C = fit$C,
    n = n,
    q = ncol(X)
  ), class = "grda_lda")
}

#' Predict class labels, posterior probabilities, or canonical scores from grda_lda
#'
#' @param object A fitted \code{grda_lda} object.
#' @param newdata Optional new predictor matrix \code{X_new} (\code{n_new x q}).
#'   If \code{NULL}, predicts on the training scores.
#' @param W_new Optional new conditioning matrix when fitted with \code{W}.
#' @param type One of \code{"class"}, \code{"posterior"}, or \code{"scores"}.
#' @param ... Reserved for S3 compatibility.
#' @return A factor of predicted classes (\code{"class"}), an
#'   \eqn{n_{\mathrm{new}} \times K} posterior probability matrix
#'   (\code{"posterior"}), or an \eqn{n_{\mathrm{new}} \times k} canonical score
#'   matrix (\code{"scores"}).
#' @example examples/predict.grda_lda.R
#' @export
predict.grda_lda <- function(object, newdata = NULL, W_new = NULL,
                             type = c("class", "posterior", "scores"), ...) {
  type <- match.arg(type)
  Z <- if (is.null(newdata)) object$scores else {
    z <- .compute_new_scores(object$grda, newdata, W_new)
    if (ncol(z) > 0L) colnames(z) <- paste0("LD", seq_len(ncol(z)))
    if (!is.null(rownames(newdata))) rownames(z) <- rownames(newdata)
    z
  }
  if (type == "scores") return(Z)
  n_out <- nrow(Z)
  K <- object$K
  if (object$k == 0L) {
    post <- matrix(rep(object$prior, each = n_out), n_out, K,
                   dimnames = list(rownames(Z), object$levels))
  } else {
    log_p <- matrix(0, n_out, K, dimnames = list(rownames(Z), object$levels))
    invS <- object$inv_cov_within
    for (ci in seq_len(K)) {
      diff <- sweep(Z, 2L, object$centroids[ci, ], "-")
      md2 <- rowSums((diff %*% invS) * diff)
      log_p[, ci] <- -0.5 * md2 + log(object$prior[ci])
    }
    rmax <- apply(log_p, 1L, max)
    ex <- exp(log_p - rmax)
    post <- ex / rowSums(ex)
  }
  if (type == "posterior") return(post)
  factor(object$levels[max.col(post, ties.method = "first")], levels = object$levels)
}

#' Print a fitted grda_lda object
#'
#' @param x A fitted \code{grda_lda} object.
#' @param ... Reserved for S3 compatibility.
#' @return The object, invisibly.
#' @usage \method{print}{grda_lda}(x, ...)
#' @example examples/print.grda_lda.R
#' @export
print.grda_lda <- function(x, ...) {
  cat(sprintf("grda_lda | n = %d, q = %d, K = %d classes (%s)\n",
              x$n, x$q, x$K, paste(x$levels, collapse = ", ")))
  cat(sprintf("Canonical rank k = %d (max %d) | active predictors = %d | %s\n",
              x$k, min(x$grda$q_eff, x$K - 1L),
              if (x$k > 0L) sum(rowSums(x$C != 0) > 0) else 0L,
              x$grda$solver))
  invisible(x)
}

#' Reduced-Rank Multinomial Logistic Discriminant Analysis via GRDA
#'
#' Fits reduced-rank multinomial logistic regression / logistic
#' discriminant analysis with automatic canonical rank selection
#' (\eqn{k \le \min(q, K - 1)}), optional conditioning covariates \code{W}, and
#' optional high-dimensional \eqn{\ell_0} predictor selection
#' (\code{sparse = "predictors"}) by exploiting Baker's (1994) exact
#' Poisson--Multinomial equivalence inside \code{\link{grrr}}
#' (\code{family = poisson("log"), column_intercept = TRUE, row_intercept = TRUE}).
#'
#' Because the Poisson log-likelihood has known unit dispersion
#' (\eqn{\phi \equiv 1}), automatic rank and support selection require no
#' variance estimation even when \eqn{q \gg n}, and the coupled row intercept
#' \eqn{\beta_{\mathrm{row}}} enforces exact softmax normalisation
#' \eqn{\sum_{c=1}^K \hat{\pi}_{ic} = 1} at every iteration.
#'
#' @param X Numeric predictor matrix or data frame (\eqn{n \times q}).
#' @param group Factor (or vector coercible to factor) of length \eqn{n} giving
#'   the class labels (\eqn{K \ge 2} classes).
#' @param W Optional \eqn{n \times r} conditioning covariate matrix.
#' @param sparse Predictor sparsity specification passed to
#'   \code{\link{grrr}} (\code{FALSE} for dense reduced-rank multinomial
#'   logistic regression, or \code{"predictors"} for \eqn{q > n} sparse
#'   logistic discriminant analysis).
#' @param ridge_c Optional dimensionless ridge penalty on canonical weights
#'   \code{C}.
#' @param ic Rank-selection criterion (\code{"prediction"}, \code{"support"},
#'   \code{"bic"}, or \code{"chen_li"}).
#' @param ... Additional arguments forwarded to \code{\link{grrr}}.
#' @return An object of class \code{"grda_multinom"} wrapping the underlying
#'   \code{autoGRRR} Poisson--Multinomial fit (\code{$grda}).
#' @example examples/grda_multinom.R
#' @export
grda_multinom <- function(X, group, W = NULL, sparse = FALSE, ridge_c = NULL,
                          ic = c("prediction", "support", "bic", "chen_li"),
                          ...) {
  ic <- match.arg(ic)
  if (is.data.frame(X)) X <- as.matrix(X)
  if (inherits(X, "sparseMatrix")) X <- as.matrix(X)
  X <- as.matrix(X); storage.mode(X) <- "double"
  g <- as.factor(group)
  n <- nrow(X)
  stopifnot(length(g) == n, !anyNA(g))
  g <- droplevels(g)
  lvls <- levels(g)
  K <- length(lvls)
  if (K < 2L) stop("group must contain at least 2 distinct classes.")

  G <- matrix(0, n, K, dimnames = list(rownames(X), lvls))
  G[cbind(seq_len(n), as.integer(g))] <- 1

  dots <- list(...)
  if (is.null(dots$max_rank)) dots$max_rank <- min(15L, ncol(X), K - 1L)
  fit <- do.call(grrr, c(list(
    Y = G, X = X, W = W, family = stats::poisson(link = "log"),
    column_intercept = TRUE, row_intercept = TRUE,
    sparse = sparse, ridge_c = ridge_c, ic = ic
  ), dots))

  Z_tr <- if (fit$k > 0L) {
    z <- .compute_new_scores(fit, X, W)
    rownames(z) <- rownames(X)
    colnames(z) <- paste0("MLD", seq_len(fit$k))
    z
  } else {
    matrix(0, n, 0L, dimnames = list(rownames(X), character(0)))
  }

  structure(list(
    grda = fit,
    k = fit$k,
    K = K,
    levels = lvls,
    group = g,
    scores = Z_tr,
    C = fit$C,
    V = fit$V_scaled,
    alpha = fit$alpha,
    n = n,
    q = ncol(X)
  ), class = "grda_multinom")
}

#' Predict class labels, softmax probabilities, or scores from grda_multinom
#'
#' @param object A fitted \code{grda_multinom} object.
#' @param newdata Optional new predictor matrix \code{X_new} (\code{n_new x q}).
#'   If \code{NULL}, predicts on the training data.
#' @param W_new Optional new conditioning matrix when fitted with \code{W}.
#' @param type One of \code{"class"}, \code{"posterior"}, \code{"scores"}, or
#'   \code{"link"}.
#' @param ... Reserved for S3 compatibility.
#' @return Predicted factor (\code{"class"}), softmax probability matrix
#'   (\code{"posterior"}), canonical scores (\code{"scores"}), or linear
#'   predictors (\code{"link"}).
#' @example examples/predict.grda_multinom.R
#' @export
predict.grda_multinom <- function(object, newdata = NULL, W_new = NULL,
                                  type = c("class", "posterior", "scores", "link"),
                                  ...) {
  type <- match.arg(type)
  if (type == "scores") {
    if (is.null(newdata)) return(object$scores)
    z <- .compute_new_scores(object$grda, newdata, W_new)
    if (ncol(z) > 0L) colnames(z) <- paste0("MLD", seq_len(ncol(z)))
    if (!is.null(rownames(newdata))) rownames(z) <- rownames(newdata)
    return(z)
  }
  eta <- predict.autoGRRR(object$grda, newdata = newdata, W_new = W_new,
                              type = "link")
  colnames(eta) <- object$levels
  if (type == "link") return(eta)
  rmax <- apply(eta, 1L, max)
  ex <- exp(eta - rmax)
  post <- ex / rowSums(ex)
  colnames(post) <- object$levels
  if (type == "posterior") return(post)
  factor(object$levels[max.col(post, ties.method = "first")], levels = object$levels)
}

#' Print a fitted grda_multinom object
#'
#' @param x A fitted \code{grda_multinom} object.
#' @param ... Reserved for S3 compatibility.
#' @return The object, invisibly.
#' @usage \method{print}{grda_multinom}(x, ...)
#' @example examples/print.grda_multinom.R
#' @export
print.grda_multinom <- function(x, ...) {
  cat(sprintf("grda_multinom | n = %d, q = %d, K = %d classes (%s)\n",
              x$n, x$q, x$K, paste(x$levels, collapse = ", ")))
  cat(sprintf("Canonical rank k = %d (max %d) | active predictors = %d | Multinomial deviance = %.2f\n",
              x$k, min(x$grda$q_eff, x$K - 1L),
              if (x$k > 0L) sum(rowSums(x$C != 0) > 0) else 0L,
              x$grda$loss))
  invisible(x)
}

#' Distance-Based Redundancy Analysis (db-RDA / CAP) via Gower PCoA and GRDA
#'
#' Performs distance-based redundancy analysis (Legendre & Anderson, 1999;
#' equivalent to \code{vegan::capscale} / \code{vegan::dbrda}) from an
#' \eqn{n \times n} dissimilarity matrix or \code{\link[stats]{dist}} object
#' \code{D}. Applies Gower double-centring (with optional Lingoes or Cailliez
#' correction for non-Euclidean dissimilarities), extracts the positive
#' principal coordinate (PCoA) eigenvectors \eqn{Y_{\mathrm{PCoA}}}, and fits
#' \code{\link{grrr}} with automatic canonical rank selection, partial
#' conditioning (\code{W}), and optional sparse predictor selection.
#'
#' Note that because PCoA eigenvectors have unequal variances proportional to
#' their eigenvalues, automatic white-noise Wishart/Gavish--Donoho rank
#' calibration on \eqn{Y_{\mathrm{PCoA}}} is approximate; pairing with
#' \code{\link{permute_axes}} is recommended for formal axis testing, and for
#' raw count data fitting \code{grrr(..., family = grda_nb(), row_intercept = TRUE)}
#' avoids the dissimilarity step altogether.
#'
#' @param D A \code{\link[stats]{dist}} object or symmetric nonnegative
#'   \eqn{n \times n} dissimilarity matrix.
#' @param X Numeric predictor matrix or data frame (\eqn{n \times q}).
#' @param W Optional \eqn{n \times r} conditioning covariate matrix.
#' @param add Correction for negative Gower eigenvalues: \code{"none"} (default,
#'   retains positive real eigenvectors), \code{"lingoes"}, or \code{"cailliez"}.
#' @param eig_tol Relative threshold for retaining positive PCoA eigenvalues
#'   (default \code{1e-8}).
#' @param ... Additional arguments forwarded to \code{\link{grrr}}.
#' @return An object of class \code{c("grda_dbrda", "autoGRRR")} containing
#'   the full \code{autoGRRR} fit plus \code{pcoa_eig}, \code{pcoa_scores},
#'   \code{neg_eig_frac}, \code{add_method}, and \code{add_const}.
#' @example examples/grda_dbrda.R
#' @export
grda_dbrda <- function(D, X, W = NULL, add = c("none", "lingoes", "cailliez"),
                       eig_tol = 1e-8, ...) {
  add <- match.arg(add)
  Dm <- as.matrix(D)
  storage.mode(Dm) <- "double"
  n <- nrow(Dm)
  stopifnot(length(dim(Dm)) == 2L, n == ncol(Dm), n >= 4L,
            all(is.finite(Dm)), all(Dm >= 0))
  Dm <- 0.5 * (Dm + t(Dm))
  diag(Dm) <- 0

  gower_center <- function(D2) {
    rm <- rowMeans(D2)
    gm <- mean(rm)
    -0.5 * (D2 - outer(rm, rm, "+") + gm)
  }

  G <- gower_center(Dm * Dm)
  ev <- eigen(G, symmetric = TRUE)
  add_const <- 0

  if (add == "lingoes" && min(ev$values) < -1e-10) {
    add_const <- -min(ev$values)
    D2_corr <- Dm * Dm + 2 * add_const * (1 - diag(n))
    G <- gower_center(D2_corr)
    ev <- eigen(G, symmetric = TRUE)
  } else if (add == "cailliez" && min(ev$values) < -1e-10) {
    # Exact Cailliez (1983) 2n x 2n block matrix largest real eigenvalue
    G1 <- gower_center(Dm)
    M_block <- rbind(
      cbind(matrix(0, n, n), 2 * G),
      cbind(-diag(n), -4 * G1)
    )
    eigs_c <- eigen(M_block, only.values = TRUE)$values
    real_eigs <- Re(eigs_c[abs(Im(eigs_c)) < 1e-8])
    add_const <- max(0, max(real_eigs))
    D_corr <- Dm + add_const * (1 - diag(n))
    diag(D_corr) <- 0
    G <- gower_center(D_corr * D_corr)
    ev <- eigen(G, symmetric = TRUE)
  }

  pos_sum <- sum(ev$values[ev$values > 0])
  neg_sum <- sum(abs(ev$values[ev$values < 0]))
  neg_frac <- if (pos_sum + neg_sum > 0) neg_sum / (pos_sum + neg_sum) else 0

  keep <- ev$values > eig_tol * max(1e-12, ev$values[1L])
  if (sum(keep) < 2L) stop("Dissimilarity matrix has fewer than 2 positive PCoA axes.")
  Y_pcoa <- sweep(ev$vectors[, keep, drop = FALSE], 2L, sqrt(ev$values[keep]), "*")
  rownames(Y_pcoa) <- rownames(Dm)
  colnames(Y_pcoa) <- paste0("PCoA", seq_len(ncol(Y_pcoa)))

  fit <- grrr(Y_pcoa, X, W = W, family = stats::gaussian(),
                      column_intercept = TRUE, row_intercept = FALSE, ...)
  fit$pcoa_eig <- ev$values[keep]
  fit$pcoa_scores <- Y_pcoa
  fit$neg_eig_frac <- neg_frac
  fit$add_method <- add
  fit$add_const <- add_const
  class(fit) <- c("grda_dbrda", "autoGRRR")
  fit
}
