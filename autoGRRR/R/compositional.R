#' Extract centred log-ratio (CLR) response loadings from a autoGRRR fit
#'
#' Centres each response loading column of \code{object$V} (or
#' \code{object$V_scaled}) to sum to zero, placing log-link compositional
#' loadings on the canonical Aitchison CLR subspace
#' \eqn{\mathbf{1}_p^\top v_d = 0}. For dense fits fitted with
#' \code{row_intercept = TRUE}, the estimated loadings already satisfy this
#' zero-sum constraint identically.
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param scaled Logical; if \code{TRUE} (default), return singular-value-scaled
#'   loadings \code{V_scaled} centred per axis; if \code{FALSE}, return unit
#'   loadings \code{V} centred per axis.
#' @return A \eqn{p \times k} numeric matrix whose columns each sum to zero.
#' @example examples/clr_loadings.R
#' @export
clr_loadings <- function(object, scaled = TRUE) {
  stopifnot(inherits(object, "autoGRRR"))
  V <- if (isTRUE(scaled)) object$V_scaled else object$V
  if (is.null(V) || ncol(V) == 0L) return(matrix(0, object$p, 0L))
  out <- sweep(V, 2L, colMeans(V), "-")
  if (!is.null(object$col_names_Y)) rownames(out) <- object$col_names_Y
  colnames(out) <- colnames(V)
  out
}

#' Extract fitted or predicted relative-abundance compositions from a autoGRRR fit
#'
#' Computes row-normalised simplex compositions summing to \code{1} for every
#' sample. On log-link models (\code{poisson("log")}, \code{\link{grda_nb}()},
#' \code{Gamma("log")}), row intercepts \eqn{\beta_{\mathrm{row}, i}} cancel
#' identically in the softmax
#' \deqn{\hat{\pi}_{ij} = \frac{\exp(\hat{\eta}_{ij})}{\sum_{m=1}^p \exp(\hat{\eta}_{im})},}
#' so out-of-sample compositional predictions from \code{newdata} require no
#' knowledge of future sample sequencing depths.
#'
#' @param object A fitted \code{autoGRRR} object.
#' @param newdata Optional new predictor matrix \code{X_new} (\code{n_new x q}).
#'   If \code{NULL}, returns in-sample fitted compositions.
#' @param W_new Optional new conditioning matrix (\code{n_new x r}) when fitted
#'   with \code{W}.
#' @param offset_new Optional scalar or \code{n_new x p} offset for \code{newdata}.
#' @param shrink Logical; apply optimal singular-value shrinkage when available.
#' @return An \eqn{n \times p} (or \eqn{n_{\mathrm{new}} \times p}) numeric
#'   matrix of nonnegative proportions whose rows sum to 1.
#' @example examples/fitted_compositions.R
#' @export
fitted_compositions <- function(object, newdata = NULL, W_new = NULL,
                                offset_new = NULL, shrink = FALSE) {
  stopifnot(inherits(object, "autoGRRR"))
  if (!is.null(object$family$link) && object$family$link == "log") {
    eta <- predict.autoGRRR(object, newdata = newdata, W_new = W_new,
                                offset_new = offset_new, type = "link",
                                shrink = shrink)
    rmax <- apply(eta, 1L, max)
    ex <- exp(eta - rmax)
    rs <- rowSums(ex)
    out <- ex / ifelse(rs > 0, rs, 1)
  } else {
    mu <- predict.autoGRRR(object, newdata = newdata, W_new = W_new,
                               offset_new = offset_new, type = "response",
                               shrink = shrink)
    if (any(mu < 0)) {
      stop("fitted_compositions() requires a log-link model or nonnegative fitted means.")
    }
    rs <- rowSums(mu)
    out <- mu / ifelse(rs > 0, rs, 1)
  }
  if (is.null(newdata) && !is.null(object$row_names_Y)) rownames(out) <- object$row_names_Y
  if (!is.null(newdata) && !is.null(rownames(newdata))) rownames(out) <- rownames(newdata)
  if (!is.null(object$col_names_Y)) colnames(out) <- object$col_names_Y
  out
}

#' Compositional log-ratio and contrast transformations for closed data
#'
#' Transforms a nonnegative compositional matrix \code{y} (\eqn{n \times p})
#' into unconstrained Euclidean coordinates for Gaussian RDA or benchmarking
#' against likelihood-based compositional GRDA. Supports centred log-ratio
#' (\code{"clr"}), isometric log-ratio (\code{"ilr"}, Helmert orthonormal
#' basis), centred arcsine contrast (\code{"cac"}, Zhang et al. 2024, which
#' requires no pseudocount on exact zeros), and additive log-ratio
#' (\code{"alr"}).
#'
#' @param y Nonnegative numeric matrix, data frame, or sparse
#'   \code{Matrix::dgCMatrix} (\eqn{n \times p}).
#' @param method One of \code{"clr"}, \code{"ilr"}, \code{"cac"}, or \code{"alr"}.
#' @param pseudocount Nonnegative additive pseudocount used for log-ratio
#'   methods (\code{"clr"}, \code{"ilr"}, \code{"alr"}) when \code{y} contains
#'   zeros (default \code{0.5}). Ignored for \code{"cac"}.
#' @param ref Integer reference column index for \code{"alr"} (default
#'   \code{ncol(y)}).
#' @return A numeric matrix of transformed coordinates (\eqn{n \times p} for
#'   \code{"clr"} and \code{"cac"}; \eqn{n \times (p - 1)} for \code{"ilr"} and
#'   \code{"alr"}).
#' @example examples/coda_transform.R
#' @export
coda_transform <- function(y, method = c("clr", "ilr", "cac", "alr"),
                           pseudocount = 0.5, ref = ncol(y)) {
  method <- match.arg(method)
  if (inherits(y, "sparseMatrix")) y <- as.matrix(y)
  y <- as.matrix(y); storage.mode(y) <- "double"
  if (length(dim(y)) != 2L || ncol(y) < 2L)
    stop("y must be a 2-D matrix with at least 2 columns.")
  if (any(!is.finite(y)) || any(y < 0))
    stop("y must contain finite nonnegative entries.")
  n <- nrow(y); p <- ncol(y)
  rn <- rownames(y); cn <- colnames(y)

  if (method == "cac") {
    rs <- rowSums(y)
    if (any(rs <= 0)) stop("All rows must have strictly positive totals for CAC.")
    pr <- sweep(y, 1L, rs, "/")
    a <- asin(sqrt(pmin(pmax(pr, 0), 1)))
    out <- sweep(a, 1L, rowMeans(a), "-")
    rownames(out) <- rn; colnames(out) <- cn
    return(out)
  }

  yp <- y
  if (any(yp == 0)) {
    if (!is.numeric(pseudocount) || length(pseudocount) != 1L || pseudocount <= 0)
      stop("Supply a strictly positive pseudocount when y contains zeros.")
    yp <- yp + pseudocount
  }
  ly <- log(yp)

  if (method == "clr") {
    out <- ly - rowMeans(ly)
    rownames(out) <- rn; colnames(out) <- cn
    return(out)
  }

  if (method == "alr") {
    ref <- as.integer(ref)
    if (length(ref) != 1L || ref < 1L || ref > p) stop("ref must be in 1..ncol(y).")
    out <- sweep(ly[, -ref, drop = FALSE], 1L, ly[, ref], "-")
    rownames(out) <- rn
    if (!is.null(cn)) colnames(out) <- paste0(cn[-ref], "/", cn[ref])
    return(out)
  }

  # Isometric log-ratio (ILR) via exact orthonormal Helmert contrast matrix (p x (p-1))
  H <- matrix(0, p, p - 1L)
  for (j in seq_len(p - 1L)) {
    H[seq_len(j), j] <- 1 / sqrt(j * (j + 1))
    H[j + 1L, j] <- -j / sqrt(j * (j + 1))
  }
  out <- ly %*% H
  rownames(out) <- rn
  colnames(out) <- paste0("ILR", seq_len(p - 1L))
  attr(out, "ilr_basis") <- H
  out
}
