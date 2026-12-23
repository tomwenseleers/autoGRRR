# For matrices and for any matricisation of a CP tensor, the discarded
# singular energy lower-bounds the residual under a rank cap. Cuts are
# alternative bounds on a single residual, so take their maximum.
.ev_cuts <- function(d, cuts) {
    M <- length(d)
    if (M < 2L || any(d < 1L)) stop("Supply a matrix or a higher-order array.")
    if (is.null(cuts)) {
        cuts <- if (M == 2L) list(1L) else as.list(seq_len(M))
        if (M == 4L) {
            cuts <- c(cuts, list(1:2, c(1L,3L), c(1L,4L)))
        } else if (M > 4L) {
            # Include a balanced partition without enumerating exponentially
            # many subsets. An explicit list can override this choice.
            sides <- c(1,1)
            A <- integer()
            for (j in order(d, decreasing = TRUE)) {
                i <- which.min(sides)
                sides[i] <- sides[i]*d[j]
                if (i == 1L) A <- c(A, j)
            }
            if (length(A) < M) cuts <- c(cuts, list(A))
        }
    }
    if (!is.list(cuts) || !length(cuts)) stop("cuts must be a nonempty list.")
    modes <- seq_len(M)
    cuts <- lapply(cuts, function(A) {
        if (!is.numeric(A) || !length(A) || length(A) >= M ||
            any(!A %in% modes) || anyDuplicated(A)) stop("Each cut must be a proper set of modes.")
        A <- sort(as.integer(A))
        if (1L %in% A) A else setdiff(modes,A)
    })
    unique(cuts)
}

.ev_spectra <- function(y, cuts) {
    d <- dim(y)
    if (!is.numeric(y) || any(!is.finite(y))) stop("A complete finite numeric array is required.")
    cuts <- .ev_cuts(d, cuts)
    lapply(cuts, function(A) {
        B <- setdiff(seq_along(d), A)
        if (prod(d[A]) > prod(d[B])) { tmp <- A; A <- B; B <- tmp }
        mat <- matrix(aperm(y,c(A,B)), nrow = prod(d[A]))
        list(cut = paste(paste(A,collapse=","),paste(B,collapse=","),sep="|"),
             rows = nrow(mat), cols = ncol(mat), d = svd(mat, nu = 0L, nv = 0L)$d)
    })
}

.ev_ranks <- function(ranks) {
    if (!is.numeric(ranks) || !length(ranks) || any(!is.finite(ranks)) ||
        any(ranks < 0 | ranks != floor(ranks)) || anyDuplicated(ranks))
        stop("Supply distinct nonnegative integer ranks.")
    ranks
}

.ev_tails <- function(spectra, ranks) {
    ranks <- .ev_ranks(ranks)
    out <- vapply(spectra, function(s) {
        energy <- c(rev(cumsum(rev(s$d^2))), 0)
        energy[pmin(length(energy), ranks + 1)]
    }, numeric(length(ranks)))
    dim(out) <- c(length(ranks),length(spectra))
    colnames(out) <- vapply(spectra, function(s) s$cut, character(1))
    out
}

#' Test Gaussian rank caps on an independent replicate
#'
#' A split likelihood ratio for the composite null that the mean minus
#' \code{baseline} has matrix rank (or real CP rank) at most each specified
#' value. All directions may vary under the null. The response has complete
#' independent Gaussian entries with a common variance. The alternative
#' \code{prediction}, variance, baseline, ranks and weights must be fixed
#' without examining the validation outcomes.
#'
#' @param y Complete numeric validation matrix or array.
#' @param prediction Full mean on the response scale from independent training.
#' @param ranks Distinct nonnegative rank caps for the null hypotheses.
#' @param dispersion Positive variance of the training predictive density.
#' @param unknown_scale If true (default), maximise the null density also over
#'   all positive common variances. If false, \code{dispersion} must be known.
#' @param baseline Scalar or array of fixed offsets on the response scale.
#' @param cuts Optional list of nonempty proper sets of mode indices. The
#'   default considers all cuts up to order four. For higher orders it
#'   considers singleton cuts and an approximately balanced split.
#' @param design Optional fixed predictor matrix for a matrix response.
#'   With this argument the rank cap applies to the regression coefficient
#'   matrix. The mean is baseline plus design times that matrix, plus any
#'   unpenalised nuisance contribution.
#' @param nuisance Optional fixed matrix of unpenalised predictors with
#'   unrestricted response-specific coefficients, e.g. a column of ones.
#'   One row per observation. Only for a matrix response.
#' @param alpha Overall target error rate.
#' @param control Weighted Bonferroni (\code{"FWER"}) or weighted e-BH
#'   (\code{"FDR"}). Both allow dependence across hypotheses.
#' @param weights Positive weights summing to one, one per cap.
#' @details
#' For each cap, the largest matrix tail energy across cuts lower-bounds
#' the null residual. It is exact for an unrestricted matrix rank constraint.
#' Using this bound in the denominator is conservative for CP and more
#' restricted models. A zero residual bound with unknown variance gives an
#' infinite denominator and an e-value of zero. The test allows every
#' low-rank mean around the specified baseline when the designs are omitted.
#' With matrix designs the residual after projecting out the nuisance space
#' is decomposed into an orthogonal residual and the singular tail in the
#' residualised predictor space. A complete orthogonal basis for the QR
#' columns can enlarge a rank-deficient design, which is conservative.
#' Estimated baselines remain frozen parts of the null.
#' No standardisation or centring of validation observations is implicit.
#' \code{adjusted} is the smallest nominal level for selection by the
#' chosen rule. The e-BH value is not a family-wise adjusted p-value.
#' @return Data frame with \code{rank}, \code{rss_lower}, \code{log_e},
#'   \code{e_value}, conservative raw and Holm p-values, adjusted decision
#'   level, allocation, log threshold, control and \code{confirmed}.
#'   A confirmation rejects the indicated rank cap.
#' @references Wasserman, Ramdas and Balakrishnan (2020), Universal inference,
#'   \doi{10.1073/pnas.1922664117}. Wang and Ramdas (2022), False discovery
#'   rate control with e-values, \doi{10.1111/rssb.12489}.
#' @examples
#' set.seed(13)
#' signal <- outer(seq(-3, 3, length.out = 14), c(-2, 1, 2, 3))
#' test <- signal + matrix(rnorm(length(signal)), nrow(signal))
#' validate_rank(test, signal, 0:2, dispersion = 1)
#' @export
validate_rank <- function(y, prediction, ranks, dispersion, unknown_scale = TRUE,
                          baseline = 0, cuts = NULL, alpha = .05,
                          control = c("FWER", "FDR"), weights = NULL,
                          design = NULL, nuisance = NULL) {
    if (!is.numeric(y) || !is.numeric(prediction) || !identical(dim(y), dim(prediction)) ||
        length(dim(y)) < 2L || any(!is.finite(prediction))) stop("Check prediction and response dimensions and values.")
    if (!is.numeric(dispersion) || length(dispersion) != 1L || !is.finite(dispersion) ||
        dispersion <= 0 || !is.logical(unknown_scale) || length(unknown_scale) != 1L ||
        is.na(unknown_scale)) stop("Check dispersion and unknown_scale.")
    ranks <- .ev_ranks(ranks)
    plan <- .ev_choices(alpha, control, weights, length(ranks))
    H <- y - array(.ev_array(baseline, dim(y), "baseline"), dim(y))
    if (any(!is.finite(H))) stop("A complete finite response and baseline are required.")
    energy <- sum(H^2)
    outside <- 0
    if (!is.null(design) || !is.null(nuisance)) {
        if (!is.matrix(y)) stop("Regression designs require a matrix response.")
        check <- function(A) {
            if (!is.numeric(A) || !is.matrix(A) || nrow(A) != nrow(y) ||
                !ncol(A) || any(!is.finite(A)))
                stop("Use finite numeric design matrices with one row per response row.")
        }
        if (!is.null(design)) check(design)
        if (!is.null(nuisance)) {
            check(nuisance)
            U <- qr.Q(qr(nuisance, LAPACK = TRUE))
            H <- H - U %*% crossprod(U, H)
            if (!is.null(design)) design <- design - U %*% crossprod(U, design)
        }
        if (!is.null(design)) {
            Q <- qr.Q(qr(design, LAPACK = TRUE))
            projected <- crossprod(Q, H)
            outside <- sum((H - Q %*% projected)^2)
            H <- projected
        }
    }
    tails <- .ev_tails(.ev_spectra(H, cuts), ranks)
    rss0 <- outside + apply(tails, 1L, max)
    # A true zero may appear as roundoff in a nominally singular SVD.
    rss0[rss0 <= 64*.Machine$double.eps*energy] <- 0
    rss1 <- sum((y-prediction)^2)
    N <- length(y)
    log_e <- if (unknown_scale) {
        (N * (1 + log(rss0/N) - log(dispersion)) - rss1/dispersion)/2
    } else (rss0-rss1)/(2*dispersion)
    data.frame(rank = ranks, rss_lower = rss0, .ev_decide(log_e, plan))
}
