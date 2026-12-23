# Split likelihood ratios. This file is shared by the three independently
# installable packages. Keep all comparisons in natural log units.
.ev_choices <- function(alpha, control, weights, k) {
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) stop("alpha must be strictly between 0 and 1.")
    control <- match.arg(toupper(control), c("FWER", "FDR"))
    if (is.null(weights)) weights <- rep(1 / max(k, 1L), k)
    if (!is.numeric(weights) || length(weights) != k || any(!is.finite(weights)) ||
        any(weights <= 0) || (k && abs(sum(weights) - 1) > 1e-10))
        stop("Supply one positive, preassigned weight per hypothesis, summing to one.")
    if (k) weights <- as.numeric(weights / sum(weights))
    list(alpha = alpha, control = control, weights = weights)
}

.ev_decide <- function(log_e, plan) {
    m <- length(log_e)
    w <- plan$weights
    ok <- !is.na(log_e)
    # An untestable hypothesis stays in the family with its original weight.
    z <- log_e + log(w)
    z[!ok] <- -Inf
    score <- -z
    r <- 1L
    if (plan$control == "FDR" && m) {
        # Weighted e-BH on m*w_j*E_j. Ties share the least adjusted level.
        ord <- order(z, decreasing = TRUE)
        required <- -z[ord] - log(seq_len(m))
        score[ord] <- rev(cummin(rev(required)))
        r <- max(c(1L, which(required <= log(plan$alpha))))
    }
    selected <- score <= log(plan$alpha)
    adjusted <- exp(pmin(0, score))
    raw <- exp(pmin(0, -log_e))
    holm <- stats::p.adjust(replace(raw, !ok, 1), method = "holm")
    selected[!ok] <- adjusted[!ok] <- holm[!ok] <- NA
    data.frame(log_e = log_e, e_value = exp(log_e), p_value = raw,
               p_holm = holm, adjusted = adjusted, allocation = w,
               threshold = -log(plan$alpha) - log(w) - log(r),
               control = rep(plan$control, m), confirmed = selected,
               stringsAsFactors = FALSE)
}

.ev_array <- function(x, dims, what, default = 1) {
    if (is.null(x)) x <- default
    if (inherits(x, "Matrix")) x <- as.matrix(x)
    if (!is.numeric(x) || !(length(x) == 1L ||
        identical(as.integer(dim(x)), as.integer(dims))))
        stop(what, " must be numeric, scalar or have the response dimensions.")
    if (length(x) == 1L) rep(as.numeric(x), prod(dims)) else as.numeric(x)
}

.ev_check <- function(y, eta, trials, family, dims) {
    if (!is.numeric(y) || !identical(as.integer(dim(y)), as.integer(dims)))
        stop("The validation response must be numeric with the required dimensions.")
    y <- as.numeric(y)
    if (any(is.nan(y)) || any(is.infinite(y))) stop("Only NA can mark missing responses.")
    ix <- which(!is.na(y))
    if (!length(ix)) stop("No observed validation cells.")
    y <- y[ix]
    w <- .ev_array(trials, dims, "trials")[ix]
    if (any(!is.finite(w)) || any(w < 1 | w != floor(w)))
        stop("Observed trial totals must be positive integers.")
    if (length(eta) != prod(dims) || any(!is.finite(eta[ix])))
        stop("Predictions must be finite at the observed cells.")
    fam <- family$family
    if (startsWith(tolower(fam), "negative binomial")) fam <- "nb"
    if (fam %in% c("binomial", "quasibinomial")) {
        if (any(y < 0 | y > 1) ||
            (fam == "binomial" && any(abs(y * w - round(y * w)) > 1e-7)))
            stop("Supply binomial proportions compatible with trials.")
    } else if (any(w != 1)) stop("Only binomial families use trial totals.")
    if (fam %in% c("poisson", "nb") && any(y < 0 | y != floor(y)))
        stop("Nonnegative integer counts required.")
    if (fam == "quasipoisson" && any(y < 0)) stop("Nonnegative responses required.")
    if (fam %in% c("Gamma", "inverse.gaussian") && any(y <= 0))
        stop("Positive responses required.")
    list(y = y, w = w, ix = ix, fam = fam)
}

# Full predictive log density in the original response coordinates.
# For binomial observations probabilities refer to integer success counts.
.ev_softplus <- function(x) pmax(0, x) + log1p(exp(-abs(x)))

.ev_ll <- function(y, mu, w, fam, phi, theta, eta, link) {
    if (fam == "binomial") {
        s <- round(w*y)
        if (link == "logit")
            return(lchoose(w, s) - s*.ev_softplus(-eta) - (w-s)*.ev_softplus(eta))
        if (link %in% c("probit", "cauchit", "cloglog")) {
            if (link == "cloglog") {
                a <- log(-expm1(-exp(eta)))
                a[eta < -36] <- eta[eta < -36]
                b <- -exp(eta)
            } else {
                F0 <- if (link == "probit") stats::pnorm else stats::pcauchy
                a <- F0(eta, log.p = TRUE)
                b <- F0(eta, lower.tail = FALSE, log.p = TRUE)
            }
            return(lchoose(w, s) + ifelse(s == 0, 0, s*a) +
                       ifelse(s == w, 0, (w-s)*b))
        }
    }
    if (link == "log" && fam %in% c("poisson","nb") && any(mu == 0)) {
        # The mean can underflow without the log probability underflowing.
        if (fam == "poisson") return(y*eta - mu - lgamma(y+1))
        a <- eta - log(theta)
        return(lchoose(y+theta-1, y) - theta*.ev_softplus(a) - y*.ev_softplus(-a))
    }
    switch(fam,
        gaussian = stats::dnorm(y, mu, sqrt(phi), log = TRUE),
        poisson = stats::dpois(y, mu, log = TRUE),
        binomial = stats::dbinom(round(w*y), w, mu, log = TRUE),
        nb = stats::dnbinom(y, size = theta, mu = mu, log = TRUE),
        Gamma = stats::dgamma(y, shape = 1/phi, scale = mu*phi, log = TRUE),
        inverse.gaussian = -0.5 * (log(2*pi) + log(phi) + 3*log(y) +
                                        (y/mu - 1)^2/(phi*y)),
        rep(NA_real_, length(y)))
}

.ev_mu <- function(eta, f, fam) {
    if (any(!is.finite(eta))) return(NULL)
    if (identical(f$link, "log")) {
        mu <- exp(eta)
    } else if (identical(f$link, "logit")) {
        mu <- stats::plogis(eta)
    } else mu <- suppressWarnings(f$linkinv(eta))
    if (length(mu) != length(eta) || any(!is.finite(mu))) return(NULL)
    # Include the point-mass limits of Poisson, NB and binomial models.
    if (fam %in% c("poisson","nb","quasipoisson") && any(mu < 0)) return(NULL)
    if (fam %in% c("binomial","quasibinomial") && any(mu < 0 | mu > 1)) return(NULL)
    if (fam %in% c("Gamma","inverse.gaussian") && any(mu <= 0)) return(NULL)
    if (!fam %in% c("poisson","nb","binomial","quasibinomial","quasipoisson") &&
        (!isTRUE(f$valideta(eta)) || !isTRUE(f$validmu(mu)))) return(NULL)
    mu
}

.ev_group <- function(x, g) {
    as.numeric(rowsum(x, g, reorder = FALSE))
}

# Gaussian log e-value for data whitened by the frozen alternative SD.
# The alternative is a probability density, even when its scale was trained.
# r0 can be residuals under a larger null linear space. No degrees-of-freedom
# correction is used in the likelihood supremum.
.ev_gauss <- function(r1, r0, unknown, groups = NULL, dimension = length(r1)) {
    if (!dimension) return(0)
    if (!unknown) return(sum((r0 - r1) * (r0 + r1))/2)
    if (is.null(groups)) {
        rss <- sum(r0^2)
        return((dimension * (1 + log(rss/dimension)) - sum(r1^2))/2)
    }
    rss <- .ev_group(r0^2, groups)
    nn <- .ev_group(rep(1, length(r0)), groups)
    (sum(nn * (1 + log(rss/nn))) - sum(r1^2))/2
}

.ev_row_residual <- function(r, row, sd) {
    sw <- 1/sd
    fitted <- .ev_group(r * sw, row) / .ev_group(sw^2, row)
    r - sw * fitted[match(row, unique(row))]
}

# Conditional log likelihood apart from the multinomial combinatorial term.
.ev_cond <- function(eta, y, row) {
    rows <- split(seq_along(y), row)
    sum(vapply(rows, function(ii) {
        a <- eta[ii] - max(eta[ii])
        sum(y[ii] * (a - log(sum(exp(a)))))
    }, numeric(1)))
}

.ev_logratio <- function(alt, null) {
    if (anyNA(alt) || anyNA(null)) return(NA_real_)
    # If both joint likelihoods are zero use the conservative value zero.
    if (any(alt == -Inf)) return(-Inf)
    if (any(null == -Inf)) return(Inf)
    sum(alt - null)
}

.ev_nb_size <- function(object) {
    size <- object[["theta_vec"]]
    if (is.null(size)) size <- object[["theta"]]
    if (is.null(size)) {
        env <- environment(object$family$variance)
        if (!is.null(env) && exists(".Theta", envir = env, inherits = FALSE))
            size <- get(".Theta", envir = env, inherits = FALSE)
    }
    size
}

# Profile an unknown NB2 size t without relying on a numerical local maximum.
# At integer y the saturated log pmf s(t)=log f_t(y;y) is nondecreasing:
# s'(t)=sum_{j=0}^{y-1} 1/(t+j) - log(1+y/t) >= 0 by integration.
# The half-deviance h(t)=s(t)-log f_t(y;mu) is nondecreasing as well:
# h'(t)=u-1-log u >= 0, u=(t+y)/(t+mu). Thus for a <= t <= b
# log f_t(y;mu) <= s(b)-h(a), including the limits 0 and infinity.
# Each group has one size. Maximise over *intervals*, never just grid points.
.ev_nb_upper <- function(y, mu, groups, eta, link) {
    g <- if (is.null(groups)) rep(1L, length(y)) else groups
    previous <- rep(0, length(y))
    upper <- rep(-Inf, length(unique(g)))
    for (b in c(2^seq(-12, 18, by = .5), Inf)) {
        sat <- if (is.infinite(b)) stats::dpois(y, y, log = TRUE) else
            stats::dnbinom(y, size = b, mu = y, log = TRUE)
        upper <- pmax(upper, .ev_group(sat - previous, g))
        if (is.finite(b)) {
            ll <- .ev_ll(y, mu, 1, "nb", 1, b, eta, link)
            previous <- pmax(0, sat - ll)
        }
    }
    sum(upper)
}

# Orthonormal coordinates for the admissible changes to a reduced predictor.
# NULL denotes an unreliable basis. Never discard an almost-null direction
# to obtain a smaller denominator. A saturated likelihood is safe instead.
.ev_basis <- function(Z) {
    if (!ncol(Z)) return(Z)
    if (any(!is.finite(Z))) return(NULL)
    a <- apply(abs(Z), 2L, max)
    Z <- Z[, a > 0, drop = FALSE]
    if (!ncol(Z)) return(Z)
    if (ncol(Z) >= nrow(Z)) return(NULL)
    Z <- sweep(Z, 2L, a[a > 0], "/")
    q <- qr(Z, tol = .Machine$double.eps^.75)
    if (q$rank < ncol(Z) || rcond(qr.R(q)) < sqrt(.Machine$double.eps))
        return(NULL)
    qr.Q(q)
}

.ev_gauss_project <- function(r, Z, dimension) {
    Q <- .ev_basis(Z)
    if (is.null(Q) || ncol(Q) >= dimension) {
        # The free columns cannot change a residual at a zero design row.
        # Preserve these coordinates even if the remaining fit is singular.
        fixed <- if (all(is.finite(Z))) rowSums(Z != 0) == 0L else rep(FALSE, length(r))
        r[!fixed] <- 0
        return(list(r = r, fallback = TRUE, partial = any(fixed)))
    }
    if (ncol(Q)) r <- as.numeric(r - Q %*% crossprod(Q, r))
    list(r = r, fallback = FALSE)
}

# Remove contributions that do not depend on any free coefficient. A
# zero design row fixes an independent cell. For the conditional law a
# common shift within an entire row cancels from the softmax, whereas a
# single zero entry in a varying row does not fix that probability.
# Test exact equality. Even tiny nonzero coefficients are unrestricted.
.ev_count_max <- function(y, eta, Z, w, fam, theta, row = NULL) {
    if (!ncol(Z) || !all(is.finite(Z)))
        return(.ev_count_free(y, eta, Z, w, fam, theta, row))
    if (is.null(row)) {
        fixed <- rowSums(Z != 0) == 0L
    } else {
        different <- rowSums(Z != Z[match(row, row), , drop = FALSE]) > 0L
        fixed <- !(row %in% row[different])
    }
    if (!any(fixed)) return(.ev_count_free(y, eta, Z, w, fam, theta, row))
    take <- function(a, i) if (length(a) > 1L) a[i] else a
    if (is.null(row)) {
        a <- eta[fixed]
        link <- if (fam == "binomial") "logit" else "log"
        mu <- if (fam == "binomial") stats::plogis(a) else exp(a)
        constant <- sum(.ev_ll(y[fixed], mu, take(w, fixed), fam, 1,
                               take(theta, fixed), a, link))
    } else constant <- .ev_cond(eta[fixed], y[fixed], row[fixed])
    if (all(fixed)) return(list(upper = constant, fallback = FALSE))
    i <- !fixed
    fit <- .ev_count_free(y[i], eta[i], Z[i, , drop = FALSE], take(w, i),
                          fam, take(theta, i), if (!is.null(row)) row[i])
    fit$upper <- constant + fit$upper
    fit$partial <- fit$fallback
    fit
}

.ev_fallback <- function(fit) {
    if (isTRUE(fit$partial)) "partial saturation" else "saturated"
}

# Bound a concave log likelihood on the full affine predictor space.
# A Newton iterate proposes the centre of a ball. Its value alone would
# be a LOWER bound. For ||h|| <= R we ensure ||Q h||_inf <= 1. Along
# such a change each Poisson/logit/NB2 weight stays at least exp(-1)
# times its current value. For a conditional row each multinomial
# probability stays at least exp(-2) times its current value. Weighted
# variance is a minimum over constants, so the latter factor also bounds
# the conditional curvature on row contrasts. See the validation vignette.
.ev_count_free <- function(y, eta, Z, w, fam, theta, row = NULL) {
    conditional <- !is.null(row)
    result <- function(val, fallback = FALSE) list(upper = val, fallback = fallback)
    if (conditional) {
        # Zero-total rows carry no conditional information.
        group <- match(row, unique(row))
        totals <- .ev_group(y, group)
        keep <- totals[group] > 0
        if (!any(keep)) return(result(0))
        y <- y[keep]
        eta <- eta[keep]
        Z <- Z[keep,,drop = FALSE]
        row <- row[keep]
        group <- match(row, unique(row))
        totals <- .ev_group(y, group)
        blocks <- split(seq_along(y), group)
        center_rows <- function(A) {
            A - (rowsum(A, group, reorder = FALSE)/tabulate(group))[group,,drop = FALSE]
        }
        if (ncol(Z)) Z <- center_rows(Z)
        pos <- y > 0
        saturated <- sum(y[pos] * (log(y[pos]) - log(totals[group[pos]])))
    } else {
        saturated <- switch(fam,
            poisson = sum(stats::dpois(y, y, log = TRUE)),
            binomial = sum(stats::dbinom(round(w*y), w, round(w*y)/w, log = TRUE)),
            nb = sum(stats::dnbinom(y, size = theta, mu = y, log = TRUE)))
    }
    # Keep the likelihood on the same measure throughout. The multinomial
    # coefficient cancels for a row-conditioned comparison.
    evaluate <- function(a) {
        if (any(!is.finite(a))) return(list(ll = -Inf))
        if (conditional) {
            mx <- vapply(blocks, function(ii) max(a[ii]), numeric(1L))
            # split() orders integer group labels numerically.
            z <- a - mx[group]
            lp <- z - log(.ev_group(exp(z), group))[group]
            v <- totals[group] * exp(lp)
            return(list(ll = sum(y*lp), grad = y-v, v = v))
        }
        if (fam == "binomial") {
            s <- round(w*y)
            p <- stats::plogis(a)
            q <- stats::plogis(-a)
            return(list(ll = sum(.ev_ll(y, p, w, fam, 1, 1, a, "logit")),
                        grad = s*q - (w-s)*p, v = w*p*q))
        }
        mu <- exp(a)
        if (any(!is.finite(mu))) return(list(ll = -Inf))
        ll <- sum(.ev_ll(y, mu, w, fam, 1, theta, a, "log"))
        if (fam == "poisson") return(list(ll = ll, grad = y-mu, v = mu))
        p <- stats::plogis(a-log(theta))
        q <- stats::plogis(log(theta)-a)
        list(ll = ll, grad = y*q - theta*p, v = (y+theta)*p*q)
    }
    Q <- .ev_basis(Z)
    if (is.null(Q)) return(result(saturated, TRUE))
    u <- evaluate(eta)
    if (!ncol(Q)) return(result(u$ll))
    if (!is.finite(u$ll) || !is.finite(saturated))
        return(result(saturated, TRUE))
    # Check that the normalised basis spans well-resolved contrasts.
    A <- if (conditional) center_rows(Q) else Q
    if (min(eigen(crossprod(A), symmetric = TRUE, only.values = TRUE)$values) < .5)
        return(result(saturated, TRUE))
    R <- 1/max(1, sqrt(max(rowSums(Q^2))))
    best <- saturated
    certified <- FALSE
    origin <- u$ll
    for (iter in seq_len(50L)) {
        if (any(!is.finite(u$v)) || min(u$v) <= 0 ||
            any(!is.finite(u$grad))) break
        g <- as.numeric(crossprod(Q, u$grad))
        # The lower eigenvalue bound is uniform throughout the ball.
        m <- .5 * exp(if (conditional) -2 else -1) * min(u$v)
        # Near separation a component of the score can round to zero even
        # while the optimum is at infinity. Require a curvature margin
        # larger than round-off in the score and its orthogonal projection.
        guard <- 128*.Machine$double.eps *
            (1 + abs(u$ll) + sum(abs(y)) + sum(abs(u$grad)) + sum(u$v))
        gnorm <- sqrt(sum(g^2)) + guard
        if (!is.finite(gnorm)) break
        if (gnorm < m*R/2) {
            # Every boundary point is worse than the centre. By concavity,
            # the global supremum is inside. Maximise a quadratic envelope.
            gap <- (gnorm/m)*gnorm/2
            best <- min(best, max(origin, u$ll + gap + guard))
            certified <- TRUE
            if (gap <= 1e-10) break
        }
        H <- crossprod(Q, Q*u$v)
        if (conditional) {
            vQ <- rowsum(Q*u$v, group, reorder = FALSE)
            H <- H - crossprod(vQ/sqrt(totals))
        }
        step <- tryCatch(as.numeric(solve(H,g)), error = function(e) NULL)
        if (is.null(step) || any(!is.finite(step))) break
        direction <- as.numeric(Q %*% step)
        if (any(!is.finite(direction)) || max(abs(direction)) == 0) break
        # Backtracking chooses a new centre. It has no inferential role.
        direction <- direction / max(1, max(abs(direction))/20)
        accepted <- FALSE
        for (bt in 0:24) {
            next_eta <- eta + direction/(2^bt)
            trial <- evaluate(next_eta)
            if (is.finite(trial$ll) && trial$ll >= u$ll) {
                eta <- next_eta
                u <- trial
                accepted <- TRUE
                break
            }
        }
        if (!accepted) break
    }
    result(best, !certified)
}

# With an estimated NB2 size t, the half-deviance h(t;mu) is increasing,
# concave and zero at t=0. Thus h(t;mu) >= min(1,t/a) h(a;mu) at ANY
# anchor a>0. A likelihood upper bound at a gives a lower bound on
# h(a;mu) for every reduced mean. Combine anchors and bound whole
# intervals, including both tails. Splitting groups also frees their
# amplitudes separately, which can only increase the null supremum.
.ev_nb_space <- function(y, eta, Z, size, groups = NULL) {
    g <- if (is.null(groups)) rep(1L, length(y)) else groups
    upper <- 0
    loose <- partial <- FALSE
    for (ii in split(seq_along(y), g)) {
        obs <- y[ii]
        if (!ncol(Z)) {
            upper <- upper + .ev_nb_upper(obs, exp(eta[ii]), NULL, eta[ii], "log")
            next
        }
        anchors <- sort(unique(c(2^seq(-6, 12, by = 3), stats::median(size[ii]))))
        sat <- function(b) {
            if (is.infinite(b)) sum(stats::dpois(obs, obs, log = TRUE)) else
                sum(stats::dnbinom(obs, b, mu = obs, log = TRUE))
        }
        bounds <- vapply(anchors, function(a) {
            sol <- .ev_count_max(obs, eta[ii], Z[ii,,drop=FALSE], 1, "nb", a)
            # Even a partially saturated value yields a valid loss bound.
            c(loss = max(0, sat(a) - sol$upper), partial = isTRUE(sol$partial))
        }, numeric(2L))
        lower <- bounds[1L, ]
        partial <- partial || any(bounds[2L, ] != 0)
        loose <- loose || all(lower == 0)
        left <- 0
        cap <- -Inf
        for (right in c(2^seq(-12, 18, by = .5), Inf)) {
            cap <- max(cap, sat(right) - max(lower*pmin(1, left/anchors)))
            left <- right
        }
        upper <- upper + cap
    }
    list(upper = upper, fallback = loose, partial = partial)
}

# All likelihoods refer to observed validation cells only. Conditioning on
# the split, design and observation pattern must leave the specified law.
.ev_validate <- function(object, y, eta, term, dims, trials, alpha, control,
                         weights, null, null_loglik, nuisance, scale = 1,
                         row_effect = FALSE, matrix_response = FALSE) {
    k <- object$k
    plan <- .ev_choices(alpha, control, weights, k)
    null <- match.arg(null, c("auto", "fixed", "scale", "subspace",
                              "conditional", "size", "bound"))
    f <- object$family
    dat <- .ev_check(y, eta, trials, f, dims)
    ix <- dat$ix
    eta <- as.numeric(eta)[ix]
    z <- dat$y
    w <- dat$w
    fam <- dat$fam
    gaussian_id <- fam == "gaussian" && f$link == "identity"
    poisson_log <- fam == "poisson" && f$link == "log"
    count_space <- poisson_log || (fam == "binomial" && f$link == "logit") ||
        (fam == "nb" && f$link == "log")
    # Standard deviations learned from the training responses need not
    # describe the relative error scales of the validation columns.
    learned_units <- gaussian_id && matrix_response &&
        (isTRUE(object[["scale_Y"]]) || length(object[["scale"]]) > 1L)
    by_col <- identical(object[["dispersion_mode"]], "column") || learned_units
    nr <- dims[1L]
    j <- if (matrix_response) ((ix - 1L) %/% nr + 1L) else rep(1L, length(ix))
    row <- (ix - 1L) %% nr + 1L
    per_col <- function(a) {
        if (length(a) == 1L) return(rep(as.numeric(a), length(ix)))
        if (!matrix_response || length(a) != dims[2L])
            stop("Unexpected number of column parameters in fit.")
        as.numeric(a)[j]
    }
    phi0 <- object[["phi_vec"]]
    if (is.null(phi0)) phi0 <- object[["dispersion"]]
    if (is.null(phi0) && fam %in% c("poisson","binomial","nb")) phi0 <- 1
    phi <- per_col(phi0) * per_col(scale)^2
    if (any(!is.finite(phi) | phi <= 0))
        stop("Invalid fitted dispersion or column scale.")
    known <- fam %in% c("gaussian","poisson","binomial","Gamma","inverse.gaussian","nb")
    theta <- if (fam == "nb") per_col(.ev_nb_size(object)) else 1
    if (any(!is.finite(theta) | theta <= 0)) stop("Invalid negative-binomial size.")
    if (fam %in% c("poisson","binomial","nb") && any(phi != 1))
        stop("The specified discrete probability law requires unit dispersion.")
    estimated <- !identical(object[["dispersion_method"]], "fixed")
    free_scale <- fam %in% c("gaussian","Gamma","inverse.gaussian") &&
        (estimated || learned_units)
    free_nb <- fam == "nb" && (isTRUE(object[["theta_estimated"]]) ||
                                    grepl("NB", paste(object[["dispersion_method"]], collapse = "")))
    if (null != "bound" && !is.null(null_loglik))
        stop("Specify null='bound' when supplying null_loglik.")
    if (null == "bound" && (!is.numeric(null_loglik) || length(null_loglik) != k ||
                                anyNA(null_loglik) || any(null_loglik == -Inf)))
        stop("null_loglik must give one certified log likelihood upper bound per term.")
    if (null != "subspace" && !is.null(nuisance))
        stop("Supply nuisance only for null='subspace'.")
    if (!is.null(object[["randomized"]]) && null != "bound") {
        if (null != "auto") stop("Block dependence requires a justified joint likelihood bound.")
        null <- "descriptive"
    }
    if (null == "auto") {
        null <- if (row_effect && (poisson_log || (gaussian_id && !(by_col && free_scale)))) "conditional" else
            if (row_effect || !known) "descriptive" else
            if (free_nb) "size" else
            if (free_scale) "scale" else "fixed"
    }
    if (!known && null != "descriptive")
        stop("A quasi or custom family has no supported likelihood. Use null='auto'.")
    if (null == "fixed" && (free_scale || free_nb || row_effect))
        stop("A fixed null requires known dispersion, size and row effects. Use null='auto' or a composite null.")
    if (null == "size" && (fam != "nb" || row_effect))
        stop("The size null requires a negative-binomial model without new row effects.")
    if (null == "scale" && (!(fam %in% c("gaussian","Gamma","inverse.gaussian")) ||
                             row_effect))
        stop("The scale null requires a supported continuous family without new row effects.")
    if (null == "subspace" && !(gaussian_id || count_space))
        stop("The subspace null requires Gaussian identity, log-linked Poisson or NB2, or binomial logit.")
    if (null == "subspace" && row_effect && !gaussian_id && !poisson_log)
        stop("For new row effects the subspace null requires Gaussian identity or Poisson log.")
    if (null == "conditional" && (!matrix_response || !(gaussian_id || poisson_log)))
        stop("Row conditioning requires a Poisson log or Gaussian identity matrix.")
    if (row_effect && !null %in% c("conditional", "subspace", "bound", "descriptive"))
        stop("Specify a valid null for the unknown row effects.")
    projected <- null %in% c("subspace", "conditional") && (row_effect || null == "conditional") && gaussian_id
    if (projected && by_col && free_scale)
        stop("Row projection does not remove unknown column-specific variances.")
    if (null == "subspace" && !is.null(nuisance)) {
        if (!is.numeric(nuisance) || !is.matrix(nuisance) ||
            nrow(nuisance) != prod(dims) || any(!is.finite(nuisance[ix,,drop=FALSE])))
            stop("nuisance must have one row per vectorised response cell and finite observed entries.")
    }
    gain <- log_e <- rep(NA_real_, k)
    reason <- rep("", k)
    sd <- sqrt(phi)
    conditional_count <- poisson_log &&
        (null == "conditional" || (row_effect && null == "subspace"))
    method <- rep(switch(null,
        fixed = "frozen", scale = if (by_col) "column scales" else "common scale",
        size = if (by_col) "column sizes" else "common size",
        bound = "supplied bound", descriptive = "descriptive",
        conditional = if (poisson_log) "row totals" else "row contrasts",
        subspace = "projection"), k)
    if (conditional_count) {
        ll1 <- .ev_cond(eta, z, row)
    } else {
        mu1 <- .ev_mu(eta, f, fam)
        if (is.null(mu1)) stop("Full prediction outside the family domain.")
        if (known) ll1 <- .ev_ll(z, mu1, w, fam, phi, theta, eta, f$link)
    }
    if (null == "subspace") {
        # Use the same surviving directions for every observation.
        # Only the denominator is allowed to use the validation responses.
        D <- matrix(0, length(z), k)
        for (i in seq_len(k)) D[, i] <- term(i)[ix]
        extra <- if (is.null(nuisance)) matrix(0, length(z), 0L) else nuisance[ix,,drop=FALSE]
        design <- cbind(D, extra)
        if (gaussian_id) design <- design/sd
        if (projected) for (a in seq_len(ncol(design)))
            design[, a] <- .ev_row_residual(design[, a], row, sd)
    }
    obs_dim <- length(z) - if (projected) length(unique(row)) else 0L
    groups <- if (by_col) j else NULL
    for (i in seq_len(k)) {
        t_i <- if (null == "subspace") D[,i] else term(i)[ix]
        eta0 <- eta - t_i
        if (conditional_count) {
            reduced <- .ev_cond(eta0, z, row)
            gain[i] <- 2 * (ll1 - reduced)
            if (null == "conditional") log_e[i] <- gain[i]/2 else {
                fit0 <- .ev_count_max(z, eta0, design[,-i,drop=FALSE],
                                      w, fam, theta, row)
                log_e[i] <- ll1 - fit0$upper
                method[i] <- if (fit0$fallback) .ev_fallback(fit0) else "row totals + profile"
            }
            next
        }
        mu0 <- .ev_mu(eta0, f, fam)
        if (null == "bound") {
            # Never substitute a local optimum for an upper bound.
            log_e[i] <- sum(ll1) - null_loglik[i]
        }
        if (is.null(mu0)) {
            if (null != "bound") reason[i] <- "invalid deletion mean"
            next
        }
        if (known) {
            ll0 <- .ev_ll(z, mu0, w, fam, phi, theta, eta0, f$link)
            gain[i] <- 2*.ev_logratio(ll1, ll0)
        } else {
            gain[i] <- sum((f$dev.resids(z, mu0, w) - f$dev.resids(z, mu1, w))/phi)
        }
        if (null == "descriptive") {
            reason[i] <- if (!is.null(object[["randomized"]])) "block dependence" else
                if (!known) "no supported probability law" else
                if (free_nb) "estimated negative-binomial size" else "unmodelled new row effects"
        } else if (null == "fixed") {
            log_e[i] <- gain[i]/2
        } else if (null == "subspace" && count_space) {
            Z <- design[, -i, drop = FALSE]
            if (free_nb) {
                fit0 <- .ev_nb_space(z, eta0, Z, theta, groups)
                method[i] <- if (fit0$partial) "size + partial saturation" else
                    if (fit0$fallback) "size + saturated" else "size + profile"
            } else {
                fit0 <- .ev_count_max(z, eta0, Z, w, fam, theta)
                method[i] <- if (fit0$fallback) .ev_fallback(fit0) else "count profile"
            }
            log_e[i] <- sum(ll1) - fit0$upper
        } else if (null %in% c("scale","subspace","conditional") && fam == "gaussian") {
            r1 <- (z - mu1)/sd
            r0 <- (z - mu0)/sd
            if (projected) {
                r1 <- .ev_row_residual(r1, row, sd)
                r0 <- .ev_row_residual(r0, row, sd)
                gain[i] <- sum((r0 - r1)*(r0 + r1))
            }
            if (null == "subspace") {
                Z <- design[, -i, drop = FALSE]
                if (free_scale && by_col) {
                    # There is no common least-squares fit for arbitrary
                    # unknown variances. Enlarge the space by allowing each
                    # column its own nuisance coefficients.
                    method[i] <- "column projections"
                    for (ii in split(seq_along(z), j)) {
                        proj <- .ev_gauss_project(r0[ii], Z[ii,,drop=FALSE], length(ii))
                        r0[ii] <- proj$r
                        if (proj$fallback && method[i] != "partial saturation")
                            method[i] <- .ev_fallback(proj)
                    }
                } else {
                    proj <- .ev_gauss_project(r0, Z, obs_dim)
                    r0 <- proj$r
                    if (proj$fallback) method[i] <- .ev_fallback(proj)
                }
            }
            log_e[i] <- .ev_gauss(r1, r0, null == "scale" || free_scale, groups, obs_dim)
        } else if (null == "size") {
            log_e[i] <- sum(ll1) - .ev_nb_upper(z, mu0, groups, eta0, f$link)
        } else if (null == "scale") {
            # For inverse Gaussian, maximising over phi is analytic. For Gamma,
            # the lower Stirling bound on log Gamma gives a conservative
            # upper bound on the likelihood for every positive shape.
            g <- if (by_col) j else rep(1L, length(z))
            d0 <- if (fam == "Gamma") {
                a <- z/mu0 - 1
                2*pmax(0, a - ifelse(abs(a) < .5, log1p(a), log(z)-log(mu0)))
            } else (z/mu0 - 1)^2/z
            nn <- .ev_group(rep(1, length(z)), g)
            rss <- .ev_group(d0, g)
            upper <- sum(nn*(log(nn/rss) - 1 - log(2*pi))/2) -
                (if (fam == "Gamma") 1 else 1.5) * sum(log(z))
            log_e[i] <- sum(ll1) - upper
        }
    }
    if (any(is.nan(log_e))) {
        reason[is.nan(log_e)] <- "unresolved numerical likelihood"
        log_e[is.nan(log_e)] <- NA_real_
    }
    if (any(is.na(log_e) & reason == "")) reason[is.na(log_e) & reason == ""] <- "unavailable"
    logLR <- if (null %in% c("fixed","conditional") && !free_scale) log_e else rep(NA_real_, k)
    data.frame(gain = gain, deviance_drop = gain, predictive = gain > 0,
               logLR = logLR, null = rep(null, k), method = method, reason = reason,
               .ev_decide(log_e, plan), stringsAsFactors = FALSE)
}
