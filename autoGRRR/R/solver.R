.parse_sparse_grda <- function(sparse) {
  if (is.logical(sparse)) {
    if (length(sparse) == 1L && !is.na(sparse)) return(c(sparse, sparse))
    if (length(sparse) == 2L && !anyNA(sparse)) return(sparse)
  } else if (is.character(sparse) && length(sparse) == 1L && !is.na(sparse)) {
    out <- switch(sparse,
      none = c(FALSE, FALSE),
      both = c(TRUE, TRUE),
      predictors = , pred = , X = , C = c(TRUE, FALSE),
      responses = , resp = , Y = , V = c(FALSE, TRUE),
      NULL
    )
    if (!is.null(out)) return(out)
  }
  stop("Use logical (length 1 or 2) or one of 'none', 'predictors', 'responses', 'both' for sparse.")
}

.parse_nn_grda <- function(nonnegative) {
  if (is.logical(nonnegative)) {
    if (length(nonnegative) == 1L && !is.na(nonnegative)) return(c(nonnegative, nonnegative))
    if (length(nonnegative) == 2L && !anyNA(nonnegative)) return(nonnegative)
  }
  stop("nonnegative must be logical of length 1 or 2.")
}

.model_grda <- function(f, y, w, offset, des, nn_pair, sp_pair, ic,
                        column_intercept, row_intercept,
                        phi, dispersion_mode, compiled, sweeps, cycles, anchors,
                        ridge_c, tol, bounds, ncores) {
  n <- nrow(y); p <- ncol(y)
  nn_c <- nn_pair[1L]; nn_v <- nn_pair[2L]
  sparse_c <- sp_pair[1L]; sparse_v <- sp_pair[2L]
  any_sparse <- sparse_c || sparse_v
  p_eff <- if (row_intercept) max(1L, p - 1L) else p

  key <- f$family; link <- f$link
  autoNB <- isTRUE(attr(f, "grda_auto"))
  theta0 <- 1
  if (grepl("^negative binomial", tolower(key))) {
    if (is.function(f$getTheta)) {
      autoNB <- isTRUE(f$n.theta > 0)
      theta0 <- as.numeric(f$getTheta(TRUE))
      f <- MASS::negative.binomial(theta0, link = link)
    } else {
      theta0 <- get(".Theta", envir = environment(f$variance), inherits = FALSE)
    }
    key <- "NB"
  }
  if (inherits(f, "extended.family")) stop("Supply a scalar ordinary GLM family or grda_nb().")
  quasi <- startsWith(key, "quasi")
  id <- match(key, c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian", "NB"), 0L) - 1L
  if (key == "quasipoisson") id <- 1L
  if (key == "quasibinomial") id <- 2L
  lid <- match(link, c("identity", "log", "inverse", "sqrt", "logit", "probit",
                        "cloglog", "cauchit", "1/mu^2"), 0L) - 1L

  obs <- w > 0
  if (!any(obs)) stop("Response matrix Y has no observed entries.")
  y_obs <- y[obs]; w_obs <- w[obs]
  if (id == 2L) {
    if (any(y_obs < 0 | y_obs > 1) || (!quasi && any(abs(y_obs * w_obs - round(y_obs * w_obs)) > 1e-6)))
      stop("Binomial Y must contain proportions in [0, 1] with compatible trial totals.")
  } else if (any(w_obs != 1)) {
    stop("Use trial totals > 1 only with binomial or quasibinomial.")
  }
  if (id %in% c(1L, 5L) && (any(y_obs < 0) || (!quasi && any(abs(y_obs - round(y_obs)) > 1e-6))))
    stop("Use nonnegative integer counts, or quasipoisson for noninteger intensities.")
  if (id %in% 3:4 && min(y_obs) <= 0) stop("Strictly positive observed responses required.")
  if (!quasi && id %in% c(1L, 2L, 5L) && !is.null(phi) && any(phi != 1))
    stop("Unit dispersion is required for Poisson, binomial, and NB2.")

  autoPhi <- is.null(phi) && (quasi || id %in% c(0L, 3L, 4L))
  if (is.null(phi)) {
    phi_vec <- rep(1, p)
  } else if (length(phi) == 1L) {
    phi_vec <- rep(as.numeric(phi), p)
  } else {
    stopifnot(length(phi) == p, all(is.finite(phi)), all(phi > 0))
    phi_vec <- as.numeric(phi)
  }
  theta_vec <- rep(theta0, p)

  if (!all(obs)) y[!obs] <- if (id %in% 3:4) 1.0 else 0.0

  # Choose predictor coordinate system:
  # - Dense signed predictors: orthonormal Q_X (n x q_eff) eliminates collinearity!
  # - Sparse or nonnegative predictors: original standardised X_std (n x q) preserves exact zeros/signs!
  use_ortho_X <- !sparse_c && !nn_c
  X_work <- if (use_ortho_X) des$Q_X else des$X_std
  W_work <- if (des$r_raw > 0L) des$Q_Wc else matrix(0, n, 0L)

  ll <- log(log(max(3, sum(w_obs))))
  prices <- c(if (sparse_c) log(des$q) * ll else 0,
              if (sparse_v) log(p) * ll else 0)

  lo <- -Inf; hi <- Inf
  if (link == "log") { lo <- -30; hi <- if (id == 2L) -1e-8 else 30 }
  if (link == "identity" && id %in% 1:5) lo <- 1e-10
  if (link == "identity" && id == 2L) hi <- 1 - 1e-10
  if (link %in% c("sqrt", "1/mu^2") || (link == "inverse" && id > 0L)) lo <- 1e-10
  if (link == "logit") { lo <- -8; hi <- 8 }
  if (link == "probit") { lo <- -7; hi <- 7 }
  if (link == "cauchit") { lo <- -1e6; hi <- 1e6 }
  if (link == "cloglog") { lo <- -25; hi <- 3.3 }
  if (!is.null(bounds)) {
    stopifnot(length(bounds) == 2L, !anyNA(bounds), bounds[1L] < bounds[2L])
    lo <- max(lo, bounds[1L]); hi <- min(hi, bounds[2L])
  }
  if (lo >= hi) stop("Empty predictor range.")

  if (is.null(ridge_c)) {
    ridge_c <- if (use_ortho_X) 0 else if (des$q > n / 2) 1e-3 else 1e-5
  }
  if (use_ortho_X && is.finite(ridge_c) && ridge_c > 0) {
    lam <- as.numeric(ridge_c) * mean(des$d_X^2)
    ridge_vec <- lam / (des$d_X^2)
    q_df <- sum(des$d_X^2 / (des$d_X^2 + lam))
  } else {
    ridge_vec <- rep(as.numeric(ridge_c), ncol(X_work))
    q_df <- as.numeric(des$q_eff)
  }

  s <- list(
    y = y, w = w, obs = obs, n_obs = sum(obs), offset = offset,
    n = n, p = p, p_eff = p_eff, q = des$q, q_eff = q_df, q_raw_eff = des$q_eff, n_eff = des$n_eff,
    des = des, use_ortho_X = use_ortho_X, X_work = X_work, Q_X = des$Q_X,
    W_work = W_work, f = f, id = id, lid = lid,
    nn_c = nn_c, nn_v = nn_v, sparse_c = sparse_c, sparse_v = sparse_v,
    any_sparse = any_sparse,
    column_intercept = column_intercept, row_intercept = row_intercept,
    intercept = column_intercept,
    ic = ic, phi_vec = phi_vec, theta_vec = theta_vec,
    autoPhi = autoPhi, autoNB = autoNB, dispersion_mode = dispersion_mode,
    quasi = quasi, sweeps = sweeps, cycles = cycles, anchors = anchors,
    ridge_c = ridge_c, ridge_vec = ridge_vec, tol = tol, prices = prices,
    lo = lo, hi = hi, cfg = c(id, lid, lo, hi), ncores = ncores
  )
  if (compiled && id >= 0L && lid >= 0L) s$native <- grda_sweep_cpp
  s
}

# Scaled deviance + Fisher score/weight supporting per-column phi_j and theta_j
.info_grda <- function(P, eta) {
  f <- P$f
  mu <- matrix(f$linkinv(c(eta)), P$n, P$p)
  d <- matrix(f$mu.eta(c(eta)), P$n, P$p)
  if (P$id == 5L) {
    v <- mu * (1 + sweep(mu, 2L, P$theta_vec, "/"))
  } else {
    v <- matrix(f$variance(c(mu)), P$n, P$p)
  }
  if (any(!is.finite(mu)) || any(!is.finite(d)) || any(!is.finite(v)) || any(v <= 0))
    stop("Undefined GLM variance or derivative.")
  inv_phi <- rep(1 / P$phi_vec, each = P$n)
  list(
    score = P$w * inv_phi * (P$y - mu) * d / v,
    weight = P$w * inv_phi * (d * d / v)
  )
}

.loss_grda <- function(P, eta) {
  if (any(!is.finite(eta)) || min(eta) < P$lo - 1e-10 || max(eta) > P$hi + 1e-10 ||
      !isTRUE(P$f$valideta(c(eta)))) return(Inf)
  mu <- suppressWarnings(matrix(P$f$linkinv(c(eta)), P$n, P$p))
  if (!all(is.finite(mu)) || !isTRUE(P$f$validmu(c(mu)))) return(Inf)
  if (P$id == 5L) {
    # Exact per-column NB2 unit deviance
    tot <- 0
    for (j in seq_len(P$p)) {
      obs_j <- P$obs[, j]
      if (!any(obs_j)) next
      yj <- P$y[obs_j, j]; mj <- mu[obs_j, j]; wj <- P$w[obs_j, j]; th <- P$theta_vec[j]
      t1 <- ifelse(yj > 0, yj * log(yj / mj), 0)
      tot <- tot + sum(wj * 2 * (t1 - (yj + th) * log1p((yj - mj) / (mj + th)))) / P$phi_vec[j]
    }
    return(if (is.finite(tot)) max(0, tot) else Inf)
  }
  tot <- 0
  for (j in seq_len(P$p)) {
    obs_j <- P$obs[, j]
    if (!any(obs_j)) next
    tot <- tot + sum(P$f$dev.resids(P$y[obs_j, j], mu[obs_j, j], P$w[obs_j, j])) / P$phi_vec[j]
  }
  if (is.finite(tot)) max(0, tot) else Inf
}

.pen_grda <- function(P, C, V) {
  k <- ncol(C)
  if (k == 0L) return(0)
  s_c <- if (P$sparse_c) colSums(C != 0) else rep(P$q_eff, k)
  s_v <- if (P$sparse_v) colSums(V != 0) else rep(P$p_eff, k)
  code <- (if (P$sparse_c) log(P$q) + lchoose(P$q, s_c) else 0) +
          (if (P$sparse_v) log(P$p) + lchoose(P$p, s_v) else 0)
  if (P$ic == "bic") {
    return(sum((s_c + s_v - 1) * log(max(2, P$n_obs)) + 2 * code))
  }
  sum(pmax(s_c, s_v) * log(pmax(2, pmin(s_c, s_v))) + 2 * code)
}

# Normalise columns so F[, d] = X_work %*% C[, d] has unit l2 norm,
# absorbing scale into V[, d].
.normalise_grda <- function(X_work, C, V) {
  k <- ncol(C)
  n <- nrow(X_work)
  if (k == 0L) return(list(C = C, V = V, F = matrix(0, n, 0L)))
  Fmat <- X_work %*% C
  nf <- sqrt(colSums(Fmat^2))
  nv <- sqrt(colSums(V^2))
  keep <- (nf > 1e-12) & (nv > 1e-12)
  if (!all(keep)) {
    C <- C[, keep, drop = FALSE]
    V <- V[, keep, drop = FALSE]
    Fmat <- Fmat[, keep, drop = FALSE]
    nf <- nf[keep]; nv <- nv[keep]
  }
  if (ncol(C) > 0L) {
    C <- sweep(C, 2L, nf, "/")
    Fmat <- sweep(Fmat, 2L, nf, "/")
    V <- sweep(V, 2L, nf, "*")
    # Sort descending by response loading norm
    ord <- order(sqrt(colSums(V^2)), decreasing = TRUE)
    C <- C[, ord, drop = FALSE]
    V <- V[, ord, drop = FALSE]
    Fmat <- Fmat[, ord, drop = FALSE]
  }
  list(C = C, V = V, F = Fmat)
}

.state_grda <- function(P, C, V, alpha, beta_row, Gamma, eta = NULL) {
  nm <- .normalise_grda(P$X_work, C, V)
  C <- nm$C; V <- nm$V; Fmat <- nm$F
  k <- ncol(C)
  # Exact identifiability gauge-fixing when row_intercept = TRUE (leaves eta invariant!)
  if (isTRUE(P$row_intercept)) {
    if (!P$sparse_v && !P$nn_v && k > 0L) {
      mv <- colMeans(V)
      if (any(abs(mv) > 0)) {
        V <- sweep(V, 2L, mv, "-")
        beta_row <- beta_row + as.numeric(Fmat %*% mv)
        nm2 <- .normalise_grda(P$X_work, C, V)
        C <- nm2$C; V <- nm2$V; Fmat <- nm2$F
        k <- ncol(C)
      }
    }
    if (ncol(Gamma) > 0L) {
      mg <- colMeans(Gamma)
      if (any(abs(mg) > 0)) {
        Gamma <- sweep(Gamma, 2L, mg, "-")
        beta_row <- beta_row + as.numeric(P$W_work %*% mg)
      }
    }
    if (isTRUE(P$column_intercept)) {
      mb <- mean(beta_row)
      if (abs(mb) > 0) {
        beta_row <- beta_row - mb
        alpha <- alpha + mb
      }
    }
  }
  if (is.null(eta)) {
    eta <- P$offset + matrix(rep(alpha, each = P$n), P$n, P$p)
    if (isTRUE(P$row_intercept)) eta <- eta + matrix(beta_row, P$n, P$p)
    if (ncol(P$W_work) > 0L) eta <- eta + tcrossprod(P$W_work, Gamma)
    if (k > 0L) eta <- eta + tcrossprod(Fmat, V)
  }
  loss <- .loss_grda(P, eta)
  cal <- NULL
  if (P$ic %in% c("prediction", "support") && k > 0L && is.finite(loss)) {
    cal <- .adaptive_grda(P, C, V, Fmat)
    penalty <- sum(cal$component)
  } else if (P$ic == "pilot") {
    penalty <- 0
  } else {
    penalty <- .pen_grda(P, C, V)
  }
  list(k = k, C = C, V = V, F = Fmat, alpha = alpha, beta_row = beta_row,
       Gamma = Gamma, eta = eta, calibration = cal, loss = loss,
       penalty = penalty, gic = loss + penalty)
}

.sweep_grda <- function(P, z, prices = P$prices, cycles = P$cycles, side = 0L) {
  if (!is.null(P$native)) {
    return(P$native(P$y, P$w, z$eta, P$X_work, z$C, z$V, z$F, z$alpha,
                    z$beta_row, P$W_work, z$Gamma, P$cfg, P$phi_vec, P$theta_vec,
                    prices, P$column_intercept, P$row_intercept, P$nn_c, P$nn_v,
                    P$ridge_vec, as.integer(cycles), as.integer(side), as.integer(P$ncores)))
  }
  # Portable pure-R reference path for arbitrary custom R GLM families
  eta <- z$eta; C <- z$C; V <- z$V; Fmat <- z$F
  alpha <- z$alpha; beta_row <- z$beta_row; Gamma <- z$Gamma
  n <- P$n; p <- P$p; q <- ncol(P$X_work); k <- ncol(C); r <- ncol(P$W_work)
  # Use fitted NB sizes per response, including in the scalar updates.
  vfun <- function(mu, index) {
    if (P$id == 5L) mu * (1 + mu / P$theta_vec[index]) else P$f$variance(mu)
  }
  dev <- function(y, mu, w, index) {
    if (P$id != 5L) return(P$f$dev.resids(y, mu, w))
    th <- P$theta_vec[index]
    2*w*(ifelse(y > 0, y*log(y/mu), 0) - (y+th)*log1p((y-mu)/(mu+th)))
  }
  upd_col <- function(j, x, old, pos, pr) {
    obs_j <- P$obs[, j]
    if (!any(obs_j & x != 0)) return(old)
    ej <- eta[, j]; yj <- P$y[, j]; wj <- P$w[, j]
    mu <- P$f$linkinv(ej[obs_j]); dm <- P$f$mu.eta(ej[obs_j]); vm <- vfun(mu, j)
    t_w <- wj[obs_j] * dm / vm
    g <- sum(x[obs_j] * t_w * (yj[obs_j] - mu))
    h <- sum(x[obs_j]^2 * t_w * dm)
    if (!(h > 0) || !is.finite(g)) return(old)
    v <- old + g / h
    if (pos && v < 0) v <- 0
    loss <- sum(dev(yj[obs_j], mu, wj[obs_j], j))
    val <- loss
    for (bt in 0:18) {
      cand <- ej + x * (v - old)
      if (all(is.finite(cand)) && min(cand) >= P$lo && max(cand) <= P$hi && isTRUE(P$f$valideta(cand))) {
        mc <- suppressWarnings(P$f$linkinv(cand[obs_j]))
        if (all(is.finite(mc)) && isTRUE(P$f$validmu(mc))) {
          val <- sum(dev(yj[obs_j], mc, wj[obs_j], j))
          if (is.finite(val) && val <= loss) break
        }
      }
      if (bt == 18L) { v <- old; val <- loss; break }
      v <- 0.5 * (old + v)
    }
    if (pr > 0 && v != 0) {
      base <- ej - old * x
      if (all(base >= P$lo & base <= P$hi) && isTRUE(P$f$valideta(base))) {
        m0 <- suppressWarnings(P$f$linkinv(base[obs_j]))
        if (all(is.finite(m0)) && isTRUE(P$f$validmu(m0))) {
          zero <- sum(dev(yj[obs_j], m0, wj[obs_j], j))
          if (is.finite(zero) && zero - val <= pr * P$phi_vec[j]) v <- 0
        }
      }
    }
    if (v != old) eta[, j] <<- ej + x * (v - old)
    v
  }
  upd_row <- function(i, old) {
    obs_i <- P$obs[i, ]
    if (!any(obs_i)) return(old)
    ei <- eta[i, ]; yi <- P$y[i, ]; wi <- P$w[i, ]; inv_p <- 1 / P$phi_vec
    mu <- P$f$linkinv(ei[obs_i]); dm <- P$f$mu.eta(ei[obs_i]); vm <- vfun(mu, obs_i)
    t_w <- wi[obs_i] * inv_p[obs_i] * dm / vm
    g <- sum(t_w * (yi[obs_i] - mu))
    h <- sum(t_w * dm)
    if (!(h > 0) || !is.finite(g)) return(old)
    v <- old + g / h
    loss <- sum(dev(yi[obs_i], mu, wi[obs_i], obs_i) * inv_p[obs_i])
    for (bt in 0:18) {
      cand <- ei + (v - old)
      if (all(is.finite(cand)) && min(cand) >= P$lo && max(cand) <= P$hi && isTRUE(P$f$valideta(cand))) {
        mc <- suppressWarnings(P$f$linkinv(cand[obs_i]))
        if (all(is.finite(mc)) && isTRUE(P$f$validmu(mc))) {
          val <- sum(dev(yi[obs_i], mc, wi[obs_i], obs_i) * inv_p[obs_i])
          if (is.finite(val) && val <= loss + 1e-12) break
        }
      }
      if (bt == 18L) { v <- old; break }
      v <- 0.5 * (old + v)
    }
    if (v != old) eta[i, ] <<- ei + (v - old)
    v
  }
  if (side == 4L) {
    if (P$row_intercept) {
      for (it in seq_len(cycles)) for (i in seq_len(n)) beta_row[i] <- upd_row(i, beta_row[i])
    }
    return(list(C = C, V = V, F = Fmat, alpha = alpha, beta_row = beta_row, Gamma = Gamma, eta = eta))
  }
  for (it in seq_len(cycles)) {
    if (side %in% c(0L, 3L)) {
      if (P$column_intercept || r > 0L) {
        for (j in seq_len(p)) {
          if (P$column_intercept) alpha[j] <- upd_col(j, rep(1, n), alpha[j], FALSE, 0)
          for (l in seq_len(r)) Gamma[j, l] <- upd_col(j, P$W_work[, l], Gamma[j, l], FALSE, 0)
        }
      }
      if (P$row_intercept) {
        for (i in seq_len(n)) beta_row[i] <- upd_row(i, beta_row[i])
      }
    }
    if (k == 0L) next
    if (side %in% c(0L, 1L)) {
      for (d in seq_len(k)) for (j in seq_len(p)) V[j, d] <- upd_col(j, Fmat[, d], V[j, d], P$nn_v, prices[2L])
    }
    if (side %in% c(0L, 2L)) {
      for (d in seq_len(k)) {
        for (l in seq_len(q)) {
          xl <- P$X_work[, l]; old <- C[l, d]
          D <- .info_grda(P, eta)
          g <- sum((D$score %*% V[, d]) * xl)
          h0 <- sum((D$weight %*% (V[, d]^2)) * (xl^2))
          if (!(h0 > 0) || !is.finite(g)) next
          v <- (h0 * old + g) / (h0 * (1 + P$ridge_vec[l]))
          if (P$nn_c && v < 0) v <- 0
          # Compare the proposed coordinate and the actual deletion
          # on the same local ridge scale as the compiled sweep.
          xi <- outer(xl, V[, d])
          rho <- h0 * P$ridge_vec[l]
          loss <- .loss_grda(P, eta)
          current <- loss + rho * old^2
          for (bt in 0:22) {
            val <- .loss_grda(P, eta + xi * (v - old)) + rho * v^2
            if (is.finite(val) && val <= current + 1e-12) break
            if (bt == 22L) { v <- old; val <- current; break }
            v <- 0.5 * (old + v)
          }
          if (prices[1L] > 0 && v != 0) {
            zero <- if (old == 0) loss else .loss_grda(P, eta - xi * old)
            if (is.finite(zero) && zero - val <= prices[1L]) v <- 0
          }
          if (v != old) {
            eta <- eta + outer(xl, V[, d]) * (v - old)
            Fmat[, d] <- Fmat[, d] + xl * (v - old)
            C[l, d] <- v
          }
        }
      }
    }
    if (side == 0L && P$row_intercept) {
      for (i in seq_len(n)) beta_row[i] <- upd_row(i, beta_row[i])
    }
  }
  list(C = C, V = V, F = Fmat, alpha = alpha, beta_row = beta_row, Gamma = Gamma, eta = eta)
}

.null_grda <- function(P) {
  n <- P$n; p <- P$p; r <- ncol(P$W_work)
  alpha <- rep(0, p)
  beta_row <- rep(0, n)
  if (P$column_intercept) {
    for (j in seq_len(p)) {
      obs_j <- P$obs[, j]
      if (!any(obs_j)) next
      yb <- sum(P$w[obs_j, j] * P$y[obs_j, j]) / sum(P$w[obs_j, j])
      if (P$id == 2L) yb <- min(1 - 1e-5, max(1e-5, yb))
      if (P$id %in% c(1L, 3L, 4L, 5L)) yb <- max(1e-5, yb)
      if (P$f$link == "inverse" && yb == 0) yb <- 1e-3
      if (P$f$link == "log" && yb <= 0) yb <- 1e-5
      aj <- P$f$linkfun(yb) - mean(P$offset[obs_j, j])
      alpha[j] <- min(P$hi - max(P$offset[, j]), max(P$lo - min(P$offset[, j]), aj))
    }
  } else if (P$row_intercept) {
    for (i in seq_len(n)) {
      obs_i <- P$obs[i, ]
      if (!any(obs_i)) next
      yb <- sum(P$w[i, obs_i] * P$y[i, obs_i]) / sum(P$w[i, obs_i])
      if (P$id == 2L) yb <- min(1 - 1e-5, max(1e-5, yb))
      if (P$id %in% c(1L, 3L, 4L, 5L)) yb <- max(1e-5, yb)
      if (P$f$link == "inverse" && yb == 0) yb <- 1e-3
      if (P$f$link == "log" && yb <= 0) yb <- 1e-5
      bi <- P$f$linkfun(yb) - mean(P$offset[i, obs_i])
      beta_row[i] <- min(P$hi - max(P$offset[i, ]), max(P$lo - min(P$offset[i, ]), bi))
    }
  }
  Gamma <- matrix(0, p, r)
  C0 <- matrix(0, ncol(P$X_work), 0L)
  V0 <- matrix(0, p, 0L)
  z <- .state_grda(P, C0, V0, alpha, beta_row, Gamma)
  if (!is.finite(z$gic)) stop("No valid null predictor. Supply an admissible offset or intercept.")
  if (P$column_intercept || P$row_intercept || r > 0L) {
    max_it <- if (P$row_intercept) 24L else 12L
    for (i in seq_len(max_it)) {
      sw <- .sweep_grda(P, z, c(0, 0), 2L, side = 3L)
      alt <- .state_grda(P, z$C, z$V, sw$alpha, sw$beta_row, sw$Gamma, sw$eta)
      if (!is.finite(alt$gic) || z$gic - alt$gic < 1e-8) break
      z <- alt
    }
  }
  z
}

.refit_grda <- function(P, z, sweeps) {
  if (z$k == 0L) return(z)
  for (i in seq_len(sweeps)) {
    sw <- .sweep_grda(P, z, P$prices, P$cycles, side = 0L)
    alt <- .state_grda(P, sw$C, sw$V, sw$alpha, sw$beta_row, sw$Gamma, sw$eta)
    if (!is.finite(alt$gic)) break
    gain <- z$gic - alt$gic
    if (gain < 0) break
    z <- alt
    if (z$k == 0L || gain <= P$tol * (1 + abs(z$gic))) break
  }
  z
}

.starts_grda <- function(P, z) {
  D <- .info_grda(P, z$eta)
  S <- D$score # n x p Fisher residual score
  if (!any(S != 0)) return(list())
  # Project score onto predictor space M = X_work' S  (q_work x p)
  M <- crossprod(P$X_work, S)
  # Column Fisher whitening for initial direction
  cw <- sqrt(pmax(colMeans(D$weight), 1e-14))
  Mw <- sweep(M, 2L, cw, "/")
  top_c <- function(Mat) {
    sv <- if (min(dim(Mat)) > 20L && requireNamespace("RSpectra", quietly = TRUE)) {
      tryCatch(RSpectra::svds(Mat, 1L, nu = 1L, nv = 0L), error = function(e) svd(Mat, nu = 1L, nv = 0L))
    } else svd(Mat, nu = 1L, nv = 0L)
    sv$u[, 1L]
  }
  c1 <- top_c(Mw)
  ans <- list()
  if (!P$nn_c) {
    ans[[1L]] <- c1
    # Diagonal-screened starts for high-dimensional sparse predictors (q >> 12)
    if (P$sparse_c && nrow(Mw) > 8L) {
      en <- rowSums(Mw^2)
      for (mkeep in unique(pmin(nrow(Mw), c(max(4L, as.integer(floor(sqrt(nrow(Mw))))),
                                            max(8L, as.integer(floor(2 * sqrt(nrow(Mw))))))))) {
        if (mkeep < nrow(Mw)) {
          idx <- order(en, decreasing = TRUE)[seq_len(mkeep)]
          cs <- rep(0, nrow(Mw))
          cs[idx] <- top_c(Mw[idx, , drop = FALSE])
          ans[[length(ans) + 1L]] <- cs
        }
      }
      # Single strongest predictor seed (critical for ultra-sparse q > n!)
      c_top1 <- rep(0, nrow(Mw)); c_top1[which.max(en)] <- 1
      ans[[length(ans) + 1L]] <- c_top1
    }
    # Diverse residual-column starts
    if (P$anchors > 0L && nrow(Mw) > 2L) {
      for (st in seq_len(min(P$anchors, 2L))) {
        ang <- seq_len(nrow(Mw)) * (1.6180339 * st + 0.41 * z$k)
        v0 <- sin(ang * 11.3 + cos(ang * 4.7))
        # One power-iteration step in projected space
        v1 <- as.numeric(Mw %*% crossprod(Mw, v0))
        nrm <- sqrt(sum(v1^2))
        if (nrm > 1e-12) ans[[length(ans) + 1L]] <- v1 / nrm
      }
    }
  } else {
    pos <- function(v) { v <- pmax(v, 0); nrm <- sqrt(sum(v^2)); if (nrm > 1e-12) v / nrm else rep(0, length(v)) }
    ans[[1L]] <- pos(c1)
    ans[[2L]] <- pos(-c1)
    en <- rowSums(pmax(Mw, 0)^2)
    if (any(en > 0)) {
      ord <- order(en, decreasing = TRUE)
      for (i in seq_len(min(P$anchors, length(ord)))) {
        ca <- rep(0, nrow(Mw)); ca[ord[i]] <- 1
        ans[[length(ans) + 1L]] <- ca
      }
    }
  }
  Filter(function(x) sum((P$X_work %*% x)^2) > 1e-18, ans)
}

.birth_grda <- function(P, z) {
  best <- NULL
  q_w <- ncol(P$X_work)
  for (seed in .starts_grda(P, z)) {
    f_seed <- as.numeric(P$X_work %*% seed)
    nf <- sqrt(sum(f_seed^2))
    if (nf <= 1e-12) next
    c1 <- matrix(seed / nf, q_w, 1L)
    f1 <- matrix(f_seed / nf, P$n, 1L)
    v1 <- matrix(0, P$p, 1L)
    tmp_z <- list(k = 1L, C = c1, V = v1, F = f1, alpha = z$alpha,
                  beta_row = z$beta_row, Gamma = z$Gamma, eta = z$eta)
    # Fit V first (side=1), then alternate C & V (profiling beta_row when row_intercept = TRUE)
    sw0 <- .sweep_grda(P, tmp_z, c(0, 0), 1L, side = 1L)
    tmp_z$V <- sw0$V; tmp_z$eta <- sw0$eta
    if (P$row_intercept) {
      swr <- .sweep_grda(P, tmp_z, c(0, 0), 2L, side = 4L)
      tmp_z$beta_row <- swr$beta_row; tmp_z$eta <- swr$eta
    }
    if (!any(tmp_z$V != 0)) next
    for (it in 1:4) {
      pr <- if (it == 1L) c(0, 0) else P$prices
      sw <- .sweep_grda(P, tmp_z, pr, 1L, side = 2L)
      tmp_z$C <- sw$C; tmp_z$F <- sw$F; tmp_z$eta <- sw$eta
      if (!any(tmp_z$C != 0)) break
      sw <- .sweep_grda(P, tmp_z, pr, 1L, side = 1L)
      tmp_z$V <- sw$V; tmp_z$eta <- sw$eta
      if (!any(tmp_z$V != 0)) break
      if (P$row_intercept) {
        swr <- .sweep_grda(P, tmp_z, c(0, 0), 2L, side = 4L)
        tmp_z$beta_row <- swr$beta_row; tmp_z$eta <- swr$eta
      }
    }
    if (!any(tmp_z$C != 0) || !any(tmp_z$V != 0)) next
    cand <- .state_grda(P, cbind(z$C, tmp_z$C), cbind(z$V, tmp_z$V),
                        z$alpha, tmp_z$beta_row, z$Gamma, tmp_z$eta)
    if (is.finite(cand$gic) && (is.null(best) || cand$gic < best$gic)) best <- cand
  }
  if (is.null(best)) return(NULL)
  .refit_grda(P, best, P$sweeps)
}

.prune_grda <- function(P, z) {
  while (z$k > 0L) {
    costs <- vapply(seq_len(z$k), function(d) {
      term <- tcrossprod(z$F[, d], z$V[, d])
      eta_m <- z$eta - term
      if (P$row_intercept) {
        tmp <- list(k = 0L, C = z$C[, 0L, drop = FALSE], V = z$V[, 0L, drop = FALSE],
                    F = z$F[, 0L, drop = FALSE], alpha = z$alpha,
                    beta_row = z$beta_row, Gamma = z$Gamma, eta = eta_m)
        eta_m <- .sweep_grda(P, tmp, c(0, 0), 2L, side = 4L)$eta
      }
      price <- if (!is.null(z$calibration)) z$calibration$component[d] else
        .pen_grda(P, z$C[, d, drop = FALSE], z$V[, d, drop = FALSE])
      .loss_grda(P, eta_m) - z$loss - price
    }, 0.)
    if (!any(is.finite(costs))) break
    d <- which.min(replace(costs, !is.finite(costs), Inf))
    term <- tcrossprod(z$F[, d], z$V[, d])
    eta_m <- z$eta - term
    br_m <- z$beta_row
    if (P$row_intercept) {
      tmp <- list(k = 0L, C = z$C[, 0L, drop = FALSE], V = z$V[, 0L, drop = FALSE],
                  F = z$F[, 0L, drop = FALSE], alpha = z$alpha,
                  beta_row = br_m, Gamma = z$Gamma, eta = eta_m)
      swr <- .sweep_grda(P, tmp, c(0, 0), 2L, side = 4L)
      eta_m <- swr$eta; br_m <- swr$beta_row
    }
    b <- .state_grda(P, z$C[, -d, drop = FALSE], z$V[, -d, drop = FALSE],
                     z$alpha, br_m, z$Gamma, eta_m)
    if (!is.finite(b$gic)) break
    b <- .refit_grda(P, b, P$sweeps)
    if (b$gic >= z$gic - 1e-8) break
    z <- b
  }
  z
}

.estimate_grda <- function(P, cap) {
  # Unbiased orthogonal-residual variance for complete Gaussian models when n_eff > q_eff + 5
  if (P$id == 0L && P$lid == 0L && all(P$obs) && P$n_eff - P$q_eff >= 5L &&
      P$dispersion_mode == "common") {
    Y0 <- P$y - P$offset
    if (P$row_intercept) Y0 <- Y0 - rowMeans(Y0)
    N_W <- if (P$des$r_eff > 0L) crossprod(P$des$Q_W, Y0) else matrix(0, 0L, P$p)
    M_X <- crossprod(P$des$Q_X, Y0)
    ssq_orth <- max(0, sum(Y0^2) - sum(N_W^2) - sum(M_X^2))
    df_orth <- (P$n_eff - P$q_eff) * P$p_eff
    if (ssq_orth > 0) {
      P$phi_vec <- rep(max(1e-12, ssq_orth / df_orth), P$p)
      P$disp_method <- "orthogonal residual"
      return(P)
    }
  }
  # Provisional low-rank pilot fit for dispersion or NB2 size estimation
  A <- P
  k_pil <- min(cap, P$q_eff, P$p_eff, 4L, max(1L, floor(min(P$n_eff, P$p_eff) / 6)))
  A$ic <- "pilot"
  A$any_sparse <- FALSE; A$sparse_c <- FALSE; A$sparse_v <- FALSE
  A$prices <- c(0, 0)
  A$sweeps <- min(P$sweeps, 3L); A$cycles <- 1L; A$anchors <- 1L
  z <- .search_grda(A, k_pil, pilot = TRUE)
  mu <- matrix(A$f$linkinv(c(z$eta)), P$n, P$p)

  if (P$autoNB) {
    if (P$dispersion_mode == "column") {
      th_v <- vapply(seq_len(P$p), function(j) {
        obs_j <- P$obs[, j]
        if (sum(obs_j) < 2L) return(1)
        yj <- P$y[obs_j, j]; mj <- pmax(1e-8, mu[obs_j, j])
        obj <- function(a) -sum(stats::dnbinom(yj, mu = mj, size = exp(a), log = TRUE))
        exp(stats::optimize(obj, log(c(1e-2, 1e4)))$minimum)
      }, 0.)
      P$theta_vec <- th_v
      P$disp_method <- "pilot column NB2"
    } else {
      yj <- P$y[P$obs]; mj <- pmax(1e-8, mu[P$obs])
      obj <- function(a) -sum(stats::dnbinom(yj, mu = mj, size = exp(a), log = TRUE))
      th <- exp(stats::optimize(obj, log(c(1e-3, 1e5)))$minimum)
      P$theta_vec <- rep(th, P$p)
      P$f <- MASS::negative.binomial(th, link = P$f$link)
      P$disp_method <- "pilot NB2"
    }
  } else {
    nuis_col <- as.integer(P$column_intercept) + ncol(P$W_work)
    row_nuis <- if (P$row_intercept) max(0L, P$n - as.integer(P$column_intercept)) else 0L
    if (P$dispersion_mode == "column") {
      phi_v <- vapply(seq_len(P$p), function(j) {
        obs_j <- P$obs[, j]
        if (!any(obs_j)) return(1)
        df_j <- max(1, sum(obs_j) - nuis_col - z$k - (if (P$row_intercept) sum(obs_j) / P$p else 0))
        v <- sum(P$w[obs_j, j] * (P$y[obs_j, j] - mu[obs_j, j])^2 / P$f$variance(mu[obs_j, j])) / df_j
        if (!is.finite(v)) 1 else max(if (P$quasi) 1 else 1e-8, v)
      }, 0.)
      P$phi_vec <- phi_v
      P$disp_method <- "pilot column Pearson"
    } else {
      df_all <- max(1, P$n_obs - nuis_col * P$p - row_nuis - z$k * (min(P$q_eff, P$n_eff) + P$p_eff - z$k))
      v <- sum(P$w[P$obs] * (P$y[P$obs] - mu[P$obs])^2 / P$f$variance(mu[P$obs])) / df_all
      if (!is.finite(v)) stop("Cannot estimate dispersion. Supply a positive dispersion.")
      P$phi_vec <- rep(max(if (P$quasi) 1 else 1e-10, v), P$p)
      P$disp_method <- "pilot Pearson"
    }
  }
  P$pilot_rank <- z$k
  P
}

.search_grda <- function(P, cap, init = NULL, pilot = FALSE) {
  null <- .null_grda(P)
  if (P$ic %in% c("prediction", "support")) {
    P$information <- .info_grda(P, null$eta)$weight
    P$uniform <- all(P$obs) && all(abs(P$information - P$information[1L]) <= 1e-12 * max(1, P$information[1L]))
  }
  z <- null
  trace <- data.frame(step = "null", k = 0L, loss = z$loss, penalty = 0, gic = z$gic)
  add_tr <- function(step, obj) {
    trace <<- rbind(trace, data.frame(step = step, k = obj$k, loss = obj$loss,
                                      penalty = obj$penalty, gic = obj$gic))
  }
  if (!is.null(init)) {
    stopifnot(is.list(init), is.matrix(init$C), is.matrix(init$V))
    st <- .state_grda(P, init$C, init$V, z$alpha, z$beta_row, z$Gamma)
    if (is.finite(st$gic)) {
      st <- .refit_grda(P, st, P$sweeps)
      if (st$gic < z$gic) { z <- st; add_tr("init", z) }
    }
  }

  while (z$k < cap) {
    cand <- .birth_grda(P, z)
    if (is.null(cand) || !is.finite(cand$gic)) break
    if (pilot) {
      if (z$k > 0L && (z$loss - cand$loss) <= 2.5 * (P$q_eff + P$p_eff)) break
      z <- cand
      add_tr("pilot", z)
      next
    }
    if (cand$gic < z$gic - 1e-6) {
      z <- cand
      add_tr("birth", z)
    } else break
  }

  if (!pilot && z$k > 0L) {
    zp <- .prune_grda(P, z)
    if (zp$gic < z$gic - 1e-8) {
      z <- zp
      add_tr("prune", z)
    }
  }
  z$trace <- trace
  z$cap_reached <- (z$k >= cap && cap > 0L)
  z
}
