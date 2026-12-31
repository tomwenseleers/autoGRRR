# Okabe-Ito colorblind-safe categorical palette
.grda_okabe_ito <- function(n) {
  base <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
            "#E69F00", "#56B4E9", "#000000", "#F0E442")
  if (n <= length(base)) base[seq_len(n)] else grDevices::colorRampPalette(base)(n)
}

# Normal confidence ellipse coordinates (pure base R, zero extra dependencies)
.grda_ellipse_df <- function(df, level = 0.95, npts = 100L) {
  chi2 <- stats::qchisq(level, df = 2)
  grps <- unique(df$group)
  out <- vector("list", length(grps))
  for (idx in seq_along(grps)) {
    g <- grps[idx]
    sub <- df[df$group == g, , drop = FALSE]
    if (nrow(sub) < 3L) next
    S <- stats::cov(cbind(sub$x, sub$y))
    if (any(!is.finite(S))) next
    ev <- eigen(S, symmetric = TRUE)
    vals <- pmax(ev$values, 0)
    if (vals[1L] <= 1e-14) next
    ang <- seq(0, 2 * pi, length.out = npts)
    circ <- rbind(cos(ang), sin(ang))
    rad <- sqrt(chi2 * vals)
    pts <- ev$vectors %*% (rad * circ)
    out[[idx]] <- data.frame(
      x = mean(sub$x) + pts[1L, ],
      y = mean(sub$y) + pts[2L, ],
      group = g,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, Filter(Negate(is.null), out))
}

# Convex hull polygon coordinates per group
.grda_hull_df <- function(df) {
  grps <- unique(df$group)
  out <- vector("list", length(grps))
  for (idx in seq_along(grps)) {
    g <- grps[idx]
    sub <- df[df$group == g, , drop = FALSE]
    if (nrow(sub) < 3L) next
    hi <- grDevices::chull(sub$x, sub$y)
    out[[idx]] <- data.frame(
      x = sub$x[hi], y = sub$y[hi], group = g, stringsAsFactors = FALSE
    )
  }
  do.call(rbind, Filter(Negate(is.null), out))
}

# Select top arrows either by overall norm or angular-sector balanced extremes
.grda_select_arrows <- function(mat2, top_n, mode = c("extremes", "magnitude")) {
  mode <- match.arg(mode)
  m <- nrow(mat2)
  if (m == 0L || top_n <= 0L) return(integer(0))
  norms <- sqrt(rowSums(mat2^2))
  pos <- which(norms > 1e-12)
  if (!length(pos)) return(integer(0))
  k_keep <- min(as.integer(top_n), length(pos))
  if (mode == "magnitude" || k_keep >= length(pos) || k_keep <= 2L) {
    return(pos[order(norms[pos], decreasing = TRUE)[seq_len(k_keep)]])
  }
  ang <- atan2(mat2[pos, 2L], mat2[pos, 1L])
  n_sec <- min(k_keep, 8L)
  sec <- floor(((ang + pi) / (2 * pi)) * n_sec)
  sec[sec >= n_sec] <- n_sec - 1L
  picked <- integer(0)
  per_sec <- max(1L, floor(k_keep / n_sec))
  for (s in seq(0L, n_sec - 1L)) {
    cand <- pos[sec == s]
    if (length(cand)) {
      ord <- cand[order(norms[cand], decreasing = TRUE)]
      picked <- c(picked, ord[seq_len(min(per_sec, length(ord)))])
    }
  }
  if (length(picked) < k_keep) {
    rem <- setdiff(pos, picked)
    if (length(rem)) {
      ord <- rem[order(norms[rem], decreasing = TRUE)]
      picked <- c(picked, ord[seq_len(min(k_keep - length(picked), length(ord)))])
    }
  }
  picked[seq_len(min(k_keep, length(picked)))]
}

# Orthogonalise F * V_scaled^T into principal constrained axes while tracking
# the exact linear rotation T_C for predictor weights C_std -> C_orth.
.grda_principal_axes <- function(object, clr = FALSE) {
  k <- object$k
  if (k == 0L) stop("Fitted object has canonical rank k = 0; nothing to ordinate.")
  Fmat <- object$F
  Vmat <- object$V_scaled
  if (isTRUE(clr)) Vmat <- sweep(Vmat, 2L, colMeans(Vmat), "-")

  qr_f <- qr(Fmat)
  rk_f <- qr_f$rank
  qr_v <- qr(Vmat)
  rk_v <- qr_v$rank
  if (rk_f == 0L || rk_v == 0L) {
    stop("Degenerate fitted factors; cannot construct principal axes.")
  }
  QF <- qr.Q(qr_f)[, seq_len(rk_f), drop = FALSE]
  RF <- qr.R(qr_f)[seq_len(rk_f), , drop = FALSE]
  QV <- qr.Q(qr_v)[, seq_len(rk_v), drop = FALSE]
  RV <- qr.R(qr_v)[seq_len(rk_v), , drop = FALSE]

  # F %*% t(V) = QF %*% (RF %*% t(RV)) %*% t(QV)
  sv <- svd(RF %*% t(RV))
  r_pos <- sum(sv$d > 1e-12 * max(1, sv$d[1L]))
  if (r_pos == 0L) stop("Zero singular values in fitted constrained predictor.")
  U_orth <- QF %*% sv$u[, seq_len(r_pos), drop = FALSE]
  V_orth <- QV %*% sv$v[, seq_len(r_pos), drop = FALSE]
  d_orth <- sv$d[seq_len(r_pos)]

  # Map canonical predictor weights C_std into the same orthogonal axis frame:
  # Fmat = X_perp %*% C_std, so U_orth = X_perp %*% (C_std %*% pinv(RF) %*% sv$u)
  sv_rf <- svd(RF)
  krf <- sv_rf$d > 1e-10 * max(1, sv_rf$d[1L])
  pinv_RF <- sweep(sv_rf$v[, krf, drop = FALSE], 2L, sv_rf$d[krf], "/") %*%
    t(sv_rf$u[, krf, drop = FALSE])
  C_orth <- object$C_std %*% (pinv_RF %*% sv$u[, seq_len(r_pos), drop = FALSE])

  # Deterministic sign orientation (largest-magnitude loading positive per axis)
  for (a in seq_len(r_pos)) {
    jmax <- which.max(abs(V_orth[, a]))
    if (V_orth[jmax, a] < 0) {
      U_orth[, a] <- -U_orth[, a]
      V_orth[, a] <- -V_orth[, a]
      C_orth[, a] <- -C_orth[, a]
    }
  }

  rownames(U_orth) <- object$row_names_Y
  rownames(V_orth) <- object$col_names_Y
  rownames(C_orth) <- object$col_names_X
  list(U = U_orth, V = V_orth, C = C_orth, d = d_orth,
       var_frac = (d_orth^2) / sum(d_orth^2))
}

#' Publication-quality ggplot2 ordination plots (biplots, triplots, and scree)
#'
#' Generic function producing \pkg{ggplot2}-based constrained ordination
#' triplots, biplots, discriminant plots, and scree diagnostics for
#' \code{\link{grrr}}, \code{\link{grda_lda}},
#' \code{\link{grda_multinom}}, and \code{\link{grda_dbrda}} fits.
#'
#' @param x A fitted model object.
#' @param ... Arguments passed to S3 methods.
#' @return A \code{ggplot2::ggplot} object.
#' @example examples/ordplot.R
#' @export
ordplot <- function(x, ...) UseMethod("ordplot")

#' Ordination triplot, biplot, or scree plot for a autoGRRR fit
#'
#' Displays orthogonalised canonical site scores alongside explanatory predictor
#' vectors (\code{X}, in teal) and top response/species loadings (\code{V}, in
#' terracotta), with optional group colours, normal confidence ellipses, convex
#' hulls, group centroid spiders, and \pkg{ggrepel} label placement.
#'
#' @param x A fitted \code{autoGRRR} (or \code{grda_dbrda}) object.
#' @param axes Integer vector of length 2 giving the canonical axes to display
#'   (default \code{c(1L, 2L)}). Falls back cleanly to a 1-D plot when
#'   \code{x$k == 1L}.
#' @param type One of \code{"triplot"} (sites + predictors + responses, default),
#'   \code{"biplot"} (sites + predictors only), or \code{"scree"} (criterion and
#'   axis-strength diagnostic).
#' @param groups Optional grouping factor/vector of length \code{x$n} for
#'   colouring samples and drawing ellipses/hulls/spiders.
#' @param scaling Biplot scaling: \code{"symmetric"} (default, singular values
#'   split evenly), \code{"sites"} (distance biplot), or \code{"species"}
#'   (correlation biplot).
#' @param X Optional training predictor matrix (\code{n x q}); when supplied,
#'   predictor arrows show exact biplot correlations \eqn{\mathrm{cor}(X, F)}
#'   along the plotted axes (matching \code{vegan} biplot scores). When
#'   \code{NULL}, rotated standardised canonical weights \code{C_std} are used.
#' @param show_predictors Logical; draw predictor arrows (default \code{TRUE}).
#' @param show_responses Logical or \code{NULL}; draw response/species arrows.
#'   Defaults to \code{TRUE} for \code{type == "triplot"} (and \code{FALSE} for
#'   \code{grda_dbrda} or \code{type == "biplot"}).
#' @param top_predictors Maximum number of predictor arrows to label (default 10).
#' @param top_responses Maximum number of response arrows to label (default 10).
#' @param select_responses Strategy for choosing displayed response vectors:
#'   \code{"extremes"} (angular-sector balanced selection across quadrants,
#'   default) or \code{"magnitude"} (top Euclidean norm).
#' @param clr Logical or \code{NULL}; centre response loadings to the CLR
#'   subspace before orthogonalisation. Defaults to \code{TRUE} when fitted
#'   with \code{row_intercept = TRUE} and a log link.
#' @param ellipses Logical; draw normal confidence ellipses per group (default
#'   \code{TRUE} when \code{groups} is provided).
#' @param ellipse_level Confidence level for ellipses (default \code{0.95}).
#' @param hulls Logical; draw convex hulls per group (default \code{FALSE}).
#' @param spiders Logical; connect each sample to its group centroid (default
#'   \code{FALSE}).
#' @param point_size Point size for samples (default \code{2.3}).
#' @param point_alpha Point transparency in \code{(0, 1]} (default \code{0.85}).
#' @param arrow_scale Relative length of predictor arrows vs. site cloud radius
#'   (default \code{0.82}).
#' @param response_arrow_scale Relative length of response arrows vs. site cloud
#'   radius (default \code{0.72}).
#' @param repel Logical or \code{NULL}; use \pkg{ggrepel} for non-overlapping
#'   arrow labels when installed (default \code{NULL} = auto).
#' @param palette Optional custom colour vector for \code{groups}.
#' @param title,subtitle Optional plot title and subtitle.
#' @param ... Reserved for S3 compatibility.
#' @return A \code{ggplot2::ggplot} object.
#' @example examples/ordplot.autoGRRR.R
#' @export
ordplot.autoGRRR <- function(x, axes = c(1L, 2L),
                                 type = c("triplot", "biplot", "scree"),
                                 groups = NULL,
                                 scaling = c("symmetric", "sites", "species"),
                                 X = NULL,
                                 show_predictors = TRUE,
                                 show_responses = NULL,
                                 top_predictors = 10L,
                                 top_responses = 10L,
                                 select_responses = c("extremes", "magnitude"),
                                 clr = NULL,
                                 ellipses = !is.null(groups),
                                 ellipse_level = 0.95,
                                 hulls = FALSE,
                                 spiders = FALSE,
                                 point_size = 2.3,
                                 point_alpha = 0.85,
                                 arrow_scale = 0.82,
                                 response_arrow_scale = 0.72,
                                 repel = NULL,
                                 palette = NULL,
                                 title = NULL,
                                 subtitle = NULL, ...) {
  type <- match.arg(type)
  scaling <- match.arg(scaling)
  select_responses <- match.arg(select_responses)

  if (type == "scree") {
    tr <- x$trace
    if (is.null(tr) || nrow(tr) == 0L) stop("No trace available for scree plot.")
    if ("step" %in% names(tr)) {
      df_s <- data.frame(step = seq_len(nrow(tr)), k = tr$k, gic = tr$gic,
                         loss = tr$loss, penalty = tr$penalty)
      p <- ggplot2::ggplot(df_s, ggplot2::aes(x = .data$k, y = .data$gic)) +
        ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
        ggplot2::geom_point(size = 2.6, colour = "#0072B2") +
        ggplot2::geom_vline(xintercept = x$k, linetype = "dashed", colour = "#D55E00") +
        ggplot2::labs(
          title = if (is.null(title)) "autoGRRR Rank Selection Diagnostic" else title,
          subtitle = if (is.null(subtitle)) sprintf("Selected canonical rank k = %d (%s, %s/%s)",
                                                    x$k, x$criterion, x$family$family, x$family$link) else subtitle,
          x = "Canonical rank k", y = "Penalised deviance criterion"
        ) +
        ggplot2::theme_minimal(base_size = 11)
    } else {
      df_s <- data.frame(k = tr$k, gic = tr$gic)
      p <- ggplot2::ggplot(df_s, ggplot2::aes(x = .data$k, y = .data$gic)) +
        ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
        ggplot2::geom_point(size = 2.6, colour = "#0072B2") +
        ggplot2::geom_vline(xintercept = x$k, linetype = "dashed", colour = "#D55E00") +
        ggplot2::labs(
          title = if (is.null(title)) "autoGRRR Rank Selection Path" else title,
          subtitle = if (is.null(subtitle)) sprintf("Selected canonical rank k = %d (%s)", x$k, x$criterion) else subtitle,
          x = "Canonical rank k", y = "Penalised deviance criterion"
        ) +
        ggplot2::theme_minimal(base_size = 11)
    }
    return(p)
  }

  if (x$k == 0L) stop("Cannot plot ordination: selected canonical rank k = 0.")
  if (is.null(clr)) clr <- isTRUE(x$row_intercept) && identical(x$family$link, "log")
  if (is.null(show_responses)) {
    show_responses <- (type == "triplot") && !inherits(x, "grda_dbrda")
  }
  use_repel <- if (is.null(repel)) requireNamespace("ggrepel", quietly = TRUE) else isTRUE(repel)

  ax <- .grda_principal_axes(x, clr = clr)
  r_avail <- ncol(ax$U)

  # 1-D ordination fallback when k == 1
  if (r_avail == 1L) {
    df1 <- data.frame(x = ax$U[, 1L] * ax$d[1L], stringsAsFactors = FALSE)
    if (!is.null(groups)) {
      stopifnot(length(groups) == x$n)
      df1$group <- as.factor(groups)
      pal <- if (is.null(palette)) .grda_okabe_ito(nlevels(df1$group)) else palette
      p <- ggplot2::ggplot(df1, ggplot2::aes(x = .data$x, fill = .data$group, colour = .data$group)) +
        ggplot2::geom_density(alpha = 0.30, linewidth = 0.8) +
        ggplot2::geom_rug(alpha = 0.7) +
        ggplot2::scale_colour_manual(values = pal, name = NULL) +
        ggplot2::scale_fill_manual(values = pal, name = NULL)
    } else {
      p <- ggplot2::ggplot(df1, ggplot2::aes(x = .data$x)) +
        ggplot2::geom_density(fill = "#0072B2", colour = "#0072B2", alpha = 0.30, linewidth = 0.8) +
        ggplot2::geom_rug(colour = "#0072B2", alpha = 0.7)
    }
    return(p + ggplot2::labs(
      title = if (is.null(title)) "autoGRRR Constrained Ordination (Rank 1)" else title,
      subtitle = subtitle,
      x = "GRDA1 (100% of constrained predictor)", y = "Density"
    ) + ggplot2::theme_minimal(base_size = 11))
  }

  axes <- as.integer(axes)
  stopifnot(length(axes) == 2L, all(axes >= 1L), all(axes <= r_avail), axes[1L] != axes[2L])
  a1 <- axes[1L]; a2 <- axes[2L]
  d2 <- ax$d[c(a1, a2)]

  # Apply biplot scaling
  if (scaling == "symmetric") {
    site_xy <- sweep(ax$U[, c(a1, a2), drop = FALSE], 2L, sqrt(d2), "*")
    resp_xy <- sweep(ax$V[, c(a1, a2), drop = FALSE], 2L, sqrt(d2), "*")
  } else if (scaling == "sites") {
    site_xy <- sweep(ax$U[, c(a1, a2), drop = FALSE], 2L, d2, "*")
    resp_xy <- ax$V[, c(a1, a2), drop = FALSE]
  } else {
    site_xy <- ax$U[, c(a1, a2), drop = FALSE]
    resp_xy <- sweep(ax$V[, c(a1, a2), drop = FALSE], 2L, d2, "*")
  }

  df_site <- data.frame(x = site_xy[, 1L], y = site_xy[, 2L], stringsAsFactors = FALSE)
  has_grp <- !is.null(groups)
  if (has_grp) {
    stopifnot(length(groups) == x$n)
    df_site$group <- as.factor(groups)
    pal <- if (is.null(palette)) .grda_okabe_ito(nlevels(df_site$group)) else palette
  }

  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.4, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.4, linetype = "dashed")

  if (has_grp && isTRUE(ellipses)) {
    edf <- .grda_ellipse_df(df_site, level = ellipse_level)
    if (!is.null(edf) && nrow(edf) > 0L) {
      p <- p + ggplot2::geom_polygon(
        data = edf,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$group,
                     fill = .data$group, colour = .data$group),
        alpha = 0.12, linewidth = 0.65, show.legend = FALSE
      )
    }
  }
  if (has_grp && isTRUE(hulls)) {
    hdf <- .grda_hull_df(df_site)
    if (!is.null(hdf) && nrow(hdf) > 0L) {
      p <- p + ggplot2::geom_polygon(
        data = hdf,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$group,
                     fill = .data$group, colour = .data$group),
        alpha = 0.10, linewidth = 0.55, linetype = "dotted", show.legend = FALSE
      )
    }
  }
  if (has_grp && isTRUE(spiders)) {
    cent <- stats::aggregate(cbind(x, y) ~ group, data = df_site, FUN = mean)
    sp_df <- merge(df_site, cent, by = "group", suffixes = c("", "_c"))
    p <- p + ggplot2::geom_segment(
      data = sp_df,
      ggplot2::aes(x = .data$x_c, y = .data$y_c, xend = .data$x, yend = .data$y,
                   colour = .data$group),
      alpha = 0.35, linewidth = 0.4, show.legend = FALSE
    )
  }

  if (has_grp) {
    p <- p +
      ggplot2::geom_point(
        data = df_site,
        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group),
        size = point_size, alpha = point_alpha
      ) +
      ggplot2::scale_colour_manual(values = pal, name = NULL) +
      ggplot2::scale_fill_manual(values = pal, name = NULL)
  } else {
    p <- p + ggplot2::geom_point(
      data = df_site,
      ggplot2::aes(x = .data$x, y = .data$y),
      colour = "#1F4E79", size = point_size, alpha = point_alpha
    )
  }

  site_rad <- max(1e-8, stats::quantile(sqrt(rowSums(site_xy^2)), 0.95, names = FALSE))

  # Overlay response/species arrows (warm terracotta)
  if (isTRUE(show_responses) && top_responses > 0L && nrow(resp_xy) > 0L) {
    idx_r <- .grda_select_arrows(resp_xy, top_responses, mode = select_responses)
    if (length(idx_r) > 0L) {
      r_sub <- resp_xy[idx_r, , drop = FALSE]
      max_r <- max(1e-12, sqrt(rowSums(r_sub^2)))
      sc_r <- (response_arrow_scale * site_rad) / max_r
      r_lbl <- if (!is.null(rownames(resp_xy))) rownames(resp_xy)[idx_r] else paste0("Y", idx_r)
      df_r <- data.frame(
        xend = r_sub[, 1L] * sc_r, yend = r_sub[, 2L] * sc_r,
        label = r_lbl, stringsAsFactors = FALSE
      )
      p <- p + ggplot2::geom_segment(
        data = df_r,
        ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
        colour = "#B84A39", alpha = 0.78, linewidth = 0.50, linetype = "solid",
        arrow = grid::arrow(length = grid::unit(0.16, "cm"), type = "open")
      )
      if (use_repel) {
        p <- p + ggrepel::geom_text_repel(
          data = df_r,
          ggplot2::aes(x = .data$xend * 1.06, y = .data$yend * 1.06, label = .data$label),
          colour = "#8F2D1F", size = 3.0, fontface = "italic",
          box.padding = 0.22, segment.colour = "grey75", segment.size = 0.25,
          max.overlaps = 30L
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = df_r,
          ggplot2::aes(x = .data$xend * 1.08, y = .data$yend * 1.08, label = .data$label),
          colour = "#8F2D1F", size = 3.0, fontface = "italic", check_overlap = TRUE
        )
      }
    }
  }

  # Overlay explanatory predictor arrows (deep teal, bold)
  if (isTRUE(show_predictors) && top_predictors > 0L) {
    if (!is.null(X)) {
      Xm <- if (is.data.frame(X)) as.matrix(X) else as.matrix(X)
      storage.mode(Xm) <- "double"
      stopifnot(nrow(Xm) == x$n)
      pred_xy <- suppressWarnings(stats::cor(Xm, ax$U[, c(a1, a2), drop = FALSE]))
      pred_xy[!is.finite(pred_xy)] <- 0
      rownames(pred_xy) <- if (!is.null(colnames(Xm))) colnames(Xm) else paste0("X", seq_len(ncol(Xm)))
    } else {
      pred_xy <- ax$C[, c(a1, a2), drop = FALSE]
      if (is.null(rownames(pred_xy))) rownames(pred_xy) <- paste0("X", seq_len(nrow(pred_xy)))
    }
    idx_p <- .grda_select_arrows(pred_xy, top_predictors, mode = "magnitude")
    if (length(idx_p) > 0L) {
      p_sub <- pred_xy[idx_p, , drop = FALSE]
      max_p <- max(1e-12, sqrt(rowSums(p_sub^2)))
      sc_p <- (arrow_scale * site_rad) / max_p
      df_p <- data.frame(
        xend = p_sub[, 1L] * sc_p, yend = p_sub[, 2L] * sc_p,
        label = rownames(pred_xy)[idx_p], stringsAsFactors = FALSE
      )
      p <- p + ggplot2::geom_segment(
        data = df_p,
        ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
        colour = "#005F73", linewidth = 0.78,
        arrow = grid::arrow(length = grid::unit(0.20, "cm"), type = "closed")
      )
      if (use_repel) {
        p <- p + ggrepel::geom_text_repel(
          data = df_p,
          ggplot2::aes(x = .data$xend * 1.07, y = .data$yend * 1.07, label = .data$label),
          colour = "#003F4D", size = 3.3, fontface = "bold",
          box.padding = 0.25, segment.colour = "#88B5BD", segment.size = 0.3,
          max.overlaps = 30L
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = df_p,
          ggplot2::aes(x = .data$xend * 1.09, y = .data$yend * 1.09, label = .data$label),
          colour = "#003F4D", size = 3.3, fontface = "bold", check_overlap = TRUE
        )
      }
    }
  }

  xl <- sprintf("GRDA%d (%.1f%%)", a1, 100 * ax$var_frac[a1])
  yl <- sprintf("GRDA%d (%.1f%%)", a2, 100 * ax$var_frac[a2])
  def_sub <- sprintf("%s / %s%s | k = %d (%s)",
                     x$family$family, x$family$link,
                     if (isTRUE(x$row_intercept)) ", compositional" else "",
                     x$k, x$criterion)
  p +
    ggplot2::labs(
      title = title,
      subtitle = if (is.null(subtitle) && !is.null(title)) def_sub else subtitle,
      x = xl, y = yl
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", colour = "#0F2537")
    )
}

#' @rdname ordplot.autoGRRR
#' @export
plot.autoGRRR <- function(x, ...) ordplot.autoGRRR(x, ...)

#' @rdname ordplot.autoGRRR
#' @param object A fitted \code{autoGRRR} object.
#' @exportS3Method ggplot2::autoplot
autoplot.autoGRRR <- function(object, ...) ordplot.autoGRRR(object, ...)

# Shared helper for grda_lda and grda_multinom discriminant biplots
.ordplot_discriminant <- function(x, axes = c(1L, 2L), groups = x$group,
                                  X = NULL, show_predictors = TRUE,
                                  top_predictors = 8L, ellipses = TRUE,
                                  ellipse_level = 0.95, hulls = FALSE,
                                  spiders = FALSE, centroids = TRUE,
                                  point_size = 2.4, point_alpha = 0.88,
                                  arrow_scale = 0.80, repel = NULL,
                                  palette = NULL, title = NULL,
                                  subtitle = NULL, axis_prefix = "LD") {
  if (x$k == 0L) stop("Canonical discriminant rank k = 0; nothing to plot.")
  use_repel <- if (is.null(repel)) requireNamespace("ggrepel", quietly = TRUE) else isTRUE(repel)
  Z <- x$scores
  k <- ncol(Z)
  grp <- as.factor(groups)
  pal <- if (is.null(palette)) .grda_okabe_ito(nlevels(grp)) else palette

  if (k == 1L) {
    df1 <- data.frame(x = Z[, 1L], group = grp, stringsAsFactors = FALSE)
    return(
      ggplot2::ggplot(df1, ggplot2::aes(x = .data$x, fill = .data$group, colour = .data$group)) +
        ggplot2::geom_density(alpha = 0.28, linewidth = 0.8) +
        ggplot2::geom_rug(alpha = 0.7) +
        ggplot2::scale_colour_manual(values = pal, name = NULL) +
        ggplot2::scale_fill_manual(values = pal, name = NULL) +
        ggplot2::labs(title = title, subtitle = subtitle,
                      x = paste0(axis_prefix, "1"), y = "Density") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = "bottom")
    )
  }

  axes <- as.integer(axes)
  stopifnot(length(axes) == 2L, all(axes >= 1L), all(axes <= k), axes[1L] != axes[2L])
  a1 <- axes[1L]; a2 <- axes[2L]
  # Orthogonalise canonical scores via thin SVD for clean discriminant axes
  Zc <- sweep(Z, 2L, colMeans(Z), "-")
  sv <- svd(Zc)
  U_sc <- sweep(sv$u[, seq_len(k), drop = FALSE], 2L, sv$d[seq_len(k)], "*")
  var_frac <- (sv$d[seq_len(k)]^2) / sum(sv$d[seq_len(k)]^2)
  df_site <- data.frame(x = U_sc[, a1], y = U_sc[, a2], group = grp, stringsAsFactors = FALSE)

  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.4, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.4, linetype = "dashed")

  if (isTRUE(ellipses)) {
    edf <- .grda_ellipse_df(df_site, level = ellipse_level)
    if (!is.null(edf) && nrow(edf) > 0L) {
      p <- p + ggplot2::geom_polygon(
        data = edf,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$group,
                     fill = .data$group, colour = .data$group),
        alpha = 0.14, linewidth = 0.65, show.legend = FALSE
      )
    }
  }
  if (isTRUE(hulls)) {
    hdf <- .grda_hull_df(df_site)
    if (!is.null(hdf) && nrow(hdf) > 0L) {
      p <- p + ggplot2::geom_polygon(
        data = hdf,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$group,
                     fill = .data$group, colour = .data$group),
        alpha = 0.10, linewidth = 0.55, linetype = "dotted", show.legend = FALSE
      )
    }
  }
  if (isTRUE(spiders)) {
    cent <- stats::aggregate(cbind(x, y) ~ group, data = df_site, FUN = mean)
    sp_df <- merge(df_site, cent, by = "group", suffixes = c("", "_c"))
    p <- p + ggplot2::geom_segment(
      data = sp_df,
      ggplot2::aes(x = .data$x_c, y = .data$y_c, xend = .data$x, yend = .data$y,
                   colour = .data$group),
      alpha = 0.35, linewidth = 0.4, show.legend = FALSE
    )
  }

  p <- p +
    ggplot2::geom_point(
      data = df_site,
      ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group),
      size = point_size, alpha = point_alpha
    ) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::scale_fill_manual(values = pal, name = NULL)

  if (isTRUE(centroids)) {
    cent <- stats::aggregate(cbind(x, y) ~ group, data = df_site, FUN = mean)
    p <- p + ggplot2::geom_point(
      data = cent,
      ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group),
      shape = 4, size = 3.8, stroke = 1.2, show.legend = FALSE
    )
  }

  if (isTRUE(show_predictors) && top_predictors > 0L) {
    site_rad <- max(1e-8, stats::quantile(sqrt(df_site$x^2 + df_site$y^2), 0.95, names = FALSE))
    if (!is.null(X)) {
      Xm <- as.matrix(X); storage.mode(Xm) <- "double"
      pred_xy <- suppressWarnings(stats::cor(Xm, U_sc[, c(a1, a2), drop = FALSE]))
      pred_xy[!is.finite(pred_xy)] <- 0
      rownames(pred_xy) <- if (!is.null(colnames(Xm))) colnames(Xm) else paste0("X", seq_len(ncol(Xm)))
    } else {
      C_rot <- x$grda$C_std %*% sv$v[, c(a1, a2), drop = FALSE]
      rownames(C_rot) <- if (!is.null(rownames(x$C))) rownames(x$C) else paste0("X", seq_len(nrow(C_rot)))
      pred_xy <- C_rot
    }
    idx_p <- .grda_select_arrows(pred_xy, top_predictors, mode = "magnitude")
    if (length(idx_p) > 0L) {
      p_sub <- pred_xy[idx_p, , drop = FALSE]
      max_p <- max(1e-12, sqrt(rowSums(p_sub^2)))
      sc_p <- (arrow_scale * site_rad) / max_p
      df_p <- data.frame(
        xend = p_sub[, 1L] * sc_p, yend = p_sub[, 2L] * sc_p,
        label = rownames(pred_xy)[idx_p], stringsAsFactors = FALSE
      )
      p <- p + ggplot2::geom_segment(
        data = df_p,
        ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
        colour = "#334E68", linewidth = 0.65,
        arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed")
      )
      if (use_repel) {
        p <- p + ggrepel::geom_text_repel(
          data = df_p,
          ggplot2::aes(x = .data$xend * 1.07, y = .data$yend * 1.07, label = .data$label),
          colour = "#102A43", size = 3.1, fontface = "bold",
          box.padding = 0.22, max.overlaps = 30L
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = df_p,
          ggplot2::aes(x = .data$xend * 1.08, y = .data$yend * 1.08, label = .data$label),
          colour = "#102A43", size = 3.1, fontface = "bold", check_overlap = TRUE
        )
      }
    }
  }

  p +
    ggplot2::labs(
      title = title, subtitle = subtitle,
      x = sprintf("%s%d (%.1f%%)", axis_prefix, a1, 100 * var_frac[a1]),
      y = sprintf("%s%d (%.1f%%)", axis_prefix, a2, 100 * var_frac[a2])
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", colour = "#0F2537")
    )
}

#' Ordination biplot for Fisher LDA (grda_lda) fits
#'
#' @param x A fitted \code{grda_lda} object.
#' @param axes Integer vector of length 2 giving discriminant axes to plot.
#' @param groups Grouping factor (defaults to \code{x$group}).
#' @param X Optional predictor matrix for biplot correlation arrows.
#' @param show_predictors Logical; overlay top discriminant predictor arrows.
#' @param top_predictors Maximum predictor arrows to display (default 8).
#' @param ellipses Logical; draw normal confidence ellipses per class.
#' @param ellipse_level Confidence level for ellipses (default 0.95).
#' @param hulls,spiders,centroids Logical display toggles.
#' @param point_size,point_alpha,arrow_scale,repel,palette,title,subtitle Plot styling options.
#' @param ... Reserved for S3 compatibility.
#' @return A \code{ggplot2::ggplot} object.
#' @example examples/ordplot.grda_lda.R
#' @export
ordplot.grda_lda <- function(x, axes = c(1L, 2L), groups = x$group, X = NULL,
                             show_predictors = TRUE, top_predictors = 8L,
                             ellipses = TRUE, ellipse_level = 0.95,
                             hulls = FALSE, spiders = FALSE, centroids = TRUE,
                             point_size = 2.4, point_alpha = 0.88,
                             arrow_scale = 0.80, repel = NULL, palette = NULL,
                             title = NULL, subtitle = NULL, ...) {
  .ordplot_discriminant(x, axes = axes, groups = groups, X = X,
                        show_predictors = show_predictors,
                        top_predictors = top_predictors, ellipses = ellipses,
                        ellipse_level = ellipse_level, hulls = hulls,
                        spiders = spiders, centroids = centroids,
                        point_size = point_size, point_alpha = point_alpha,
                        arrow_scale = arrow_scale, repel = repel,
                        palette = palette, title = title, subtitle = subtitle,
                        axis_prefix = "LD")
}

#' @rdname ordplot.grda_lda
#' @export
plot.grda_lda <- function(x, ...) ordplot.grda_lda(x, ...)

#' @rdname ordplot.grda_lda
#' @param object A fitted \code{grda_lda} object.
#' @exportS3Method ggplot2::autoplot
autoplot.grda_lda <- function(object, ...) ordplot.grda_lda(object, ...)

#' Ordination biplot for Reduced-Rank Multinomial Logistic DA (grda_multinom) fits
#'
#' @param x A fitted \code{grda_multinom} object.
#' @param axes Integer vector of length 2 giving discriminant axes to plot.
#' @param groups Grouping factor (defaults to \code{x$group}).
#' @param X Optional predictor matrix for biplot correlation arrows.
#' @param show_predictors Logical; overlay top discriminant predictor arrows.
#' @param top_predictors Maximum predictor arrows to display (default 8).
#' @param ellipses Logical; draw normal confidence ellipses per class.
#' @param ellipse_level Confidence level for ellipses (default 0.95).
#' @param hulls,spiders,centroids Logical display toggles.
#' @param point_size,point_alpha,arrow_scale,repel,palette,title,subtitle Plot styling options.
#' @param ... Reserved for S3 compatibility.
#' @return A \code{ggplot2::ggplot} object.
#' @example examples/ordplot.grda_multinom.R
#' @export
ordplot.grda_multinom <- function(x, axes = c(1L, 2L), groups = x$group, X = NULL,
                                  show_predictors = TRUE, top_predictors = 8L,
                                  ellipses = TRUE, ellipse_level = 0.95,
                                  hulls = FALSE, spiders = FALSE, centroids = TRUE,
                                  point_size = 2.4, point_alpha = 0.88,
                                  arrow_scale = 0.80, repel = NULL, palette = NULL,
                                  title = NULL, subtitle = NULL, ...) {
  .ordplot_discriminant(x, axes = axes, groups = groups, X = X,
                        show_predictors = show_predictors,
                        top_predictors = top_predictors, ellipses = ellipses,
                        ellipse_level = ellipse_level, hulls = hulls,
                        spiders = spiders, centroids = centroids,
                        point_size = point_size, point_alpha = point_alpha,
                        arrow_scale = arrow_scale, repel = repel,
                        palette = palette, title = title, subtitle = subtitle,
                        axis_prefix = "MLD")
}

#' @rdname ordplot.grda_multinom
#' @export
plot.grda_multinom <- function(x, ...) ordplot.grda_multinom(x, ...)

#' @rdname ordplot.grda_multinom
#' @param object A fitted \code{grda_multinom} object.
#' @exportS3Method ggplot2::autoplot
autoplot.grda_multinom <- function(object, ...) ordplot.grda_multinom(object, ...)
