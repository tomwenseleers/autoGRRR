# Supervised response completion across exponential families,
# multi-omics cross-assay prediction with missing responses (breast.TCGA 3-omics & nutrimouse),
# and evolutionary phylogenetic GLS reduced-rank regression (ape::carnivora).
.libPaths("C:/R/R-4.5.0/library")
suppressPackageStartupMessages({
  library(autoGRRR)
  library(ape)
  library(ggplot2)
  library(patchwork)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoGRRR/benchmarks/results"
fig_dir <- "c:/Users/bherr/Documents/Github/autoGRRR/autoGRRR-paper/source/figures"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

r2_score <- function(truth, pred) 1 - sum((truth - pred)^2) / sum((truth - mean(truth))^2)

# ==============================================================================
# PART A: Supervised Response Completion Grid (0-60% NA across 5 EDF models)
# ==============================================================================
cat("=== Part A: Supervised Response Completion Grid ===\n")
n_s <- 100L; q_s <- 8L; p_s <- 30L; k_s <- 2L; nrep <- 8L
comp_rows <- list()

for (fam_nm in c("Gaussian RDA", "Correlation RDA (scale_Y)", "Poisson-log GRDA", "NB2-log GRDA", "Binomial-logit (w=10)")) {
  for (mf in c(0.0, 0.2, 0.4, 0.6)) {
    exact_cnt <- 0L; null_ok <- 0L; r2_vec <- numeric(nrep); tm_vec <- numeric(nrep)
    for (rep in seq_len(nrep)) {
      set.seed(90000L + match(fam_nm, c("Gaussian RDA","Correlation RDA (scale_Y)","Poisson-log GRDA","NB2-log GRDA","Binomial-logit (w=10)")) * 1000L + round(mf * 100) * 20L + rep)
      X <- matrix(rnorm(n_s * q_s), n_s, q_s)
      C0 <- qr.Q(qr(matrix(rnorm(q_s * k_s), q_s, k_s)))
      V0 <- qr.Q(qr(matrix(rnorm(p_s * k_s), p_s, k_s)))
      mask <- if (mf > 0) matrix(runif(n_s * p_s) < mf, n_s, p_s) else matrix(FALSE, n_s, p_s)
      idx <- if (mf > 0) mask else matrix(TRUE, n_s, p_s)

      if (fam_nm == "Gaussian RDA") {
        M <- (X %*% C0) %*% diag(c(6.5, 5.2)) %*% t(V0)
        Y <- M + matrix(rnorm(n_s * p_s), n_s, p_s)
        Yin <- Y; if (mf > 0) Yin[mask] <- NA_real_
        t0 <- proc.time()[3]
        ft <- grrr(Yin, X, family = gaussian(), ic = "prediction", max_rank = 5L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        r2_vec[rep] <- r2_score(M[idx], predict(ft)[idx])
        exact_cnt <- exact_cnt + (ft$k == k_s)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rnorm(n_s * p_s), n_s, p_s); Yn[mask] <- NA_real_
          null_ok <- null_ok + (grrr(Yn, X, family = gaussian(), dispersion = 1, max_rank = 4L, ncores = 4L)$k == 0L)
        }
      } else if (fam_nm == "Correlation RDA (scale_Y)") {
        sc_col <- seq(0.5, 5.0, length.out = p_s)
        V_bal <- cbind(rep(c(1, -1), length.out = p_s), rep(c(1, 1, -1, -1), length.out = p_s)) / sqrt(p_s)
        M0 <- (X %*% C0) %*% diag(c(6.5, 5.2)) %*% t(V_bal)
        M <- sweep(M0, 2L, sc_col, "*")
        Y <- M + sweep(matrix(rnorm(n_s * p_s), n_s, p_s), 2L, sc_col, "*")
        Yin <- Y; if (mf > 0) Yin[mask] <- NA_real_
        t0 <- proc.time()[3]
        ft <- grrr(Yin, X, family = gaussian(), scale_Y = TRUE, ic = "prediction", max_rank = 5L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        r2_vec[rep] <- r2_score(M[idx], predict(ft)[idx])
        exact_cnt <- exact_cnt + (ft$k == k_s)
        if (rep <= 4L && mf == 0.2) {
          Yn <- sweep(matrix(rnorm(n_s * p_s), n_s, p_s), 2L, sc_col, "*"); Yn[mask] <- NA_real_
          null_ok <- null_ok + (grrr(Yn, X, family = gaussian(), scale_Y = TRUE, max_rank = 4L, ncores = 4L)$k == 0L)
        }
      } else if (fam_nm == "Poisson-log GRDA") {
        eta <- 1.5 + (X %*% C0) %*% diag(c(3.0, 2.5)) %*% t(V0)
        Y <- matrix(rpois(n_s * p_s, exp(eta)), n_s, p_s)
        Yin <- Y; if (mf > 0) Yin[mask] <- NA_real_
        t0 <- proc.time()[3]
        ft <- grrr(Yin, X, family = poisson("log"), ic = "prediction", max_rank = 5L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        r2_vec[rep] <- r2_score(eta[idx], predict(ft, type = "link")[idx])
        exact_cnt <- exact_cnt + (ft$k == k_s)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rpois(n_s * p_s, 5), n_s, p_s); Yn[mask] <- NA_real_
          null_ok <- null_ok + (grrr(Yn, X, family = poisson("log"), max_rank = 4L, ncores = 4L)$k == 0L)
        }
      } else if (fam_nm == "NB2-log GRDA") {
        eta <- 1.7 + (X %*% C0) %*% diag(c(3.8, 3.2)) %*% t(V0)
        Y <- matrix(rnbinom(n_s * p_s, mu = exp(eta), size = 6), n_s, p_s)
        Yin <- Y; if (mf > 0) Yin[mask] <- NA_real_
        t0 <- proc.time()[3]
        ft <- grrr(Yin, X, family = grrr_nb(), ic = "prediction", max_rank = 5L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        r2_vec[rep] <- r2_score(eta[idx], predict(ft, type = "link")[idx])
        exact_cnt <- exact_cnt + (ft$k == k_s)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rnbinom(n_s * p_s, mu = 6, size = 6), n_s, p_s); Yn[mask] <- NA_real_
          null_ok <- null_ok + (grrr(Yn, X, family = grrr_nb(), max_rank = 4L, ncores = 4L)$k == 0L)
        }
      } else {
        eta <- (X %*% C0) %*% diag(c(5.0, 4.2)) %*% t(V0)
        P0 <- plogis(eta)
        Y <- matrix(rbinom(n_s * p_s, 10L, P0) / 10, n_s, p_s)
        Yin <- Y; if (mf > 0) Yin[mask] <- NA_real_
        t0 <- proc.time()[3]
        ft <- grrr(Yin, X, family = binomial("logit"), trials = 10L, ic = "prediction", max_rank = 5L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        r2_vec[rep] <- r2_score(P0[idx], predict(ft, type = "response")[idx])
        exact_cnt <- exact_cnt + (ft$k == k_s)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rbinom(n_s * p_s, 10L, 0.5) / 10, n_s, p_s); Yn[mask] <- NA_real_
          null_ok <- null_ok + (grrr(Yn, X, family = binomial("logit"), trials = 10L, max_rank = 4L, ncores = 4L)$k == 0L)
        }
      }
    }
    comp_rows[[length(comp_rows) + 1L]] <- data.frame(
      family = fam_nm, missing_pct = 100 * mf,
      exact_rank_rate = exact_cnt / nrep,
      null_exact_20pct = if (mf == 0.2) null_ok / 4 else NA_real_,
      mean_r2 = mean(r2_vec), mean_time_s = mean(tm_vec)
    )
    cat(sprintf("  %-25s %2.0f%% NA: exact=%3.0f%%  R2=%.4f  time=%.2fs\n",
                fam_nm, 100 * mf, 100 * exact_cnt / nrep, mean(r2_vec), mean(tm_vec)))
  }
}
df_comp <- do.call(rbind, comp_rows)
write.csv(df_comp, file.path(res_dir, "grrr_completion.csv"), row.names = FALSE)

# ==============================================================================
# PART B: Multi-Omics Cross-Assay Prediction & Missing-Response Completion
#   (B1) TCGA Breast 3-omics: (miRNA + mRNA) -> 142 RPPA proteins (0% & 25% missing Y)
#   (B2) Nutrimouse: 120 hepatic genes + genotype/diet -> 21 compositional fatty acids
# ==============================================================================
cat("=== Part B: Multi-Omics Cross-Assay Regression & Completion ===\n")
data(breast.TCGA, package = "mixOmics")
X_tcga <- cbind(breast.TCGA$data.train$mirna, breast.TCGA$data.train$mrna) # 150 x 384
Y_prot <- breast.TCGA$data.train$protein                                  # 150 x 142
set.seed(91001)
folds_t <- sample(rep(1:5, length.out = nrow(X_tcga)))
tcga3_rows <- list()
for (fd in 1:5) {
  te <- which(folds_t == fd); tr <- which(folds_t != fd)
  # Complete training responses
  f_ridge <- grrr(Y_prot[tr, ], X_tcga[tr, ], ridge_c = 0.5, ic = "prediction", max_rank = 15L, ncores = 4L)
  pr_r <- predict(f_ridge, newdata = X_tcga[te, ])
  f_sp <- grrr(Y_prot[tr, ], X_tcga[tr, ], sparse = "predictors", ridge_c = 0.5, ic = "prediction", max_rank = 10L, ncores = 4L)
  pr_s <- predict(f_sp, newdata = X_tcga[te, ])
  # 25% randomly missing proteomics cells in training set!
  set.seed(91100L + fd)
  Y_tr_na <- Y_prot[tr, ]
  Y_tr_na[matrix(runif(length(Y_tr_na)) < 0.25, nrow(Y_tr_na), ncol(Y_tr_na))] <- NA_real_
  f_na <- grrr(Y_tr_na, X_tcga[tr, ], ridge_c = 0.5, ic = "prediction", max_rank = 15L, ncores = 4L)
  pr_na <- predict(f_na, newdata = X_tcga[te, ])

  base_m <- matrix(rep(colMeans(Y_prot[tr, ]), each = length(te)), length(te), ncol(Y_prot))
  for (it in list(list("SVD-ridge GRRR (complete Y)", f_ridge$k, ncol(X_tcga), pr_r),
                  list("Sparse-X GRRR (complete Y)", f_sp$k, sum(rowSums(abs(f_sp$C)) > 0), pr_s),
                  list("SVD-ridge GRRR (25% NA in Y)", f_na$k, ncol(X_tcga), pr_na),
                  list("Training mean", 0L, 0L, base_m))) {
    tcga3_rows[[length(tcga3_rows) + 1L]] <- data.frame(
      dataset = "TCGA 3-omics (miRNA+mRNA -> Protein)", fold = fd,
      method = it[[1]], k_hat = it[[2]], active_X = it[[3]],
      test_r2 = r2_score(Y_prot[te, ], it[[4]]),
      test_rmse = sqrt(mean((Y_prot[te, ] - it[[4]])^2))
    )
  }
}

# B2: Nutrimouse (40 mice: 120 hepatic genes + diet/genotype -> 21 compositional hepatic lipids)
data(nutrimouse, package = "mixOmics")
X_nut <- cbind(scale(as.matrix(nutrimouse$gene)),
               model.matrix(~ diet + genotype - 1, data = data.frame(diet = nutrimouse$diet, genotype = nutrimouse$genotype))[, -1])
Y_lip <- as.matrix(nutrimouse$lipid)
Y_lip_prop <- sweep(Y_lip, 1L, rowSums(Y_lip), "/")
Y_lip_ilr <- coda_transform(Y_lip_prop, method = "ilr", pseudocount = 0.005)
set.seed(92001)
folds_n <- sample(rep(1:5, length.out = nrow(X_nut)))
for (fd in 1:5) {
  te <- which(folds_n == fd); tr <- which(folds_n != fd)
  f_g <- grrr(Y_lip[tr, ], X_nut[tr, ], ridge_c = 0.5, ic = "prediction", max_rank = 8L, ncores = 4L)
  pr_g <- predict(f_g, newdata = X_nut[te, ])
  f_sp <- grrr(Y_lip[tr, ], X_nut[tr, ], sparse = "predictors", ridge_c = 0.5, ic = "prediction", max_rank = 6L, ncores = 4L)
  pr_sp <- predict(f_sp, newdata = X_nut[te, ])
  # 25% NA in training lipids
  set.seed(92100L + fd)
  Y_tr_na <- Y_lip[tr, ]
  Y_tr_na[matrix(runif(length(Y_tr_na)) < 0.25, nrow(Y_tr_na), ncol(Y_tr_na))] <- NA_real_
  f_na <- grrr(Y_tr_na, X_nut[tr, ], ridge_c = 0.5, ic = "prediction", max_rank = 8L, ncores = 4L)
  pr_na <- predict(f_na, newdata = X_nut[te, ])
  base_m <- matrix(rep(colMeans(Y_lip[tr, ]), each = length(te)), length(te), ncol(Y_lip))
  for (it in list(list("SVD-ridge GRRR (complete Y)", f_g$k, ncol(X_nut), pr_g),
                  list("Sparse-X GRRR (complete Y)", f_sp$k, sum(rowSums(abs(f_sp$C)) > 0), pr_sp),
                  list("SVD-ridge GRRR (25% NA in Y)", f_na$k, ncol(X_nut), pr_na),
                  list("Training mean", 0L, 0L, base_m))) {
    tcga3_rows[[length(tcga3_rows) + 1L]] <- data.frame(
      dataset = "Nutrimouse (Genes+Diet -> Lipids)", fold = fd,
      method = it[[1]], k_hat = it[[2]], active_X = it[[3]],
      test_r2 = r2_score(Y_lip[te, ], it[[4]]),
      test_rmse = sqrt(mean((Y_lip[te, ] - it[[4]])^2))
    )
  }
}
df_mo_grrr <- aggregate(cbind(k_hat, active_X, test_r2, test_rmse) ~ dataset + method,
                        data = do.call(rbind, tcga3_rows), FUN = mean)
write.csv(df_mo_grrr, file.path(res_dir, "multiomics_grrr_completion.csv"), row.names = FALSE)
print(df_mo_grrr)

# ==============================================================================
# PART C: Evolutionary Phylogenetic GLS RRR (ape::carnivora)
#   Predict 6 numeric life-history traits (39.7% natural NAs!) from 4 body/brain allometry predictors
# ==============================================================================
cat("=== Part C: Evolutionary & Phylogenetic GLS RRR (ape::carnivora) ===\n")
data(carnivora, package = "ape")
carn <- carnivora
carn$Species <- make.unique(as.character(carn$Species))
for (col in c("SuperFamily", "Family", "Genus", "Species")) carn[[col]] <- as.factor(carn[[col]])
tree <- ape::compute.brlen(ape::as.phylo(~SuperFamily/Family/Genus/Species, data = carn), method = "Grafen")
C_phylo <- ape::vcv(tree)
carn <- carn[match(rownames(C_phylo), as.character(carn$Species)), ]

X_allom <- log(as.matrix(carn[, c("FW", "SW", "FB", "SB")]))         # complete 112 x 4 body/brain size
Y_lh    <- log(as.matrix(carn[, c("LS", "GL", "BW", "WA", "AI", "LY")])) # 112 x 6, 39.7% natural NAs!
cat(sprintf("Carnivora life-history matrix: %d species x %d traits, %.1f%% natural NAs\n",
            nrow(Y_lh), ncol(Y_lh), 100 * mean(is.na(Y_lh))))

# 5-fold CV predicting life-history traits across species (natively handling 39.7% natural NAs in Y_lh!)
set.seed(93001)
folds_c <- sample(rep(1:5, length.out = nrow(Y_lh)))
phylo_cv <- list()
for (fd in 1:5) {
  te <- which(folds_c == fd); tr <- which(folds_c != fd)
  # Standardise responses on training observed cells
  mu_y <- colMeans(Y_lh[tr, ], na.rm = TRUE)
  sd_y <- apply(Y_lh[tr, ], 2L, sd, na.rm = TRUE)
  Y_tr_s <- sweep(sweep(Y_lh[tr, ], 2L, mu_y, "-"), 2L, sd_y, "/")
  Y_te_s <- sweep(sweep(Y_lh[te, ], 2L, mu_y, "-"), 2L, sd_y, "/")
  obs_te <- !is.na(Y_te_s)

  # 1. Ordinary GRRR with natural NAs
  f_ord <- grrr(Y_tr_s, X_allom[tr, ], ic = "prediction", ncores = 2L)
  pr_ord <- predict(f_ord, newdata = X_allom[te, ])

  # 2. Partial GRRR controlling for Family taxonomic clade (W)
  W_clade <- model.matrix(~ Family - 1, data = carn)
  # Keep families with >= 2 training species
  keep_w <- colSums(W_clade[tr, , drop = FALSE]) >= 2L
  W_use <- W_clade[, keep_w, drop = FALSE]
  if (ncol(W_use) >= 1L) W_use <- W_use[, -ncol(W_use), drop = FALSE]
  f_part <- grrr(Y_tr_s, X_allom[tr, ], W = W_use[tr, , drop = FALSE], ic = "prediction", ncores = 2L)
  pr_part <- predict(f_part, newdata = X_allom[te, ], W_new = W_use[te, , drop = FALSE])

  # 3. Species-mean baseline (0 on standardised scale)
  pr_mean <- matrix(0, length(te), ncol(Y_lh))

  for (it in list(list("Allometry GRRR (39.7% NA)", f_ord$k, pr_ord),
                  list("Taxonomic-partial GRRR (W=Family)", f_part$k, pr_part),
                  list("Trait mean", 0L, pr_mean))) {
    phylo_cv[[length(phylo_cv) + 1L]] <- data.frame(
      fold = fd, method = it[[1]], k_hat = it[[2]],
      test_r2 = r2_score(Y_te_s[obs_te], it[[3]][obs_te]),
      test_rmse = sqrt(mean((Y_te_s[obs_te] - it[[3]][obs_te])^2))
    )
  }
}
df_carn_grrr <- aggregate(cbind(k_hat, test_r2, test_rmse) ~ method, data = do.call(rbind, phylo_cv), FUN = mean)
write.csv(df_carn_grrr, file.path(res_dir, "phylo_carnivora_grrr.csv"), row.names = FALSE)
print(df_carn_grrr)

# Also run exact Revell GLS phylogenetic RRR via Cholesky whitening on the complete 2-trait subset (LS, GL; n=91)
# and 4-trait subset (LS, GL, BW, WA; n=53)
Y_cc4 <- scale(Y_lh[, c("LS", "GL", "BW", "WA")])
cc <- complete.cases(Y_cc4)
Y_c <- Y_cc4[cc, ]; X_c <- scale(X_allom[cc, ]); C_c <- C_phylo[cc, cc]
L <- t(chol(C_c))
white <- function(A) forwardsolve(L, as.matrix(A))
f_ols_c <- grrr(Y_c, X_c, ic = "prediction", ncores = 2L)
f_gls_c <- grrr(white(Y_c), white(X_c), W = white(matrix(1, nrow(Y_c), 1)),
                column_intercept = FALSE, scale_X = FALSE, scale_Y = FALSE, ic = "prediction", ncores = 2L)
df_pgls <- data.frame(
  model = c("Ordinary RRR (unwhitened)", "Phylogenetic GLS RRR (Cholesky whitened)"),
  n_species = nrow(Y_c), n_traits = ncol(Y_c), k_hat = c(f_ols_c$k, f_gls_c$k),
  r2_in = c(r2_score(Y_c, predict(f_ols_c)), r2_score(white(Y_c), predict(f_gls_c)))
)
write.csv(df_pgls, file.path(res_dir, "phylo_gls_rrr.csv"), row.names = FALSE)
print(df_pgls)

# ==============================================================================
# FIGURE: Supervised Completion, Multi-Omics 3-Block & Evolutionary Carnivora
# ==============================================================================
INK <- "#0F2537"; MUTED <- "#4A6074"; GRID <- "#E5ECF1"
TEAL <- "#00798C"; CORAL <- "#C84B31"; INDIGO <- "#3B3F9E"; GOLD <- "#D98A1A"; GREEN <- "#2A9D8F"; SLATE <- "#5E7180"

theme_jmlr <- function(base_size = 9.0) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = INK),
      plot.title = element_text(face = "bold", size = base_size + 0.6, colour = INK, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.1, colour = MUTED, margin = margin(b = 5)),
      axis.title = element_text(size = base_size - 0.3, colour = INK, face = "bold"),
      axis.text = element_text(size = base_size - 0.9, colour = MUTED),
      axis.line = element_line(colour = "#C8D5DF", linewidth = 0.45),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.4, colour = INK),
      legend.position = "bottom",
      legend.key.size = unit(0.36, "cm"),
      plot.margin = margin(6, 10, 6, 8)
    )
}

pA <- ggplot(df_comp, aes(x = missing_pct, y = mean_r2, colour = family, shape = family)) +
  geom_line(linewidth = 0.85, alpha = 0.9) + geom_point(size = 2.3) +
  scale_colour_manual(values = c("Gaussian RDA" = INDIGO, "Correlation RDA (scale_Y)" = TEAL,
                                 "Poisson-log GRDA" = GREEN, "NB2-log GRDA" = GOLD,
                                 "Binomial-logit (w=10)" = CORAL)) +
  scale_x_continuous(breaks = c(0, 20, 40, 60)) +
  coord_cartesian(ylim = c(0.945, 0.995)) +
  labs(title = "A. Multi-family response completion (100x30, k=2)",
       subtitle = "100% exact rank recovery at all missingness levels (8 reps)",
       x = "Missing responses in Y (%)", y = expression("Held-out reconstruction " * R^2)) +
  theme_jmlr() + guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2))

df_mo_grrr$method <- factor(df_mo_grrr$method,
  levels = c("SVD-ridge GRRR (complete Y)", "SVD-ridge GRRR (25% NA in Y)", "Sparse-X GRRR (complete Y)", "Training mean"))
pB <- ggplot(df_mo_grrr, aes(x = dataset, y = test_r2, fill = method)) +
  geom_col(position = position_dodge(0.80), width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", test_r2)),
            position = position_dodge(0.80), vjust = -0.45, size = 2.35, colour = INK) +
  scale_fill_manual(values = c("SVD-ridge GRRR (complete Y)" = TEAL,
                               "SVD-ridge GRRR (25% NA in Y)" = INDIGO,
                               "Sparse-X GRRR (complete Y)" = CORAL,
                               "Training mean" = SLATE)) +
  scale_x_discrete(labels = c("Nutrimouse\n(Genes+Diet -> Lipids)", "TCGA 3-omics\n(miRNA+mRNA -> Prot.)")) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(title = "B. Multi-omics prediction with missing Y",
       subtitle = "5-fold CV test R2 (complete vs. 25% missing training Y)",
       x = NULL, y = expression("Held-out test " * R^2)) +
  theme_jmlr() + guides(fill = guide_legend(ncol = 2))

df_carn_grrr$method <- factor(df_carn_grrr$method,
  levels = c("Allometry GRRR (39.7% NA)", "Taxonomic-partial GRRR (W=Family)", "Trait mean"))
pC <- ggplot(df_carn_grrr, aes(x = method, y = test_r2, fill = method)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.35) +
  geom_col(width = 0.56, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", test_r2), vjust = ifelse(test_r2 >= 0, -0.5, 1.35)),
            size = 2.8, colour = INK) +
  scale_fill_manual(values = c("Allometry GRRR (39.7% NA)" = INDIGO,
                               "Taxonomic-partial GRRR (W=Family)" = TEAL,
                               "Trait mean" = SLATE)) +
  scale_x_discrete(labels = c("Allometry GRRR\n(39.7% NA)", "Partial GRRR\n(W = Family)", "Trait\nmean")) +
  coord_cartesian(ylim = c(-0.08, 0.46)) +
  labs(title = "C. Carnivora life-history prediction (112 x 6)",
       subtitle = "5-fold species CV predicting 6 traits (39.7% natural NAs)",
       x = NULL, y = expression("Standardised held-out " * R^2)) +
  theme_jmlr()

fig_g <- (pA | pB | pC) + plot_layout(widths = c(1.05, 1.15, 0.90))
ggsave(file.path(fig_dir, "multiomics_phylo_grrr.pdf"), fig_g, width = 11.4, height = 4.3, device = cairo_pdf, bg = "white")
ggsave(file.path(fig_dir, "multiomics_phylo_grrr.png"), fig_g, width = 11.4, height = 4.3, dpi = 300, bg = "white")
cat("Saved multiomics_phylo_grrr.pdf/.png successfully.\n")
