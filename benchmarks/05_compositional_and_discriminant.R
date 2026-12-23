# Benchmark 5: Pseudocount-Free Compositional GRDA (Simulation + Arctic Soil 16S + ArcticLake)
# and High-Dimensional Discriminant Analysis (grda_lda & grda_multinom on SRBCT & breast.TCGA)
library(autoGRRR)
library(Matrix)
library(vegan)
library(gllvm)
library(mixOmics)
library(glmnet)
library(MASS)
library(ggplot2)

set.seed(2026)
res_dir <- "benchmarks/results"
fig_pkg_dir <- "autoGRRR/man/figures"
fig_vig_dir <- "autoGRRR/vignettes/figures"
fig_pap_dir <- "autoGRRR-paper/source/figures"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_pkg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_vig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_pap_dir, recursive = TRUE, showWarnings = FALSE)

js_div <- function(P, Q) {
  eps <- 1e-12
  P <- pmax(P, eps); P <- sweep(P, 1L, rowSums(P), "/")
  Q <- pmax(Q, eps); Q <- sweep(Q, 1L, rowSums(Q), "/")
  M <- 0.5 * (P + Q)
  mean(0.5 * rowSums(P * log(P / M)) + 0.5 * rowSums(Q * log(Q / M)))
}
bc_dist <- function(P, Q) {
  P <- sweep(P, 1L, pmax(rowSums(P), 1e-12), "/")
  Q <- sweep(Q, 1L, pmax(rowSums(Q), 1e-12), "/")
  mean(0.5 * rowSums(abs(P - Q)))
}
clr_r2 <- function(eta_hat, eta_true) {
  eh <- sweep(eta_hat, 1L, rowMeans(eta_hat), "-")
  et <- sweep(eta_true, 1L, rowMeans(eta_true), "-")
  eh <- sweep(eh, 2L, colMeans(eh), "-")
  et <- sweep(et, 2L, colMeans(et), "-")
  if (sd(c(eh)) < 1e-12) return(0)
  cor(c(eh), c(et))^2
}
softmax_rows <- function(M) {
  rm <- apply(M, 1L, max)
  ex <- exp(M - rm)
  ex / rowSums(ex)
}
mc_logloss <- function(y_true, P_prob) {
  idx <- cbind(seq_along(y_true), match(as.character(y_true), colnames(P_prob)))
  -mean(log(pmax(1e-7, P_prob[idx])))
}

# ==============================================================================
# 5A. Supervised Compositional Count Simulation (10 reps, 120x200, NB2 theta=4)
#     20x sequencing depth variation + dominant-taxon bloom shift along X1
# ==============================================================================
cat("=== 5A: Supervised Compositional Count Simulation (10 reps) ===\n")
n_tr <- 120L; n_te <- 40L; n_tot <- n_tr + n_te
p <- 200L; q <- 8L; k_true <- 2L; n_reps <- 10L

sim_rows <- list()
for (rep_i in seq_len(n_reps)) {
  set.seed(7100 + rep_i)
  X_all <- matrix(rnorm(n_tot * q), n_tot, q)
  C_true <- matrix(0, q, k_true)
  C_true[1:3, 1] <- c(0.85, -0.55, 0.45)
  C_true[4:6, 2] <- c(0.75, 0.60, -0.45)
  V_true <- matrix(rnorm(p * k_true, 0, 0.75), p, k_true)
  V_true[1:4, 1] <- c(2.4, 2.1, 1.9, 1.8)
  V_true <- sweep(V_true, 2L, colMeans(V_true), "-")

  col_alpha <- rnorm(p, -0.4, 1.0)
  col_alpha[1:4] <- c(2.2, 2.0, 1.8, 1.7)
  depth <- log(runif(n_tot, 15, 300))
  signal_all <- (X_all %*% C_true) %*% t(V_true)
  eta_all <- outer(depth, rep(1, p)) + outer(rep(1, n_tot), col_alpha) + signal_all
  Y_all <- matrix(rnbinom(n_tot * p, mu = exp(eta_all), size = 4.0), n_tot, p)
  if (any(rowSums(Y_all) == 0)) Y_all[rowSums(Y_all) == 0, 1] <- 1
  keep_j <- colSums(Y_all[seq_len(n_tr), ]) > 0
  Y_tr <- Y_all[seq_len(n_tr), keep_j, drop = FALSE]
  X_tr <- X_all[seq_len(n_tr), , drop = FALSE]
  X_te <- X_all[(n_tr + 1L):n_tot, , drop = FALSE]
  sig_tr <- signal_all[seq_len(n_tr), keep_j, drop = FALSE]
  pi_te_true <- softmax_rows(outer(rep(1, n_te), col_alpha[keep_j]) +
                               signal_all[(n_tr + 1L):n_tot, keep_j, drop = FALSE])
  pj <- ncol(Y_tr)

  add_row <- function(method, k_hat, r2_val, js_val, bc_val, tm) {
    sim_rows[[length(sim_rows) + 1L]] <<- data.frame(
      rep = rep_i, method = method, k_hat = k_hat, exact_k = as.integer(k_hat == k_true),
      clr_r2 = r2_val, test_jsd = js_val, test_bc = bc_val, time_s = tm,
      zero_frac = mean(Y_tr == 0), stringsAsFactors = FALSE
    )
  }

  # 1. NB2 Compositional GRDA (row_intercept = TRUE, column_intercept = TRUE)
  t0 <- proc.time()[3]
  f_nb_c <- grrr(Y_tr, X_tr, family = grda_nb(),
                         column_intercept = TRUE, row_intercept = TRUE,
                         ic = "prediction", max_rank = 6L, ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_nb_c$k > 0L) tcrossprod(f_nb_c$F, f_nb_c$V_scaled) else matrix(0, n_tr, pj)
  pi_hat <- fitted_compositions(f_nb_c, newdata = X_te)
  add_row("NB2 Compositional GRDA", f_nb_c$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 2. NB2 Fixed-Offset GRDA
  off_tr <- matrix(log(pmax(1, rowSums(Y_tr)) / median(rowSums(Y_tr))), n_tr, pj)
  t0 <- proc.time()[3]
  f_nb_o <- grrr(Y_tr, X_tr, family = grda_nb(), offset = off_tr,
                         column_intercept = TRUE, row_intercept = FALSE,
                         ic = "prediction", max_rank = 6L, ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_nb_o$k > 0L) tcrossprod(f_nb_o$F, f_nb_o$V_scaled) else matrix(0, n_tr, pj)
  pi_hat <- fitted_compositions(f_nb_o, newdata = X_te)
  add_row("NB2 Fixed-Offset GRDA", f_nb_o$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 3. Poisson (Multinomial) Compositional GRDA
  t0 <- proc.time()[3]
  f_po_c <- grrr(Y_tr, X_tr, family = poisson("log"),
                         column_intercept = TRUE, row_intercept = TRUE,
                         ic = "prediction", max_rank = 6L, ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_po_c$k > 0L) tcrossprod(f_po_c$F, f_po_c$V_scaled) else matrix(0, n_tr, pj)
  pi_hat <- fitted_compositions(f_po_c, newdata = X_te)
  add_row("Poisson (Multinom.) GRDA", f_po_c$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 4. CLR-RDA (delta = 1)
  t0 <- proc.time()[3]
  Y_clr1 <- coda_transform(Y_tr, "clr", pseudocount = 1.0)
  f_clr1 <- grrr(Y_clr1, X_tr, family = gaussian(), ic = "prediction", ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_clr1$k > 0L) tcrossprod(f_clr1$F, f_clr1$V_scaled) else matrix(0, n_tr, pj)
  pi_hat <- softmax_rows(predict(f_clr1, newdata = X_te))
  add_row("CLR-RDA (delta = 1)", f_clr1$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 5. CLR-RDA (delta = 0.01)
  t0 <- proc.time()[3]
  Y_clr01 <- coda_transform(Y_tr, "clr", pseudocount = 0.01)
  f_clr01 <- grrr(Y_clr01, X_tr, family = gaussian(), ic = "prediction", ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_clr01$k > 0L) tcrossprod(f_clr01$F, f_clr01$V_scaled) else matrix(0, n_tr, pj)
  pi_hat <- softmax_rows(predict(f_clr01, newdata = X_te))
  add_row("CLR-RDA (delta = 0.01)", f_clr01$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 6. ILR-RDA (delta = 0.5)
  t0 <- proc.time()[3]
  Y_ilr <- coda_transform(Y_tr, "ilr", pseudocount = 0.5)
  H_ilr <- attr(Y_ilr, "ilr_basis")
  f_ilr <- grrr(Y_ilr, X_tr, family = gaussian(), ic = "prediction", ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_ilr$k > 0L) tcrossprod(f_ilr$F, f_ilr$V_scaled) %*% t(H_ilr) else matrix(0, n_tr, pj)
  pi_hat <- softmax_rows(predict(f_ilr, newdata = X_te) %*% t(H_ilr))
  add_row("ILR-RDA (delta = 0.5)", f_ilr$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pi_hat), bc_dist(pi_te_true, pi_hat), tm)

  # 7. CAC-RDA (Zhang et al. 2024)
  t0 <- proc.time()[3]
  Y_cac <- coda_transform(Y_tr, "cac")
  f_cac <- grrr(Y_cac, X_tr, family = gaussian(), ic = "prediction", ncores = 8L)
  tm <- proc.time()[3] - t0
  sig_hat <- if (f_cac$k > 0L) tcrossprod(f_cac$F, f_cac$V_scaled) else matrix(0, n_tr, pj)
  a_tr_mean <- mean(asin(sqrt(Y_tr / rowSums(Y_tr))))
  pr_cac <- sin(pmin(pmax(predict(f_cac, newdata = X_te) + a_tr_mean, 0), pi / 2))^2
  pr_cac <- sweep(pr_cac, 1L, pmax(rowSums(pr_cac), 1e-12), "/")
  add_row("CAC-RDA (Zhang 2024)", f_cac$k, clr_r2(sig_hat, sig_tr),
          js_div(pi_te_true, pr_cac), bc_dist(pi_te_true, pr_cac), tm)

  # 8. Bray-Curtis db-RDA (grda_dbrda)
  t0 <- proc.time()[3]
  D_bc <- vegan::vegdist(Y_tr / rowSums(Y_tr), method = "bray")
  f_db <- grda_dbrda(D_bc, X_tr, add = "lingoes", ic = "prediction", ncores = 8L)
  tm <- proc.time()[3] - t0
  Z_true <- X_tr %*% C_true
  r2_db <- if (f_db$k > 0L) mean(sapply(summary(lm(Z_true ~ f_db$F)), function(s) s$r.squared)) else 0
  add_row("Bray-Curtis db-RDA", f_db$k, r2_db, NA_real_, NA_real_, tm)

  # 9. vegan::cca + anova.cca
  t0 <- proc.time()[3]
  vc <- vegan::cca(Y_tr ~ ., data = as.data.frame(X_tr))
  va <- suppressMessages(vegan::anova.cca(vc, by = "axis", permutations = 99L))
  k_cca <- sum(va$`Pr(>F)`[!is.na(va$`Pr(>F)`)] < 0.05)
  tm <- proc.time()[3] - t0
  Z_cca <- vegan::scores(vc, display = "lc", choices = seq_len(max(1L, k_cca)))
  r2_cca <- if (k_cca > 0L) mean(sapply(summary(lm(Z_true ~ Z_cca)), function(s) s$r.squared)) else 0
  add_row("vegan::cca + anova", k_cca, r2_cca, NA_real_, NA_real_, tm)
}

sim_raw <- do.call(rbind, sim_rows)
write.csv(sim_raw, file.path(res_dir, "coda_grda_sim_raw.csv"), row.names = FALSE)

meth_order <- unique(sim_raw$method)
sim_sum <- do.call(rbind, lapply(meth_order, function(m) {
  d <- sim_raw[sim_raw$method == m, ]
  data.frame(
    method = m,
    exact_k_pct = 100 * mean(d$exact_k),
    median_k = median(d$k_hat),
    mean_k = mean(d$k_hat),
    clr_r2_mean = mean(d$clr_r2, na.rm = TRUE),
    clr_r2_sd = sd(d$clr_r2, na.rm = TRUE),
    test_jsd = mean(d$test_jsd, na.rm = TRUE),
    test_bc = mean(d$test_bc, na.rm = TRUE),
    time_s = mean(d$time_s),
    stringsAsFactors = FALSE
  )
}))
print(sim_sum, digits = 4, row.names = FALSE)
write.csv(sim_sum, file.path(res_dir, "coda_grda_sim_summary.csv"), row.names = FALSE)

# ==============================================================================
# 5B. Real Arctic Soil 16S Microbiome (gllvm::microbialdata, 56 x 985 OTUs)
# ==============================================================================
cat("\n=== 5B: Real Arctic Soil 16S Microbiome Compositional GRDA (56 x 985) ===\n")
data(microbialdata, package = "gllvm")
Y_mic_all <- as.matrix(microbialdata$Y)
keep_otu <- colSums(Y_mic_all > 0) >= 5L
Y_mic <- Y_mic_all[, keep_otu, drop = FALSE]
X_mic <- model.matrix(~ pH + SOM + Phosp + Soiltype + Region - 1, data = microbialdata$X)
colnames(X_mic) <- make.names(colnames(X_mic))
X_mic <- X_mic[, qr(scale(X_mic))$pivot[seq_len(qr(scale(X_mic))$rank)], drop = FALSE]
n_m <- nrow(Y_mic); p_m <- ncol(Y_mic)
P_obs_mic <- Y_mic / rowSums(Y_mic)
lib_off <- matrix(log(rowSums(Y_mic) / median(rowSums(Y_mic))), n_m, p_m)

t0 <- proc.time()[3]
fit_mic_coda <- grrr(Y_mic, X_mic, family = grda_nb(),
                             column_intercept = TRUE, row_intercept = TRUE,
                             dispersion_mode = "column", ic = "prediction",
                             max_rank = 6L, ncores = 8L)
t_mic_coda <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mic_coda_sp <- grrr(Y_mic, X_mic, family = grda_nb(),
                                column_intercept = TRUE, row_intercept = TRUE,
                                dispersion_mode = "column", sparse = "responses",
                                ic = "prediction", max_rank = 6L, ncores = 8L)
t_mic_coda_sp <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mic_off <- grrr(Y_mic, X_mic, family = grda_nb(), offset = lib_off,
                            column_intercept = TRUE, row_intercept = FALSE,
                            dispersion_mode = "column", ic = "prediction",
                            max_rank = 6L, ncores = 8L)
t_mic_off <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mic_clr <- grrr(coda_transform(Y_mic, "clr", 0.5), X_mic,
                            family = gaussian(), ic = "prediction", ncores = 8L)
t_mic_clr <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mic_cac <- grrr(coda_transform(Y_mic, "cac"), X_mic,
                            family = gaussian(), ic = "prediction", ncores = 8L)
t_mic_cac <- proc.time()[3] - t0

set.seed(2026)
folds_m <- sample(rep(1:5, length.out = n_m))
cv_js <- list(coda = numeric(5), coda_sp = numeric(5), off = numeric(5),
              clr = numeric(5), cac = numeric(5), null = numeric(5))
cv_bc <- list(coda = numeric(5), coda_sp = numeric(5), off = numeric(5),
              clr = numeric(5), cac = numeric(5), null = numeric(5))

panel <- integer(5L)
for (fl in 1:5) {
  te <- which(folds_m == fl); tr <- setdiff(seq_len(n_m), te)
  sd_x <- apply(X_mic[tr, , drop = FALSE], 2L, sd)
  act <- is.finite(sd_x) & sd_x > 1e-10
  Xtr <- X_mic[tr, act, drop = FALSE]; Xte <- X_mic[te, act, drop = FALSE]
  # Define each target panel on training samples alone. Every competitor
  # predicts the same restricted composition on the held-out samples.
  select <- colSums(Y_mic_all[tr, , drop = FALSE] > 0) >= 5L
  Y_train <- Y_mic_all[tr, select, drop = FALSE]
  Y_test <- Y_mic_all[te, select, drop = FALSE]
  stopifnot(all(rowSums(Y_train) > 0), all(rowSums(Y_test) > 0))
  P_train <- Y_train / rowSums(Y_train)
  P_te <- Y_test / rowSums(Y_test)
  off_train <- matrix(log(rowSums(Y_train) / median(rowSums(Y_train))),
                      length(tr), ncol(Y_train))
  panel[fl] <- ncol(Y_train)

  p_null <- matrix(rep(colMeans(P_train), each = length(te)), length(te), ncol(Y_train))
  cv_js$null[fl] <- js_div(P_te, p_null); cv_bc$null[fl] <- bc_dist(P_te, p_null)

  f1 <- grrr(Y_train, Xtr, family = grda_nb(),
                     column_intercept = TRUE, row_intercept = TRUE,
                     dispersion_mode = "column", ic = "prediction",
                     max_rank = 5L, ncores = 8L)
  p1 <- fitted_compositions(f1, newdata = Xte)
  cv_js$coda[fl] <- js_div(P_te, p1); cv_bc$coda[fl] <- bc_dist(P_te, p1)

  f1s <- grrr(Y_train, Xtr, family = grda_nb(),
                      column_intercept = TRUE, row_intercept = TRUE,
                      dispersion_mode = "column", sparse = "responses",
                      ic = "prediction", max_rank = 5L, ncores = 8L)
  p1s <- fitted_compositions(f1s, newdata = Xte)
  cv_js$coda_sp[fl] <- js_div(P_te, p1s); cv_bc$coda_sp[fl] <- bc_dist(P_te, p1s)

  f2 <- grrr(Y_train, Xtr, family = grda_nb(), offset = off_train,
                     column_intercept = TRUE, row_intercept = FALSE,
                     dispersion_mode = "column", ic = "prediction",
                     max_rank = 5L, ncores = 8L)
  p2 <- fitted_compositions(f2, newdata = Xte)
  cv_js$off[fl] <- js_div(P_te, p2); cv_bc$off[fl] <- bc_dist(P_te, p2)

  f3 <- grrr(coda_transform(Y_train, "clr", 0.5), Xtr,
                     family = gaussian(), ic = "prediction", ncores = 8L)
  p3 <- softmax_rows(predict(f3, newdata = Xte))
  cv_js$clr[fl] <- js_div(P_te, p3); cv_bc$clr[fl] <- bc_dist(P_te, p3)

  f4 <- grrr(coda_transform(Y_train, "cac"), Xtr,
                     family = gaussian(), ic = "prediction", ncores = 8L)
  a_m <- mean(asin(sqrt(P_train)))
  p4 <- sin(pmin(pmax(predict(f4, newdata = Xte) + a_m, 0), pi / 2))^2
  p4 <- sweep(p4, 1L, pmax(rowSums(p4), 1e-12), "/")
  cv_js$cac[fl] <- js_div(P_te, p4); cv_bc$cac[fl] <- bc_dist(P_te, p4)
}

folds_out <- do.call(rbind, lapply(names(cv_js), function(method) {
  data.frame(fold = 1:5, method = method, held_out = as.integer(table(folds_m)),
             n_taxa = panel, jsd = cv_js[[method]], bray_curtis = cv_bc[[method]])
}))
write.csv(folds_out, file.path(res_dir, "coda_arctic_folds.csv"), row.names = FALSE)

mic_coda_df <- data.frame(
  method = c("NB2 Compositional GRDA (row+col)", "Sparse-OTU NB2 Compositional",
             "NB2 Fixed-Offset GRDA", "CLR-RDA (delta = 0.5)",
             "CAC-RDA (Zhang 2024)", "Null mean composition"),
  k_full = c(fit_mic_coda$k, fit_mic_coda_sp$k, fit_mic_off$k,
             fit_mic_clr$k, fit_mic_cac$k, 0L),
  nnz_otus = c(p_m, sum(rowSums(fit_mic_coda_sp$V != 0) > 0), p_m, p_m, p_m, 0L),
  fit_time_s = c(t_mic_coda, t_mic_coda_sp, t_mic_off, t_mic_clr, t_mic_cac, 0),
  cv_jsd = c(mean(cv_js$coda), mean(cv_js$coda_sp), mean(cv_js$off),
             mean(cv_js$clr), mean(cv_js$cac), mean(cv_js$null)),
  cv_bray_curtis = c(mean(cv_bc$coda), mean(cv_bc$coda_sp), mean(cv_bc$off),
                     mean(cv_bc$clr), mean(cv_bc$cac), mean(cv_bc$null)),
  stringsAsFactors = FALSE
)
print(mic_coda_df, digits = 4, row.names = FALSE)
write.csv(mic_coda_df, file.path(res_dir, "coda_arctic_microbiome.csv"), row.names = FALSE)

# ==============================================================================
# 5C. Continuous Closed Composition: compositions::ArcticLake (39 x 3)
# ==============================================================================
cat("\n=== 5C: Continuous Closed Composition (ArcticLake 39 x 3) ===\n")
data(ArcticLake, package = "compositions")
Y_lake <- as.matrix(ArcticLake[, c("sand", "silt", "clay")])
Y_lake <- Y_lake / rowSums(Y_lake)
X_lake <- cbind(log_depth = log(ArcticLake[, "depth"]), depth = ArcticLake[, "depth"])

fit_lake_gam <- grrr(Y_lake, X_lake, family = Gamma("log"),
                             column_intercept = TRUE, row_intercept = TRUE,
                             ic = "prediction", ncores = 2L)
Y_lake_ilr <- coda_transform(Y_lake, "ilr")
H_lake <- attr(Y_lake_ilr, "ilr_basis")
fit_lake_ilr <- grrr(Y_lake_ilr, X_lake, family = gaussian(),
                             ic = "prediction", ncores = 2L)
P_gam <- fitted_compositions(fit_lake_gam)
P_ilr <- softmax_rows(predict(fit_lake_ilr) %*% t(H_lake))
lake_df <- data.frame(
  method = c("Gamma-log Compositional GRDA (row+col)", "ILR-RDA (Gaussian)"),
  k_selected = c(fit_lake_gam$k, fit_lake_ilr$k),
  simplex_r2 = c(cor(c(Y_lake), c(P_gam))^2, cor(c(Y_lake), c(P_ilr))^2),
  jsd = c(js_div(Y_lake, P_gam), js_div(Y_lake, P_ilr)),
  bray_curtis = c(bc_dist(Y_lake, P_gam), bc_dist(Y_lake, P_ilr))
)
print(lake_df, digits = 4, row.names = FALSE)
write.csv(lake_df, file.path(res_dir, "coda_arctic_lake.csv"), row.names = FALSE)

# ==============================================================================
# 5D. High-Dimensional Discriminant Analysis:
#     (i) SRBCT (63 x 2,308 genes, 4 tumour classes, 5-fold stratified CV)
#     (ii) TCGA breast cancer mRNA (150 train / 70 test, 200 genes, 3 subtypes)
# ==============================================================================
cat("\n=== 5D(i): High-Dimensional 4-Class Discriminant Analysis (SRBCT 63 x 2308) ===\n")
data(srbct, package = "mixOmics")
X_sr <- as.matrix(srbct$gene)
g_sr <- as.factor(srbct$class)
n_sr <- nrow(X_sr); q_sr <- ncol(X_sr); lvls_sr <- levels(g_sr)

t0 <- proc.time()[3]
fit_sr_lda <- grda_lda(X_sr, g_sr, sparse = FALSE, ridge_c = 1.0, ncores = 8L)
t_sr_lda <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_sr_mult <- grda_multinom(X_sr, g_sr, sparse = FALSE, ridge_c = 1.0, ncores = 8L)
t_sr_mult <- proc.time()[3] - t0

t0 <- proc.time()[3]
set.seed(2026)
fit_sr_glmnet <- suppressWarnings(glmnet::cv.glmnet(X_sr, g_sr, family = "multinomial", nfolds = 5L))
t_sr_glmnet <- proc.time()[3] - t0
glm_coefs <- coef(fit_sr_glmnet, s = "lambda.min")
nnz_glmnet <- length(unique(unlist(lapply(glm_coefs, function(m) which(as.numeric(m[-1, 1]) != 0)))))

t0 <- proc.time()[3]
fit_sr_spls <- mixOmics::splsda(X_sr, g_sr, ncomp = 3L, keepX = c(20L, 20L, 20L))
t_sr_spls <- proc.time()[3] - t0
nnz_spls <- sum(rowSums(fit_sr_spls$loadings$X != 0) > 0)

t0 <- proc.time()[3]
pc_full <- prcomp(X_sr, center = TRUE, scale. = TRUE, rank. = 10L)
f_pca_full <- MASS::lda(pc_full$x, g_sr)
t_sr_pca <- proc.time()[3] - t0

set.seed(2026)
folds_sr <- integer(n_sr)
for (cl in lvls_sr) {
  idx <- which(g_sr == cl)
  folds_sr[idx] <- sample(rep(1:5, length.out = length(idx)))
}

acc_v <- list(lda = numeric(5), mult = numeric(5), glmnet = numeric(5),
              splsda = numeric(5), pca_lda = numeric(5))
ll_v <- list(lda = numeric(5), mult = numeric(5), glmnet = numeric(5), pca_lda = numeric(5))
k_v <- list(lda = numeric(5), mult = numeric(5))

for (fl in 1:5) {
  te <- which(folds_sr == fl); tr <- setdiff(seq_len(n_sr), te)
  Xtr <- X_sr[tr, , drop = FALSE]; Xte <- X_sr[te, , drop = FALSE]
  gtr <- g_sr[tr]; gte <- g_sr[te]

  fl_lda <- grda_lda(Xtr, gtr, sparse = FALSE, ridge_c = 1.0, ncores = 8L)
  pl <- predict(fl_lda, newdata = Xte, type = "posterior")
  acc_v$lda[fl] <- mean(predict(fl_lda, newdata = Xte, type = "class") == gte)
  ll_v$lda[fl] <- mc_logloss(gte, pl); k_v$lda[fl] <- fl_lda$k

  fm <- grda_multinom(Xtr, gtr, sparse = FALSE, ridge_c = 1.0, ncores = 8L)
  pm <- predict(fm, newdata = Xte, type = "posterior")
  acc_v$mult[fl] <- mean(predict(fm, newdata = Xte, type = "class") == gte)
  ll_v$mult[fl] <- mc_logloss(gte, pm); k_v$mult[fl] <- fm$k

  set.seed(100 + fl)
  fg <- suppressWarnings(glmnet::cv.glmnet(Xtr, gtr, family = "multinomial", nfolds = 5L))
  pg <- drop(predict(fg, newx = Xte, s = "lambda.min", type = "response"))
  if (!is.matrix(pg)) pg <- matrix(pg, nrow = length(te), dimnames = list(NULL, lvls_sr))
  cl_g <- factor(colnames(pg)[max.col(pg)], levels = lvls_sr)
  acc_v$glmnet[fl] <- mean(cl_g == gte); ll_v$glmnet[fl] <- mc_logloss(gte, pg)

  fs <- mixOmics::splsda(Xtr, gtr, ncomp = 3L, keepX = c(20L, 20L, 20L))
  ps <- predict(fs, newdata = Xte, dist = "mahalanobis.dist")$class$mahalanobis.dist[, 3L]
  acc_v$splsda[fl] <- mean(ps == as.character(gte))

  pc <- prcomp(Xtr, center = TRUE, scale. = TRUE, rank. = 10L)
  f_pl <- MASS::lda(pc$x, gtr)
  p_pl <- predict(f_pl, predict(pc, newdata = Xte)[, 1:10, drop = FALSE])
  acc_v$pca_lda[fl] <- mean(p_pl$class == gte)
  ll_v$pca_lda[fl] <- mc_logloss(gte, p_pl$posterior)
}

srbct_df <- data.frame(
  dataset = "SRBCT (63x2308, 4 classes)",
  method = c("grda_lda (SVD-ridge, auto k)", "grda_multinom (SVD-ridge, auto k)",
             "glmnet multinomial (5-fold CV)", "mixOmics::splsda (fixed k=3)",
             "PCA-10 + MASS::lda"),
  k_full = c(fit_sr_lda$k, fit_sr_mult$k, NA_integer_, 3L, 3L),
  cv_k_mean = c(mean(k_v$lda), mean(k_v$mult), NA_real_, 3.0, 3.0),
  active_genes = c(q_sr, q_sr, nnz_glmnet, nnz_spls, q_sr),
  cv_acc_pct = 100 * c(mean(acc_v$lda), mean(acc_v$mult), mean(acc_v$glmnet),
                       mean(acc_v$splsda), mean(acc_v$pca_lda)),
  cv_logloss = c(mean(ll_v$lda), mean(ll_v$mult), mean(ll_v$glmnet),
                 NA_real_, mean(ll_v$pca_lda)),
  fit_time_s = c(t_sr_lda, t_sr_mult, t_sr_glmnet, t_sr_spls, t_sr_pca),
  stringsAsFactors = FALSE
)
print(srbct_df, digits = 4, row.names = FALSE)
write.csv(srbct_df, file.path(res_dir, "discriminant_srbct.csv"), row.names = FALSE)

cat("\n=== 5D(ii): TCGA Breast Cancer Subtype Classification (150 train / 70 test, q = 200 mRNAs) ===\n")
data(breast.TCGA, package = "mixOmics")
Xtr_b <- as.matrix(breast.TCGA$data.train$mrna)
stopifnot(nrow(Xtr_b) == 150L, ncol(Xtr_b) == 200L)
Xte_b <- as.matrix(breast.TCGA$data.test$mrna)
gtr_b <- as.factor(breast.TCGA$data.train$subtype)
gte_b <- as.factor(breast.TCGA$data.test$subtype)

t0 <- proc.time()[3]
fb_lda <- grda_lda(Xtr_b, gtr_b, sparse = FALSE, ridge_c = 1.0, ncores = 8L)
tb_lda <- proc.time()[3] - t0

t0 <- proc.time()[3]
fb_mult_sp <- grda_multinom(Xtr_b, gtr_b, sparse = "predictors", ridge_c = 0.5, ncores = 8L)
tb_mult_sp <- proc.time()[3] - t0

t0 <- proc.time()[3]
fb_lda_sp <- grda_lda(Xtr_b, gtr_b, sparse = "predictors", ridge_c = 0.1, ncores = 8L)
tb_lda_sp <- proc.time()[3] - t0

t0 <- proc.time()[3]
set.seed(2026)
fb_glm <- glmnet::cv.glmnet(Xtr_b, gtr_b, family = "multinomial", nfolds = 5L)
tb_glm <- proc.time()[3] - t0
pg_b <- drop(predict(fb_glm, newx = Xte_b, s = "lambda.min", type = "response"))
gc_b <- coef(fb_glm, s = "lambda.min")
nnz_gb <- length(unique(unlist(lapply(gc_b, function(m) which(as.numeric(m[-1, 1]) != 0)))))

t0 <- proc.time()[3]
fb_spls <- mixOmics::splsda(Xtr_b, gtr_b, ncomp = 2L, keepX = c(20L, 20L))
tb_spls <- proc.time()[3] - t0
ps_b <- predict(fb_spls, newdata = Xte_b, dist = "mahalanobis.dist")$class$mahalanobis.dist[, 2L]

t0 <- proc.time()[3]
pcb <- prcomp(Xtr_b, center = TRUE, scale. = TRUE, rank. = 15L)
fb_pca <- MASS::lda(pcb$x, gtr_b)
tb_pca <- proc.time()[3] - t0
pp_b <- predict(fb_pca, predict(pcb, newdata = Xte_b)[, 1:15])

tcga_da_df <- data.frame(
  dataset = "breast.TCGA mRNA (150/70x200)",
  method = c("grda_lda (SVD-ridge, auto k)", "grda_multinom (sparse L0 panel)",
             "grda_lda (sparse L0 panel)", "glmnet multinomial (5-fold CV)",
             "mixOmics::splsda (fixed k=2)", "PCA-15 + MASS::lda"),
  k_selected = c(fb_lda$k, fb_mult_sp$k, fb_lda_sp$k, NA_integer_, 2L, 2L),
  active_genes = c(ncol(Xtr_b), sum(rowSums(fb_mult_sp$C != 0) > 0),
                   sum(rowSums(fb_lda_sp$C != 0) > 0), nnz_gb,
                   sum(rowSums(fb_spls$loadings$X != 0) > 0), ncol(Xtr_b)),
  test_acc_pct = 100 * c(
    mean(predict(fb_lda, Xte_b, type = "class") == gte_b),
    mean(predict(fb_mult_sp, Xte_b, type = "class") == gte_b),
    mean(predict(fb_lda_sp, Xte_b, type = "class") == gte_b),
    mean(factor(colnames(pg_b)[max.col(pg_b)], levels = levels(gte_b)) == gte_b),
    mean(ps_b == as.character(gte_b)),
    mean(pp_b$class == gte_b)
  ),
  test_logloss = c(
    mc_logloss(gte_b, predict(fb_lda, Xte_b, type = "posterior")),
    mc_logloss(gte_b, predict(fb_mult_sp, Xte_b, type = "posterior")),
    mc_logloss(gte_b, predict(fb_lda_sp, Xte_b, type = "posterior")),
    mc_logloss(gte_b, pg_b),
    NA_real_,
    mc_logloss(gte_b, pp_b$posterior)
  ),
  fit_time_s = c(tb_lda, tb_mult_sp, tb_lda_sp, tb_glm, tb_spls, tb_pca),
  stringsAsFactors = FALSE
)
print(tcga_da_df, digits = 4, row.names = FALSE)
write.csv(tcga_da_df, file.path(res_dir, "discriminant_tcga.csv"), row.names = FALSE)

# ==============================================================================
# Publication Figures (clean, spacious, zero overlapping text!)
# ==============================================================================
cat("\n=== Generating publication figures ===\n")

make_coda_fig <- function(file_path, is_pdf = FALSE) {
  if (is_pdf) {
    pdf(file_path, width = 11.6, height = 4.6, useDingbats = FALSE)
  } else {
    png(file_path, width = 2320, height = 920, res = 200)
  }
  layout(matrix(c(1, 2), nrow = 1L), widths = c(1.08, 1.0))

  # Panel A: Held-out Compositional Bray-Curtis Error (Simulation, 10 reps)
  s_sub <- sim_sum[is.finite(sim_sum$test_bc), ]
  s_ord <- s_sub[rev(seq_len(nrow(s_sub))), ]
  par(mar = c(4.4, 11.4, 3.0, 1.8), mgp = c(2.4, 0.65, 0), cex.axis = 0.84, cex.lab = 0.90)
  cols_a <- ifelse(grepl("NB2 Compositional", s_ord$method), "#00798C",
                   ifelse(grepl("NB2 Fixed|Poisson", s_ord$method), "#4A90A4", "#9AA5B1"))
  xmax_a <- max(s_ord$test_bc) * 1.95
  bp1 <- barplot(s_ord$test_bc, horiz = TRUE, names.arg = s_ord$method, las = 1,
                 xlim = c(0, xmax_a), col = cols_a, border = NA,
                 xlab = "Held-Out Bray-Curtis Error (lower = better)",
                 main = "A. Compositional Simulation (10 reps)",
                 cex.main = 0.98)
  lbl1 <- sprintf("%.3f (%.0f%% k=2, JSD %.4f)", s_ord$test_bc, s_ord$exact_k_pct, s_ord$test_jsd)
  text(s_ord$test_bc + xmax_a * 0.015, bp1, labels = lbl1, adj = 0, cex = 0.74,
       font = ifelse(grepl("NB2 Compositional", s_ord$method), 2, 1),
       col = ifelse(grepl("NB2 Compositional", s_ord$method), "#004E5C", "#243B53"))

  # Panel B: Arctic Soil 16S 5-fold CV Compositional JSD (lower = better)
  par(mar = c(4.4, 12.0, 3.0, 1.8), mgp = c(2.4, 0.65, 0), cex.axis = 0.84, cex.lab = 0.90)
  m_ord <- mic_coda_df[rev(seq_len(nrow(mic_coda_df))), ]
  cols_b <- ifelse(grepl("NB2 Compositional", m_ord$method), "#00798C",
                   ifelse(grepl("Fixed-Offset", m_ord$method), "#4A90A4", "#9AA5B1"))
  xmax_b <- max(m_ord$cv_jsd) * 1.65
  bp2 <- barplot(m_ord$cv_jsd, horiz = TRUE, names.arg = m_ord$method, las = 1,
                 xlim = c(0, xmax_b), col = cols_b, border = NA,
                 xlab = "5-Fold CV Jensen-Shannon Div. (lower = better)",
                 main = "B. Arctic soil 16S (training-fold filter)",
                 cex.main = 0.98)
  lbl2 <- sprintf("%.4f (BC=%.3f)", m_ord$cv_jsd, m_ord$cv_bray_curtis)
  text(m_ord$cv_jsd + xmax_b * 0.015, bp2, labels = lbl2, adj = 0, cex = 0.74,
       font = ifelse(grepl("NB2 Compositional", m_ord$method), 2, 1),
       col = ifelse(grepl("NB2 Compositional", m_ord$method), "#004E5C", "#243B53"))
  dev.off()
}
make_coda_fig(file.path(fig_pkg_dir, "fig5_coda_grda_benchmark.png"), is_pdf = FALSE)
make_coda_fig(file.path(fig_vig_dir, "fig5_coda_grda_benchmark.png"), is_pdf = FALSE)
make_coda_fig(file.path(fig_pap_dir, "fig5_coda_grda_benchmark.pdf"), is_pdf = TRUE)

# Arctic soil sites and fitted environmental directions
p_tri <- ordplot(
  fit_mic_coda, X = X_mic[, c("pH", "SOM", "Phosp")],
  groups = microbialdata$X$Region,
  top_predictors = 3L, top_responses = 0L,
  ellipses = TRUE,
  title = "Environmental gradients in the Arctic soil microbiome",
  subtitle = sprintf("Negative binomial with row effects, %d axes and %d taxa (%.1f%% zeros)", fit_mic_coda$k, ncol(Y_mic), 100 * mean(Y_mic == 0))
)
ggsave(file.path(fig_pkg_dir, "ordplot_arctic_coda.png"), p_tri, width = 7.4, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path(fig_vig_dir, "ordplot_arctic_coda.png"), p_tri, width = 7.4, height = 5.4, dpi = 300, bg = "white")

# SRBCT Reduced-Rank Multinomial Logistic DA & Ridge-LDA discriminant biplot
p_sr <- ordplot(
  fit_sr_mult, X = X_sr, top_predictors = 0L, ellipses = TRUE,
  title = "Four classes in the paediatric tumour panel",
  subtitle = sprintf("Training scores for 63 profiles and %d axes. Mean five-fold accuracy %.1f%%",
                     fit_sr_mult$k, srbct_df$cv_acc_pct[2])
)
ggsave(file.path(fig_pkg_dir, "ordplot_srbct_multinom.png"), p_sr, width = 7.4, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path(fig_vig_dir, "ordplot_srbct_multinom.png"), p_sr, width = 7.4, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path(fig_pap_dir, "fig6_ordplot_srbct_multinom.pdf"), p_sr, width = 6.8, height = 5.0, bg = "white")

cat("=== Benchmark 5 complete! ===\n")
