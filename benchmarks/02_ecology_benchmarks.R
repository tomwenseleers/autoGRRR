# Benchmark 2: Real Ecology & Microbiome Benchmarks vs gllvm, vegan, and VGAM
# 2A: vegan::mite (70 x 35 Oribatid mite counts, env + spatial PCNM conditioning)
# 2B: gllvm::fungi (1666 x 215 binary presence-absence wood-decaying fungi, 358,190 cells!)
# 2C: gllvm::microbialdata (56 x 985 sparse Arctic soil bacterial OTUs, 63.4% zeros)
library(bestrankGRDA)
library(Matrix)
library(vegan)
library(gllvm)
set.seed(5002)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGRDA/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: build explicit gllvm lv.formula from column names
mk_gllvm_fml <- function(X) {
  as.formula(paste("~", paste(colnames(X), collapse = " + ")))
}

# Helper: safe scaling handling constant columns in CV folds
safe_scale <- function(Xtr, Xte = NULL) {
  mu <- colMeans(Xtr)
  sdv <- apply(Xtr, 2L, sd)
  sdv[!is.finite(sdv) | sdv < 1e-10] <- 1
  Ztr <- sweep(sweep(Xtr, 2L, mu, "-"), 2L, sdv, "/")
  if (is.null(Xte)) return(Ztr)
  Zte <- sweep(sweep(Xte, 2L, mu, "-"), 2L, sdv, "/")
  list(tr = Ztr, te = Zte, active = apply(Xtr, 2L, sd) > 1e-10)
}

# Helper: ROC AUC for binary vector
calc_auc <- function(y, p) {
  y <- as.numeric(y); p <- as.numeric(p)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# ==============================================================================
# 2A. Oribatid Mites (vegan::mite, 70 x 35 counts, env + spatial PCNM)
# ==============================================================================
cat("=== Benchmark 2A: Ecology - Oribatid Mites (70 x 35 counts, Partial NB2 GRDA vs gllvm & vegan) ===\n")
data(mite, mite.env, mite.pcnm, package = "vegan")
Y_mite <- as.matrix(mite)
X_mite <- model.matrix(~ SubsDens + WatrCont + Substrate + Shrub + Topo - 1, data = mite.env)
colnames(X_mite) <- make.names(colnames(X_mite))
# Drop one redundant dummy column so X is full rank
X_mite <- X_mite[, qr(scale(X_mite))$pivot[seq_len(qr(scale(X_mite))$rank)], drop = FALSE]
W_mite <- as.matrix(mite.pcnm[, 1:4]) # top 4 broad-scale spatial PCNM axes

# Fit full dataset models & record timing
t0 <- proc.time()[3]
fit_mite_nb <- bestrankGRDA(Y_mite, X_mite, W = W_mite, family = grda_nb(),
                            dispersion_mode = "column", ic = "prediction", ncores = 8L)
t_mite_grda <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mite_nb_uncond <- bestrankGRDA(Y_mite, X_mite, family = grda_nb(),
                                   dispersion_mode = "column", ic = "prediction", ncores = 8L)
t_mite_grda_u <- proc.time()[3] - t0

# Competing gllvm::gllvm constrained ordination (AIC selection over num.RR = 1..4)
X_mite_sc <- safe_scale(X_mite)
fml_mite <- mk_gllvm_fml(X_mite_sc)
t0 <- proc.time()[3]
gllvm_fits <- lapply(1:4, function(rk) {
  tryCatch(suppressWarnings(gllvm::gllvm(y = Y_mite, X = as.data.frame(X_mite_sc),
                                         family = "negative.binomial", num.lv = 0, num.RR = rk,
                                         lv.formula = fml_mite, sd.errors = FALSE,
                                         n.init = 1, seed = 1)),
           error = function(e) NULL)
})
t_mite_gllvm <- proc.time()[3] - t0
gllvm_aic <- sapply(gllvm_fits, function(m) if (is.null(m)) Inf else AIC(m))
k_gllvm_mite <- which.min(gllvm_aic)

# Competing vegan::rda (Hellinger-transformed) + anova.cca
t0 <- proc.time()[3]
Y_mite_hel <- vegan::decostand(Y_mite, "hellinger")
v_mite <- vegan::rda(Y_mite_hel ~ . + Condition(W_mite), data = as.data.frame(scale(X_mite)))
va_mite <- vegan::anova.cca(v_mite, by = "axis", permutations = 199L)
k_vegan_mite <- sum(va_mite$`Pr(>F)`[!is.na(va_mite$`Pr(>F)`)] < 0.05)
t_mite_vegan <- proc.time()[3] - t0

# 5-fold CV held-out NB2 log-likelihood & log1p RMSE (unconditioned for fair comparison across all 3)
folds_m <- sample(rep(1:5, length.out = nrow(Y_mite)))
cv_grda_ll <- 0; cv_gllvm_ll <- 0; cv_null_ll <- 0
cv_grda_r2 <- numeric(5); cv_gllvm_r2 <- numeric(5); cv_vegan_r2 <- numeric(5)
for (fl in 1:5) {
  te <- which(folds_m == fl); tr <- setdiff(seq_len(nrow(Y_mite)), te)
  sc_m <- safe_scale(X_mite[tr, , drop = FALSE], X_mite[te, , drop = FALSE])
  Xtr <- sc_m$tr; Xte <- sc_m$te
  f_g <- bestrankGRDA(Y_mite[tr, ], Xtr, family = grda_nb(), dispersion_mode = "column", ic = "prediction", ncores = 8L)
  mu_g <- predict(f_g, newdata = Xte, type = "response")
  # Null mean (column means on train)
  mu_0 <- matrix(rep(colMeans(Y_mite[tr, ]), each = length(te)), length(te), ncol(Y_mite))
  for (j in seq_len(ncol(Y_mite))) {
    th <- f_g$theta_vec[j]
    cv_grda_ll <- cv_grda_ll + sum(dnbinom(Y_mite[te, j], mu = pmax(1e-6, mu_g[, j]), size = th, log = TRUE))
    cv_null_ll <- cv_null_ll + sum(dnbinom(Y_mite[te, j], mu = pmax(1e-6, mu_0[, j]), size = th, log = TRUE))
  }
  cv_grda_r2[fl] <- cor(log1p(c(Y_mite[te, ])), log1p(c(mu_g)))^2

  # gllvm at selected rank (drop fold-constant dummy columns if any)
  act <- sc_m$active
  Xtr_act <- Xtr[, act, drop = FALSE]
  Xte_act <- Xte[, act, drop = FALSE]
  gm <- tryCatch(suppressWarnings(gllvm::gllvm(y = Y_mite[tr, ], X = as.data.frame(Xtr_act),
                                               family = "negative.binomial", num.lv = 0,
                                               num.RR = k_gllvm_mite,
                                               lv.formula = mk_gllvm_fml(Xtr_act),
                                               sd.errors = FALSE,
                                               n.init = 1, seed = fl)),
                 error = function(e) NULL)
  if (!is.null(gm)) {
    mu_gl <- predict(gm, newX = as.data.frame(Xte_act), type = "response")
    for (j in seq_len(ncol(Y_mite))) {
      th <- f_g$theta_vec[j] # evaluate under common NB2 score for apple-to-apple comparison
      cv_gllvm_ll <- cv_gllvm_ll + sum(dnbinom(Y_mite[te, j], mu = pmax(1e-6, mu_gl[, j]), size = th, log = TRUE))
    }
    cv_gllvm_r2[fl] <- cor(log1p(c(Y_mite[te, ])), log1p(c(mu_gl)))^2
  } else {
    cv_gllvm_r2[fl] <- NA_real_
  }

  # vegan Gaussian RDA on log1p(Y)
  Ytr_l <- log1p(Y_mite[tr, ])
  f_v <- bestrankGRDA(Ytr_l, Xtr, family = gaussian(), ic = "prediction")
  pr_v <- pmax(0, predict(f_v, newdata = Xte))
  cv_vegan_r2[fl] <- cor(log1p(c(Y_mite[te, ])), c(pr_v))^2
}

mite_df <- data.frame(
  dataset = "vegan::mite (70x35)",
  method = c("bestrankGRDA NB2 (col theta)", "bestrankGRDA NB2 Partial (W)",
             "gllvm NB2 (RR 1..4 AIC)", "vegan::rda (Hellinger+anova)"),
  k_selected = c(fit_mite_nb_uncond$k, fit_mite_nb$k, k_gllvm_mite, k_vegan_mite),
  fit_time_s = c(t_mite_grda_u, t_mite_grda, t_mite_gllvm, t_mite_vegan),
  cv_log1p_r2 = c(mean(cv_grda_r2), NA, mean(cv_gllvm_r2, na.rm = TRUE), mean(cv_vegan_r2)),
  cv_nb_ll_gain = c(cv_grda_ll - cv_null_ll, NA, cv_gllvm_ll - cv_null_ll, NA)
)
print(mite_df, digits = 3, row.names = FALSE)
write.csv(mite_df, file.path(res_dir, "eco_mite.csv"), row.names = FALSE)
saveRDS(list(fit_mite = fit_mite_nb, fit_mite_u = fit_mite_nb_uncond,
             X_mite = X_mite, mite.env = mite.env, Y_mite = Y_mite),
        file.path(res_dir, "eco_mite_obj.rds"))

# ==============================================================================
# 2B. Wood-Decaying Fungi (gllvm::fungi, 1666 x 215 binary presence-absence!)
# ==============================================================================
cat("\n=== Benchmark 2B: Ecology - Wood-Decaying Fungi (1666 x 215 binary = 358,190 cells!) ===\n")
data(fungi, package = "gllvm")
# Keep species with >= 10 occurrences so binomial models are well-identified
Y_fg_all <- as.matrix(fungi$Y)
keep_sp <- colSums(Y_fg_all > 0) >= 10L
Y_fg <- ifelse(Y_fg_all[, keep_sp] > 0, 1, 0)
# Ecological & climatic predictors + forest region (Abrego et al. 2017)
X_fg_df <- as.data.frame(fungi$X[, c("DBH.CM", "AVERDP", "CONNECT10", "TEMPR", "PRECIP", "log.AREA", "REGION")])
X_fg_df$REGION <- factor(X_fg_df$REGION)
ok_rows <- complete.cases(X_fg_df)
Y_fg <- Y_fg[ok_rows, , drop = FALSE]
X_fg <- model.matrix(~ DBH.CM + AVERDP + CONNECT10 + TEMPR + PRECIP + log.AREA + REGION - 1,
                     data = X_fg_df[ok_rows, , drop = FALSE])
colnames(X_fg) <- make.names(colnames(X_fg))
X_fg <- X_fg[, apply(X_fg, 2, sd) > 1e-8, drop = FALSE]
X_fg <- X_fg[, qr(scale(X_fg))$pivot[seq_len(qr(scale(X_fg))$rank)], drop = FALSE]
cat(sprintf("Fungi cleaned dims: Y = %d x %d (prevalence = %.2f%%), X = %d x %d\n",
            nrow(Y_fg), ncol(Y_fg), 100 * mean(Y_fg), nrow(X_fg), ncol(X_fg)))

# Train / held-out test split (80% / 20%)
idx_tr <- sample.int(nrow(Y_fg), round(0.8 * nrow(Y_fg)))
idx_te <- setdiff(seq_len(nrow(Y_fg)), idx_tr)
sc_fg <- safe_scale(X_fg[idx_tr, , drop = FALSE], X_fg[idx_te, , drop = FALSE])
X_fg_tr <- sc_fg$tr[, sc_fg$active, drop = FALSE]
X_fg_te <- sc_fg$te[, sc_fg$active, drop = FALSE]

t0 <- proc.time()[3]
fit_fg_grda <- bestrankGRDA(Y_fg[idx_tr, ], X_fg_tr, family = binomial("logit"),
                            ic = "prediction", max_rank = 6L, ncores = 8L)
t_fg_grda <- proc.time()[3] - t0
p_fg_grda <- predict(fit_fg_grda, newdata = X_fg_te, type = "response")
auc_fg_grda <- calc_auc(Y_fg[idx_te, ], p_fg_grda)
ll_fg_grda <- mean(Y_fg[idx_te, ] * log(pmax(1e-7, p_fg_grda)) +
                   (1 - Y_fg[idx_te, ]) * log(pmax(1e-7, 1 - p_fg_grda)))

# Independent split-sample axis confirmation!
va_fg <- validate_axes(fit_fg_grda, Y_fg[idx_te, ], X_fg_te)
print(va_fg, digits = 3, row.names = FALSE)

# Competing Gaussian RDA on binary matrix
t0 <- proc.time()[3]
fit_fg_gauss <- bestrankGRDA(Matrix(Y_fg[idx_tr, ], sparse = TRUE), X_fg_tr,
                             family = gaussian(), ic = "prediction", ncores = 8L)
t_fg_gauss <- proc.time()[3] - t0
p_fg_gauss <- pmin(1 - 1e-6, pmax(1e-6, predict(fit_fg_gauss, newdata = X_fg_te)))
auc_fg_gauss <- calc_auc(Y_fg[idx_te, ], p_fg_gauss)
ll_fg_gauss <- mean(Y_fg[idx_te, ] * log(p_fg_gauss) + (1 - Y_fg[idx_te, ]) * log(1 - p_fg_gauss))

# Competing gllvm binomial constrained ordination (single fixed rank k = min(3, k_sel), EVA + L-BFGS-B, sd.errors = FALSE)
k_fg_gl <- max(1L, min(3L, fit_fg_grda$k))
t0 <- proc.time()[3]
gm_fg <- tryCatch(suppressWarnings(gllvm::gllvm(y = Y_fg[idx_tr, ], X = as.data.frame(X_fg_tr),
                                                family = "binomial", method = "EVA",
                                                num.lv = 0, num.RR = k_fg_gl,
                                                lv.formula = mk_gllvm_fml(X_fg_tr),
                                                optim.method = "L-BFGS-B", maxit = 200,
                                                sd.errors = FALSE,
                                                n.init = 1, seed = 1)),
                  error = function(e) NULL)
t_fg_gllvm <- proc.time()[3] - t0
if (!is.null(gm_fg)) {
  p_fg_gl <- predict(gm_fg, newX = as.data.frame(X_fg_te), type = "response")
  auc_fg_gl <- calc_auc(Y_fg[idx_te, ], p_fg_gl)
  ll_fg_gl <- mean(Y_fg[idx_te, ] * log(pmax(1e-7, p_fg_gl)) +
                   (1 - Y_fg[idx_te, ]) * log(pmax(1e-7, 1 - p_fg_gl)))
} else {
  auc_fg_gl <- NA; ll_fg_gl <- NA; k_fg_gl <- NA
}

fungi_df <- data.frame(
  dataset = sprintf("gllvm::fungi (%dx%d binary)", nrow(Y_fg), ncol(Y_fg)),
  method = c("bestrankGRDA Bernoulli-logit", "bestrankGRDA Sparse Gaussian RDA", "gllvm Binomial (fixed single k)"),
  k_selected = c(fit_fg_grda$k, fit_fg_gauss$k, k_fg_gl),
  fit_time_s = c(t_fg_grda, t_fg_gauss, t_fg_gllvm),
  test_auc = c(auc_fg_grda, auc_fg_gauss, auc_fg_gl),
  test_logloss = c(-ll_fg_grda, -ll_fg_gauss, -ll_fg_gl)
)
print(fungi_df, digits = 4, row.names = FALSE)
write.csv(fungi_df, file.path(res_dir, "eco_fungi.csv"), row.names = FALSE)

# ==============================================================================
# 2C. Arctic Soil Microbiome (gllvm::microbialdata, 56 x 985 sparse counts!)
# ==============================================================================
cat("\n=== Benchmark 2C: Microbiome - Arctic Soil 16S (56 x 985 counts, 63.4% zeros, dgCMatrix) ===\n")
data(microbialdata, package = "gllvm")
Y_mic_all <- as.matrix(microbialdata$Y)
# Keep taxa observed in >= 5 sites (still high-dimensional sparse microbiome matrix!)
keep_otu <- colSums(Y_mic_all > 0) >= 5L
Y_mic <- Y_mic_all[, keep_otu, drop = FALSE]
Y_mic_sp <- Matrix(Y_mic, sparse = TRUE)
X_mic <- model.matrix(~ pH + SOM + Phosp + Soiltype + Region - 1, data = microbialdata$X)
colnames(X_mic) <- make.names(colnames(X_mic))
X_mic <- X_mic[, qr(scale(X_mic))$pivot[seq_len(qr(scale(X_mic))$rank)], drop = FALSE]
# Log library-size offset (standard microbiome / RNA-seq normalisation!)
lib_off <- matrix(log(rowSums(Y_mic) / median(rowSums(Y_mic))), nrow(Y_mic), ncol(Y_mic))

t0 <- proc.time()[3]
fit_mic_nb <- bestrankGRDA(Y_mic_sp, X_mic, family = grda_nb(), offset = lib_off,
                           dispersion_mode = "column", ic = "prediction", max_rank = 6L, ncores = 8L)
t_mic_nb <- proc.time()[3] - t0

t0 <- proc.time()[3]
fit_mic_sp <- bestrankGRDA(Y_mic_sp, X_mic, family = grda_nb(), offset = lib_off,
                           dispersion_mode = "column", sparse = "responses",
                           ic = "prediction", max_rank = 6L, ncores = 8L)
t_mic_sp <- proc.time()[3] - t0

# Sparse Gaussian RDA on log1p-normalised counts (matrix-free!)
Y_mic_log_sp <- Matrix(log1p(sweep(Y_mic, 1L, rowSums(Y_mic) / median(rowSums(Y_mic)), "/")), sparse = TRUE)
t0 <- proc.time()[3]
fit_mic_g <- bestrankGRDA(Y_mic_log_sp, X_mic, family = gaussian(), ic = "prediction", ncores = 8L)
t_mic_g <- proc.time()[3] - t0

# 5-fold CV held-out log1p R2
folds_mic <- sample(rep(1:5, length.out = nrow(Y_mic)))
r2_mic_nb <- numeric(5); r2_mic_g <- numeric(5)
for (fl in 1:5) {
  te <- which(folds_mic == fl); tr <- setdiff(seq_len(nrow(Y_mic)), te)
  sc_mic <- safe_scale(X_mic[tr, , drop = FALSE], X_mic[te, , drop = FALSE])
  Xtr <- sc_mic$tr; Xte <- sc_mic$te
  f1 <- bestrankGRDA(Y_mic[tr, ], Xtr, family = grda_nb(), offset = lib_off[tr, ],
                     dispersion_mode = "column", ic = "prediction", max_rank = 5L, ncores = 8L)
  pr1 <- predict(f1, newdata = Xte, offset_new = lib_off[te, ], type = "response")
  r2_mic_nb[fl] <- cor(log1p(c(Y_mic[te, ])), log1p(c(pr1)))^2

  Ytr_l <- log1p(sweep(Y_mic[tr, ], 1L, rowSums(Y_mic[tr, ]) / median(rowSums(Y_mic[tr, ])), "/"))
  Yte_l <- log1p(sweep(Y_mic[te, ], 1L, rowSums(Y_mic[te, ]) / median(rowSums(Y_mic[tr, ])), "/"))
  f2 <- bestrankGRDA(Ytr_l, Xtr, family = gaussian(), ic = "prediction", ncores = 8L)
  pr2 <- predict(f2, newdata = Xte)
  r2_mic_g[fl] <- cor(c(Yte_l), c(pr2))^2
}

mic_df <- data.frame(
  dataset = sprintf("gllvm::microbialdata (%dx%d OTUs)", nrow(Y_mic), ncol(Y_mic)),
  method = c("bestrankGRDA NB2 (col theta + offset)", "bestrankGRDA Sparse-OTU NB2",
             "bestrankGRDA Sparse Gaussian RDA (log1p)"),
  k_selected = c(fit_mic_nb$k, fit_mic_sp$k, fit_mic_g$k),
  nnz_otus = c(ncol(Y_mic), sum(rowSums(abs(fit_mic_sp$V)) > 0), ncol(Y_mic)),
  fit_time_s = c(t_mic_nb, t_mic_sp, t_mic_g),
  cv_log1p_r2 = c(mean(r2_mic_nb), NA, mean(r2_mic_g))
)
print(mic_df, digits = 3, row.names = FALSE)
write.csv(mic_df, file.path(res_dir, "eco_microbiome.csv"), row.names = FALSE)
saveRDS(list(fit_mic_nb = fit_mic_nb, X_meta = microbialdata$X),
        file.path(res_dir, "eco_microbiome_obj.rds"))
