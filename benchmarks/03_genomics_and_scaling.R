# Benchmark 3: Multi-Omics Genomics (TCGA Breast Cancer miRNA -> mRNA, q > n;
# Rat Liver Toxicity 3,116 genes) + Matrix-Free Sparse & OpenMP Scaling
library(bestrankGRDA)
library(Matrix)
library(mixOmics)
library(pls)
set.seed(5003)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGRDA/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 3A. TCGA Breast Cancer Multi-Omics (mixOmics::breast.TCGA: 184 miRNAs -> 200 mRNAs, q > n!)
# ==============================================================================
cat("=== Benchmark 3A: Genomics - TCGA Breast Cancer Multi-Omics (n=150, q=184 miRNAs > n, p=200 mRNAs, n_test=70) ===\n")
data(breast.TCGA, package = "mixOmics")
X_tr <- as.matrix(breast.TCGA$data.train$mirna)
Y_tr <- as.matrix(breast.TCGA$data.train$mrna)
sub_tr <- breast.TCGA$data.train$subtype
X_te <- as.matrix(breast.TCGA$data.test$mirna)
Y_te <- as.matrix(breast.TCGA$data.test$mrna)
sub_te <- breast.TCGA$data.test$subtype

# Helper: 5-NN subtype classification accuracy in canonical score space (unsupervised wrt subtype!)
knn_acc <- function(F_tr, y_tr, F_te, y_te, k_nn = 5L) {
  if (ncol(F_tr) == 0L) return(NA_real_)
  pred <- sapply(seq_len(nrow(F_te)), function(i) {
    d <- rowSums(sweep(F_tr, 2L, F_te[i, ], "-")^2)
    nb <- y_tr[order(d)[seq_len(k_nn)]]
    names(sort(table(nb), decreasing = TRUE))[1L]
  })
  mean(pred == as.character(y_te))
}

# 1. Sparse bestrankGRDA (sparse = "predictors", automatic rank & miRNA selection!)
t0 <- proc.time()[3]
f_tcga_sp <- bestrankGRDA(Y_tr, X_tr, sparse = "predictors", ic = "prediction",
                          max_rank = 6L, ridge_c = 0.5, ncores = 8L)
t_sp <- proc.time()[3] - t0
pr_sp <- predict(f_tcga_sp, newdata = X_te)
r2_sp <- 1 - sum((Y_te - pr_sp)^2) / sum(sweep(Y_te, 2L, colMeans(Y_tr), "-")^2)
F_te_sp <- bestrankGRDA:::.compute_new_scores(f_tcga_sp, X_te)
acc_sp <- knn_acc(f_tcga_sp$F, sub_tr, F_te_sp, sub_te)

# 2. Bi-sparse bestrankGRDA (sparse = "both")
t0 <- proc.time()[3]
f_tcga_bi <- bestrankGRDA(Y_tr, X_tr, sparse = "both", ic = "prediction",
                          max_rank = 6L, ridge_c = 0.5, ncores = 8L)
t_bi <- proc.time()[3] - t0
pr_bi <- predict(f_tcga_bi, newdata = X_te)
r2_bi <- 1 - sum((Y_te - pr_bi)^2) / sum(sweep(Y_te, 2L, colMeans(Y_tr), "-")^2)
F_te_bi <- bestrankGRDA:::.compute_new_scores(f_tcga_bi, X_te)
acc_bi <- knn_acc(f_tcga_bi$F, sub_tr, F_te_bi, sub_te)

# 3. pls::plsr (5-fold CV over 1..10 components)
t0 <- proc.time()[3]
pf_tcga <- pls::plsr(Y ~ X, ncomp = 10L, data = data.frame(Y = I(Y_tr), X = I(X_tr)),
                     scale = TRUE, validation = "CV", segments = 5L)
k_pls <- which.min(colMeans(pls::RMSEP(pf_tcga, estimate = "CV")$val[1L, , ])) - 1L
t_pls <- proc.time()[3] - t0
pr_pls <- drop(predict(pf_tcga, newdata = data.frame(X = I(X_te)), ncomp = max(1L, k_pls)))
r2_pls <- 1 - sum((Y_te - pr_pls)^2) / sum(sweep(Y_te, 2L, colMeans(Y_tr), "-")^2)
F_tr_pls <- unclass(pf_tcga$scores)[, seq_len(max(1L, k_pls)), drop = FALSE]
F_te_pls <- predict(pf_tcga, newdata = data.frame(X = I(X_te)), type = "scores")[, seq_len(max(1L, k_pls)), drop = FALSE]
acc_pls <- knn_acc(F_tr_pls, sub_tr, F_te_pls, sub_te)

# 4. mixOmics::spls (3-component sparse PLS with keepX = 25 per component)
t0 <- proc.time()[3]
ms_tcga <- mixOmics::spls(X_tr, Y_tr, ncomp = max(2L, f_tcga_sp$k),
                          keepX = rep(25L, max(2L, f_tcga_sp$k)), mode = "regression")
t_ms <- proc.time()[3] - t0
pr_ms_obj <- predict(ms_tcga, newdata = X_te)
pr_ms <- pr_ms_obj$predict[, , max(2L, f_tcga_sp$k)]
r2_ms <- 1 - sum((Y_te - pr_ms)^2) / sum(sweep(Y_te, 2L, colMeans(Y_tr), "-")^2)
acc_ms <- knn_acc(ms_tcga$variates$X, sub_tr, pr_ms_obj$variates, sub_te)

# Independent held-out axis confirmation on 70 test patients!
va_tcga <- validate_axes(f_tcga_sp, Y_te, X_te)
print(va_tcga, digits = 3, row.names = FALSE)

tcga_df <- data.frame(
  method = c("bestrankGRDA (sparse miRNA)", "bestrankGRDA (bi-sparse)",
             "mixOmics::spls (fixed k, keepX=25)", "pls::plsr (5-fold CV)"),
  k_selected = c(f_tcga_sp$k, f_tcga_bi$k, max(2L, f_tcga_sp$k), k_pls),
  nnz_mirna = c(sum(rowSums(abs(f_tcga_sp$C)) > 0), sum(rowSums(abs(f_tcga_bi$C)) > 0),
                sum(rowSums(abs(ms_tcga$loadings$X)) > 0), ncol(X_tr)),
  test_mrna_r2 = c(r2_sp, r2_bi, r2_ms, r2_pls),
  test_subtype_5nn = c(acc_sp, acc_bi, acc_ms, acc_pls),
  time_s = c(t_sp, t_bi, t_ms, t_pls)
)
print(tcga_df, digits = 4, row.names = FALSE)
write.csv(tcga_df, file.path(res_dir, "genomics_tcga.csv"), row.names = FALSE)
saveRDS(list(fit_sp = f_tcga_sp, F_te = F_te_sp, sub_tr = sub_tr, sub_te = sub_te,
             va_tcga = va_tcga, tcga_df = tcga_df),
        file.path(res_dir, "genomics_tcga_obj.rds"))

# ==============================================================================
# 3B. Rat Liver Toxicity Transcriptomics (mixOmics::liver.toxicity, 64 x 3116 genes!)
# ==============================================================================
cat("\n=== Benchmark 3B: Genomics - Rat Liver Toxicity (64 x 3,116 genes <- 10 clinical biomarkers) ===\n")
data(liver.toxicity, package = "mixOmics")
Y_liv <- as.matrix(liver.toxicity$gene)
X_liv <- as.matrix(liver.toxicity$clinic)

# Sub-second fits: report the median wall-clock time over 5 repeated calls (timer resolution ~10 ms)
med_time <- function(expr_fun, reps = 5L) {
  tt <- numeric(reps); out <- NULL
  for (i in seq_len(reps)) { t0 <- proc.time()[3]; out <- expr_fun(); tt[i] <- proc.time()[3] - t0 }
  list(fit = out, time = stats::median(tt))
}
mt <- med_time(function() bestrankGRDA(Y_liv, X_liv, scale_Y = TRUE, ic = "prediction", ncores = 8L))
f_liv_corr <- mt$fit; t_liv_corr <- mt$time

mt <- med_time(function() bestrankGRDA(Y_liv, X_liv, scale_Y = TRUE, ic = "support", null_draws = 199L, ncores = 8L))
f_liv_wish <- mt$fit; t_liv_wish <- mt$time

# 5-fold CV comparing bestrankGRDA (shrunk & unshrunk) vs pls::plsr (CV)
folds_l <- sample(rep(1:5, length.out = nrow(Y_liv)))
r2_liv_raw <- numeric(5); r2_liv_shr <- numeric(5); r2_liv_pls <- numeric(5)
t_liv_pls_all <- 0
for (fl in 1:5) {
  te <- which(folds_l == fl); tr <- setdiff(seq_len(nrow(Y_liv)), te)
  fg <- bestrankGRDA(Y_liv[tr, ], X_liv[tr, ], scale_Y = TRUE, ic = "prediction", ncores = 8L)
  pr_raw <- predict(fg, newdata = X_liv[te, ], shrink = FALSE)
  pr_shr <- predict(fg, newdata = X_liv[te, ], shrink = TRUE)
  denom <- sum(sweep(Y_liv[te, ], 2L, colMeans(Y_liv[tr, ]), "-")^2)
  r2_liv_raw[fl] <- 1 - sum((Y_liv[te, ] - pr_raw)^2) / denom
  r2_liv_shr[fl] <- 1 - sum((Y_liv[te, ] - pr_shr)^2) / denom

  t0 <- proc.time()[3]
  pl <- pls::plsr(Y ~ X, ncomp = 8L, data = data.frame(Y = I(Y_liv[tr, ]), X = I(X_liv[tr, ])),
                  scale = TRUE, validation = "CV", segments = 5L)
  kp <- which.min(colMeans(pls::RMSEP(pl, estimate = "CV")$val[1L, , ])) - 1L
  t_liv_pls_all <- t_liv_pls_all + (proc.time()[3] - t0)
  pr_p <- if (kp > 0L) drop(predict(pl, newdata = data.frame(X = I(X_liv[te, ])), ncomp = kp)) else
    matrix(rep(colMeans(Y_liv[tr, ]), each = length(te)), length(te), ncol(Y_liv))
  r2_liv_pls[fl] <- 1 - sum((Y_liv[te, ] - pr_p)^2) / denom
}

liv_df <- data.frame(
  method = c("bestrankGRDA Corr. RDA (shrunk)", "bestrankGRDA Corr. RDA (raw)",
             "bestrankGRDA Wishart (199 draws)", "pls::plsr (5-fold CV)"),
  k_full = c(f_liv_corr$k, f_liv_corr$k, f_liv_wish$k, NA),
  cv_gene_r2 = c(mean(r2_liv_shr), mean(r2_liv_raw), NA, mean(r2_liv_pls)),
  fit_time_s = c(t_liv_corr, t_liv_corr, t_liv_wish, t_liv_pls_all / 5)
)
print(liv_df, digits = 4, row.names = FALSE)
write.csv(liv_df, file.path(res_dir, "genomics_liver.csv"), row.names = FALSE)

# ==============================================================================
# 3C. Matrix-Free Sparse dgCMatrix Scaling (up to 50,000 x 10,000 = 500M cells!)
#     and OpenMP Multi-Core Scaling (1, 2, 4, 8 threads)
# ==============================================================================
cat("\n=== Benchmark 3C: Matrix-Free Sparse dgCMatrix Scaling (Zero Densification!) ===\n")
sp_sizes <- list(
  c(2000L, 1000L),
  c(10000L, 2000L),
  c(25000L, 5000L),
  c(50000L, 10000L)
)
sp_rows <- list()
for (sz in sp_sizes) {
  nn <- sz[1L]; pp <- sz[2L]; qq <- 15L; rr <- 4L
  nnz_target <- round(0.005 * as.double(nn) * pp)
  # Construct sparse dgCMatrix directly (never creates dense matrix!)
  ii <- sample.int(nn, nnz_target, replace = TRUE)
  jj <- sample.int(pp, nnz_target, replace = TRUE)
  X_big <- matrix(rnorm(nn * qq), nn, qq)
  W_big <- matrix(rnorm(nn * rr), nn, rr)
  # Inject genuine rank-3 constrained signal on sparse nonzeros
  C3 <- matrix(rnorm(qq * 3L), qq, 3L); V3 <- matrix(rnorm(pp * 3L), pp, 3L)
  F3 <- X_big %*% C3
  xx <- rowSums(F3[ii, , drop = FALSE] * V3[jj, , drop = FALSE]) + rnorm(nnz_target)
  Y_sp <- sparseMatrix(i = ii, j = jj, x = xx, dims = c(nn, pp))
  mem_sparse_mb <- as.numeric(object.size(Y_sp)) / 1e6
  mem_dense_mb <- 8 * as.double(nn) * pp / 1e6

  mt <- med_time(function() bestrankGRDA(Y_sp, X_big, W = W_big, scale_Y = FALSE, ic = "prediction", ncores = 8L))
  f_cov <- mt$fit; t_cov <- mt$time

  mt <- med_time(function() bestrankGRDA(Y_sp, X_big, W = W_big, scale_Y = TRUE, ic = "prediction", ncores = 8L))
  f_cor <- mt$fit; t_cor <- mt$time

  # Compare against dense vegan::rda only on smallest size (2000 x 1000)
  t_dense_vegan <- NA_real_
  if (nn == 2000L) {
    Y_dn <- as.matrix(Y_sp)
    t_dense_vegan <- med_time(function() vegan::rda(Y_dn ~ . + Condition(W_big), data = as.data.frame(X_big)), reps = 3L)$time
  }
  sp_rows[[length(sp_rows) + 1L]] <- data.frame(
    shape = paste0(nn, "x", pp), cells_M = as.double(nn) * pp / 1e6,
    sparse_mb = mem_sparse_mb, dense_mb = mem_dense_mb,
    k_cov = f_cov$k, time_cov_s = t_cov,
    k_cor = f_cor$k, time_cor_s = t_cor,
    vegan_dense_s = t_dense_vegan
  )
}
sp_sc_df <- do.call(rbind, sp_rows)
print(sp_sc_df, digits = 3, row.names = FALSE)
write.csv(sp_sc_df, file.path(res_dir, "sparse_scaling.csv"), row.names = FALSE)

cat("\n=== Benchmark 3D: OpenMP Multi-Core Scaling (1, 2, 4, 8 threads) ===\n")
# 400 x 150 Poisson-log GRDA & NB2-log GRDA (q = 12, k = 3)
n_o <- 400L; p_o <- 150L; q_o <- 12L
X_o <- matrix(rnorm(n_o * q_o), n_o, q_o)
C_o <- qr.Q(qr(matrix(rnorm(q_o * 3L), q_o, 3L)))
V_o <- qr.Q(qr(matrix(rnorm(p_o * 3L), p_o, 3L)))
eta_o <- 1.4 + scale(X_o %*% C_o) %*% diag(c(0.7, 0.55, 0.45)) %*% t(V_o * sqrt(p_o))
Y_po <- matrix(rpois(n_o * p_o, exp(eta_o)), n_o, p_o)
Y_nbo <- matrix(rnbinom(n_o * p_o, mu = exp(eta_o), size = 8), n_o, p_o)
Y_bo <- matrix(rbinom(n_o * p_o, 1L, plogis((eta_o - 1.4) * 2)), n_o, p_o)

omp_rows <- list()
for (nc_t in c(1L, 2L, 4L, 8L)) {
  for (job in list(
    list(name = "Poisson-log GRDA (400x150)", expr = quote(bestrankGRDA(Y_po, X_o, family = poisson("log"), ic = "prediction", max_rank = 6L, ncores = nc_t))),
    list(name = "NB2-log GRDA (400x150)", expr = quote(bestrankGRDA(Y_nbo, X_o, family = grda_nb(8), ic = "prediction", max_rank = 6L, ncores = nc_t))),
    list(name = "Bernoulli-logit GRDA (400x150)", expr = quote(bestrankGRDA(Y_bo, X_o, family = binomial("logit"), ic = "prediction", max_rank = 6L, ncores = nc_t)))
  )) {
    t0 <- proc.time()[3]
    fit <- eval(job$expr)
    el <- proc.time()[3] - t0
    omp_rows[[length(omp_rows) + 1L]] <- data.frame(
      task = job$name, ncores = nc_t, k_hat = fit$k, time_s = el
    )
  }
}
omp_df <- do.call(rbind, omp_rows)
t1_m <- setNames(omp_df$time_s[omp_df$ncores == 1L], omp_df$task[omp_df$ncores == 1L])
omp_df$speedup <- t1_m[omp_df$task] / omp_df$time_s
print(omp_df, digits = 3, row.names = FALSE)
write.csv(omp_df, file.path(res_dir, "openmp_scaling.csv"), row.names = FALSE)
