# Benchmark 1: Simulation Calibration (Null Control, SNR Sweep vs vegan/pls,
# 8-Family EDF GLM-RRR vs VGAM/gllvm, and High-Dimensional q > n Sparse GRDA vs mixOmics/pls)
library(bestrankGRDA)
library(vegan)
library(pls)
library(mixOmics)
set.seed(5001)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGRDA/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== Benchmark 1A: Gaussian RDA Null Control & SNR Sweep (n=120, p=50, q=15, k=3, 20 reps) ===\n")
n <- 120L; p <- 50L; q <- 15L
# Exact noise edge: (sqrt(15)+sqrt(50))^2 = 119.8 (d_edge = 10.95).
# Since ||X c||_2 ~ sqrt(n) = 10.95, s0 = 1.0 sits right at the noise edge!
snrs <- c(0, 0.85, 1.15, 1.5, 2.0, 3.0)
nrep <- 20L
rows_1a <- list()

for (s0 in snrs) {
  k_true <- if (s0 == 0) 0L else 3L
  for (rep in seq_len(nrep)) {
    X <- matrix(rnorm(n * q), n, q)
    X_te <- matrix(rnorm(80 * q), 80, q)
    alpha_tr <- rnorm(p, sd = 1.0)
    if (k_true > 0L) {
      C_tr <- qr.Q(qr(matrix(rnorm(q * k_true), q, k_true)))
      V_tr <- qr.Q(qr(matrix(rnorm(p * k_true), p, k_true)))
      B_tr <- C_tr %*% diag(s0 * c(1.15, 1.0, 0.85)) %*% t(V_tr)
      S_tr <- matrix(rep(alpha_tr, each = n), n, p) + X %*% B_tr
      S_te <- matrix(rep(alpha_tr, each = 80), 80, p) + X_te %*% B_tr
    } else {
      B_tr <- matrix(0, q, p)
      S_tr <- matrix(rep(alpha_tr, each = n), n, p)
      S_te <- matrix(rep(alpha_tr, each = 80), 80, p)
    }
    Y <- S_tr + matrix(rnorm(n * p), n, p)

    # 1. bestrankGRDA criteria
    for (cfg in list(
      list(name = "GRDA prediction", fn = function() bestrankGRDA(Y, X, ic = "prediction")),
      list(name = "GRDA support (an.)", fn = function() bestrankGRDA(Y, X, ic = "support")),
      list(name = "GRDA support (Wishart)", fn = function() bestrankGRDA(Y, X, ic = "support", null_draws = 199L)),
      list(name = "GRDA BIC", fn = function() bestrankGRDA(Y, X, ic = "bic"))
    )) {
      t0 <- proc.time()[3]
      fit <- cfg$fn()
      el <- proc.time()[3] - t0
      pr <- predict(fit, newdata = X_te, shrink = (cfg$name == "GRDA prediction"))
      rows_1a[[length(rows_1a) + 1L]] <- data.frame(
        s0 = s0, k_true = k_true, method = cfg$name, rep = rep,
        k_hat = fit$k, exact = as.numeric(fit$k == k_true),
        test_mse = mean((S_te - pr)^2), time_s = el
      )
    }

    # 2. vegan::rda + anova.cca(by = "axis") on first 10 reps (slow permutation test!)
    if (rep <= 10L) {
      t0 <- proc.time()[3]
      vr <- vegan::rda(Y ~ ., data = as.data.frame(X))
      va <- vegan::anova.cca(vr, by = "axis", permutations = 199L)
      pvals <- va$`Pr(>F)`
      pvals <- pvals[!is.na(pvals)]
      k_v <- sum(pvals < 0.05)
      el <- proc.time()[3] - t0
      # Reconstruct rank-k_v test prediction from vegan's centred fitted values + column means
      Y_fit_v <- fitted(vr)
      Y_fit_c <- sweep(Y_fit_v, 2L, colMeans(Y_fit_v), "-")
      if (k_v > 0L) {
        sv_v <- svd(Y_fit_c, nu = k_v, nv = k_v)
        Y_rk <- sv_v$u %*% diag(sv_v$d[seq_len(k_v)], k_v) %*% t(sv_v$v)
        Y_rk <- sweep(Y_rk, 2L, colMeans(Y), "+")
        B_v <- qr.coef(qr(cbind(1, X)), Y_rk)
        pr_v <- cbind(1, X_te) %*% B_v
      } else {
        pr_v <- matrix(rep(colMeans(Y), each = 80), 80, p)
      }
      rows_1a[[length(rows_1a) + 1L]] <- data.frame(
        s0 = s0, k_true = k_true, method = "vegan::rda + anova", rep = rep,
        k_hat = k_v, exact = as.numeric(k_v == k_true),
        test_mse = mean((S_te - pr_v)^2), time_s = el
      )

      # 3. pls::plsr 5-fold CV
      t0 <- proc.time()[3]
      df_pls <- data.frame(Y = I(Y), X = I(X))
      pf <- pls::plsr(Y ~ X, ncomp = 8L, data = df_pls, validation = "CV", segments = 5L)
      rmsep_vals <- colMeans(pls::RMSEP(pf, estimate = "CV")$val[1L, , ])
      k_p <- which.min(rmsep_vals) - 1L
      el <- proc.time()[3] - t0
      pr_p <- if (k_p > 0L) {
        drop(predict(pf, newdata = data.frame(X = I(X_te)), ncomp = k_p))
      } else {
        matrix(rep(colMeans(Y), each = 80), 80, p)
      }
      rows_1a[[length(rows_1a) + 1L]] <- data.frame(
        s0 = s0, k_true = k_true, method = "pls::plsr (5-fold CV)", rep = rep,
        k_hat = k_p, exact = as.numeric(k_p == k_true),
        test_mse = mean((S_te - pr_p)^2), time_s = el
      )
    }
  }
}
df_1a <- do.call(rbind, rows_1a)
agg_1a <- aggregate(cbind(exact, k_hat, test_mse, time_s) ~ s0 + method, df_1a, mean)
print(agg_1a, digits = 3, row.names = FALSE)
write.csv(agg_1a, file.path(res_dir, "sim_snr_sweep.csv"), row.names = FALSE)

cat("\n=== Benchmark 1B: 9-Family Exponential-Family GLM-RRR Benchmark (12 reps each) ===\n")
n_b <- 120L; p_b <- 35L; q_b <- 8L; r_b <- 2L; nrep_b <- 12L

run_fam_b <- function(label, family, gen_fn, fit_args = list()) {
  null_ok <- 0L; sig_ok <- 0L; r2s <- numeric(nrep_b); times <- numeric(nrep_b)
  for (rep in seq_len(nrep_b)) {
    if (rep <= 6L) {
      g0 <- gen_fn(0L)
      f0 <- do.call(bestrankGRDA, c(list(Y = g0$Y, X = g0$X, W = g0$W, family = family,
                                         ic = "prediction", max_rank = 6L), fit_args))
      if (f0$k == 0L) null_ok <- null_ok + 1L
    }
    gs <- gen_fn(2L)
    t0 <- proc.time()[3]
    fs <- do.call(bestrankGRDA, c(list(Y = gs$Y, X = gs$X, W = gs$W, family = family,
                                       ic = "prediction", max_rank = 6L), fit_args))
    times[rep] <- proc.time()[3] - t0
    if (fs$k == 2L) sig_ok <- sig_ok + 1L
    pred <- if (isTRUE(gs$eval_eta)) fs$eta else fs$mu
    r2s[rep] <- 1 - sum((gs$truth - pred)^2) / sum((gs$truth - mean(gs$truth))^2)
  }
  data.frame(family_label = label, null_exact = null_ok / 6, sig_exact = sig_ok / nrep_b,
             mean_r2 = mean(r2s), mean_time_s = mean(times))
}

mk_sig <- function(k, n = n_b, p = p_b, q = q_b, r = r_b, scale_s = 1) {
  X <- matrix(rnorm(n * q), n, q)
  W <- if (r > 0L) matrix(rnorm(n * r), n, r) else NULL
  if (k > 0L) {
    C <- qr.Q(qr(matrix(rnorm(q * k), q, k)))
    V <- qr.Q(qr(matrix(rnorm(p * k), p, k)))
    F <- scale(X %*% C)
    S <- F %*% diag(scale_s * c(1.15, 0.85)[seq_len(k)], k) %*% t(V * sqrt(p))
  } else S <- matrix(0, n, p)
  list(X = X, W = W, S = S)
}

fam_rows_b <- list(
  run_fam_b("Gaussian RDA", gaussian(), function(k) {
    g <- mk_sig(k, r = 0L, scale_s = 1.6)
    a <- rnorm(p_b); mu <- matrix(rep(a, each = n_b), n_b, p_b) + g$S
    list(Y = mu + matrix(rnorm(n_b * p_b), n_b, p_b), X = g$X, W = NULL, truth = mu, eval_eta = FALSE)
  }),
  run_fam_b("Partial Gaussian RDA (W)", gaussian(), function(k) {
    g <- mk_sig(k, r = 3L, scale_s = 1.6)
    a <- rnorm(p_b); G <- matrix(rnorm(p_b * 3L, sd = 0.8), p_b, 3L)
    mu <- matrix(rep(a, each = n_b), n_b, p_b) + g$W %*% t(G) + g$S
    list(Y = mu + matrix(rnorm(n_b * p_b), n_b, p_b), X = g$X, W = g$W, truth = mu, eval_eta = FALSE)
  }),
  run_fam_b("Correlation RDA (scale_Y)", gaussian(), function(k) {
    g <- mk_sig(k, r = 0L, scale_s = 1.6)
    sc <- exp(runif(p_b, -1.5, 1.5))
    mu <- sweep(g$S, 2L, sc, "*")
    Y <- mu + sweep(matrix(rnorm(n_b * p_b), n_b, p_b), 2L, sc, "*")
    list(Y = Y, X = g$X, W = NULL, truth = mu, eval_eta = FALSE)
  }, list(scale_Y = TRUE)),
  run_fam_b("Poisson-log GRDA", poisson("log"), function(k) {
    g <- mk_sig(k, r = 2L, scale_s = 0.70)
    a <- rnorm(p_b, 1.5, 0.4); G <- matrix(rnorm(p_b * 2L, sd = 0.25), p_b, 2L)
    eta <- matrix(rep(a, each = n_b), n_b, p_b) + g$W %*% t(G) + g$S
    list(Y = matrix(rpois(n_b * p_b, exp(eta)), n_b, p_b), X = g$X, W = g$W, truth = eta, eval_eta = TRUE)
  }),
  run_fam_b("NB2-log GRDA (common theta)", grda_nb(), function(k) {
    g <- mk_sig(k, r = 2L, scale_s = 0.75)
    a <- rnorm(p_b, 1.6, 0.4); G <- matrix(rnorm(p_b * 2L, sd = 0.25), p_b, 2L)
    eta <- matrix(rep(a, each = n_b), n_b, p_b) + g$W %*% t(G) + g$S
    list(Y = matrix(rnbinom(n_b * p_b, mu = exp(eta), size = 8), n_b, p_b), X = g$X, W = g$W, truth = eta, eval_eta = TRUE)
  }),
  run_fam_b("NB2-log GRDA (species theta_j)", grda_nb(), function(k) {
    g <- mk_sig(k, r = 2L, scale_s = 0.80)
    a <- rnorm(p_b, 1.6, 0.4); G <- matrix(rnorm(p_b * 2L, sd = 0.25), p_b, 2L)
    eta <- matrix(rep(a, each = n_b), n_b, p_b) + g$W %*% t(G) + g$S
    th_j <- exp(runif(p_b, log(2), log(18)))
    Y <- sapply(seq_len(p_b), function(j) rnbinom(n_b, mu = exp(eta[, j]), size = th_j[j]))
    list(Y = Y, X = g$X, W = g$W, truth = eta, eval_eta = TRUE)
  }, list(dispersion_mode = "column")),
  run_fam_b("Binomial-logit GRDA (w=10)", binomial("logit"), function(k) {
    g <- mk_sig(k, r = 0L, scale_s = 0.90)
    a <- rnorm(p_b, 0, 0.4); eta <- matrix(rep(a, each = n_b), n_b, p_b) + g$S
    pmat <- plogis(eta)
    list(Y = matrix(rbinom(n_b * p_b, 10L, pmat) / 10, n_b, p_b), X = g$X, W = NULL, truth = pmat, eval_eta = FALSE)
  }, list(trials = 10L)),
  run_fam_b("Bernoulli-logit GRDA (w=1)", binomial("logit"), function(k) {
    g <- mk_sig(k, n = 220L, p = 35L, q = 8L, r = 0L, scale_s = 1.6)
    a <- rnorm(35L, 0, 0.4); eta <- matrix(rep(a, each = 220L), 220L, 35L) + g$S
    pmat <- plogis(eta)
    list(Y = matrix(rbinom(220L * 35L, 1L, pmat), 220L, 35L), X = g$X, W = NULL, truth = pmat, eval_eta = FALSE)
  }),
  run_fam_b("Gamma-log GRDA (auto phi)", Gamma("log"), function(k) {
    g <- mk_sig(k, r = 0L, scale_s = 0.45)
    a <- rnorm(p_b, 1.5, 0.3); eta <- matrix(rep(a, each = n_b), n_b, p_b) + g$S
    list(Y = matrix(rgamma(n_b * p_b, shape = 25, scale = exp(eta) / 25), n_b, p_b), X = g$X, W = NULL, truth = eta, eval_eta = TRUE)
  })
)
fam_df_b <- do.call(rbind, fam_rows_b)
print(fam_df_b, digits = 3, row.names = FALSE)
write.csv(fam_df_b, file.path(res_dir, "sim_edf_grid.csv"), row.names = FALSE)

cat("\n=== Benchmark 1C: High-Dimensional q > n Sparse GRDA (n=100, q=200, p=40, k=3, 12 reps) ===\n")
n_s <- 100L; q_s <- 200L; p_s <- 40L; nrep_s <- 12L
rows_1c <- list()
for (amp in c(0.6, 0.9, 1.3)) {
  for (rep in seq_len(nrep_s)) {
    X <- matrix(rnorm(n_s * q_s), n_s, q_s)
    X_te <- matrix(rnorm(80 * q_s), 80, q_s)
    colnames(X) <- colnames(X_te) <- paste0("X", seq_len(q_s))
    C_tr <- matrix(0, q_s, 3L)
    C_tr[1:4, 1L]  <- amp * c(1.1, -1.0, 0.9, -0.8)
    C_tr[5:8, 2L]  <- amp * c(-1.0, 0.95, -0.85, 0.8)
    C_tr[9:12, 3L] <- amp * c(1.0, 0.9, -0.9, 0.75)
    V_tr <- matrix(rnorm(p_s * 3L, sd = 0.8), p_s, 3L)
    S_tr <- X %*% C_tr %*% t(V_tr); S_te <- X_te %*% C_tr %*% t(V_tr)
    Y <- S_tr + matrix(rnorm(n_s * p_s), n_s, p_s)

    # 1. Sparse bestrankGRDA (sparse = "predictors")
    t0 <- proc.time()[3]
    f_sp <- bestrankGRDA(Y, X, sparse = "predictors", ic = "prediction", max_rank = 6L)
    t_sp <- proc.time()[3] - t0
    pr_sp <- predict(f_sp, newdata = X_te)
    sel_sp <- which(rowSums(abs(f_sp$C)) > 0)
    tp <- length(intersect(sel_sp, 1:12))
    f1_sp <- if (length(sel_sp) > 0L) 2 * tp / (length(sel_sp) + 12) else 0
    rows_1c[[length(rows_1c) + 1L]] <- data.frame(
      amp = amp, method = "bestrankGRDA (sparse X)", rep = rep,
      k_hat = f_sp$k, exact = as.numeric(f_sp$k == 3L),
      test_r2 = 1 - sum((S_te - pr_sp)^2) / sum(S_te^2),
      pred_f1 = f1_sp, time_s = t_sp
    )

    # 2. Dense bestrankGRDA (unpenalised spectral q > n)
    t0 <- proc.time()[3]
    f_dn <- bestrankGRDA(Y, X, sparse = FALSE, ic = "prediction", max_rank = 6L)
    t_dn <- proc.time()[3] - t0
    pr_dn <- predict(f_dn, newdata = X_te)
    rows_1c[[length(rows_1c) + 1L]] <- data.frame(
      amp = amp, method = "bestrankGRDA (dense)", rep = rep,
      k_hat = f_dn$k, exact = as.numeric(f_dn$k == 3L),
      test_r2 = 1 - sum((S_te - pr_dn)^2) / sum(S_te^2),
      pred_f1 = 2 * 12 / (q_s + 12), time_s = t_dn
    )

    # 3. mixOmics::spls (fixed oracle k=3, keepX = c(4,4,4) - favourable oracle baseline!)
    t0 <- proc.time()[3]
    ms <- mixOmics::spls(X, Y, ncomp = 3L, keepX = c(4L, 4L, 4L), mode = "regression")
    t_ms <- proc.time()[3] - t0
    pr_ms <- predict(ms, newdata = X_te)$predict[, , 3L]
    sel_ms <- which(rowSums(abs(ms$loadings$X)) > 0)
    tp_ms <- length(intersect(sel_ms, 1:12))
    f1_ms <- if (length(sel_ms) > 0L) 2 * tp_ms / (length(sel_ms) + 12) else 0
    rows_1c[[length(rows_1c) + 1L]] <- data.frame(
      amp = amp, method = "mixOmics::spls (oracle k=3)", rep = rep,
      k_hat = 3L, exact = NA_real_,
      test_r2 = 1 - sum((S_te - pr_ms)^2) / sum(S_te^2),
      pred_f1 = f1_ms, time_s = t_ms
    )

    # 4. pls::plsr (5-fold CV)
    t0 <- proc.time()[3]
    pf <- pls::plsr(Y ~ X, ncomp = 6L, data = data.frame(Y = I(Y), X = I(X)), validation = "CV", segments = 5L)
    k_p <- which.min(colMeans(pls::RMSEP(pf, estimate = "CV")$val[1L, , ])) - 1L
    t_p <- proc.time()[3] - t0
    pr_p <- if (k_p > 0L) drop(predict(pf, newdata = data.frame(X = I(X_te)), ncomp = k_p)) else matrix(rep(colMeans(Y), each = 80), 80, p_s)
    rows_1c[[length(rows_1c) + 1L]] <- data.frame(
      amp = amp, method = "pls::plsr (5-fold CV)", rep = rep,
      k_hat = k_p, exact = as.numeric(k_p == 3L),
      test_r2 = 1 - sum((S_te - pr_p)^2) / sum(S_te^2),
      pred_f1 = 2 * 12 / (q_s + 12), time_s = t_p
    )
  }
}
df_1c <- do.call(rbind, rows_1c)
agg_1c <- aggregate(cbind(k_hat, test_r2, pred_f1, time_s) ~ amp + method, df_1c, mean)
ex_1c <- aggregate(exact ~ amp + method, df_1c, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE), na.action = na.pass)
agg_1c <- merge(agg_1c, ex_1c, by = c("amp", "method"))
print(agg_1c, digits = 3, row.names = FALSE)
write.csv(agg_1c, file.path(res_dir, "sim_qgt_n_sparse.csv"), row.names = FALSE)
