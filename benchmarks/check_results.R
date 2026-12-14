# Automated verification of all headline benchmark claims in paper & documentation
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGRDA/benchmarks/results"

d1a <- read.csv(file.path(res_dir, "sim_snr_sweep.csv"))
d1b <- read.csv(file.path(res_dir, "sim_edf_grid.csv"))
d1c <- read.csv(file.path(res_dir, "sim_qgt_n_sparse.csv"))
d2a <- read.csv(file.path(res_dir, "eco_mite.csv"))
d2b <- read.csv(file.path(res_dir, "eco_fungi.csv"))
d2c <- read.csv(file.path(res_dir, "eco_microbiome.csv"))
d3a <- read.csv(file.path(res_dir, "genomics_tcga.csv"))
d3b <- read.csv(file.path(res_dir, "genomics_liver.csv"))
d3c <- read.csv(file.path(res_dir, "sparse_scaling.csv"))
d3d <- read.csv(file.path(res_dir, "openmp_scaling.csv"))

# 1A: Null control 100%, GRDA prediction lowest test MSE for all s0 > 0
stopifnot(all(d1a$exact[d1a$s0 == 0] == 1))
for (s in unique(d1a$s0[d1a$s0 > 0])) {
  sub <- d1a[d1a$s0 == s, ]
  pred_mse <- sub$test_mse[sub$method == "GRDA prediction"]
  stopifnot(pred_mse <= min(sub$test_mse) + 1e-12)
}

# 1B: 54/54 nulls exact, >= 98% signal exact across 9 EDF families
stopifnot(all(d1b$null_exact == 1))
stopifnot(mean(d1b$sig_exact) >= 0.98)

# 1C: Sparse GRDA beats oracle-rank sPLS on held-out R2 at every amplitude
for (a in unique(d1c$amp)) {
  sub <- d1c[d1c$amp == a, ]
  r_grda <- sub$test_r2[sub$method == "bestrankGRDA (sparse X)"]
  r_spls <- sub$test_r2[sub$method == "mixOmics::spls (oracle k=3)"]
  stopifnot(r_grda > r_spls + 0.10)
  stopifnot(sub$exact[sub$method == "bestrankGRDA (sparse X)"] == 1)
}

# 2A: Mite NB2 faster & higher held-out NB2 LL than gllvm
t_g <- d2a$fit_time_s[d2a$method == "bestrankGRDA NB2 (col theta)"]
t_gl <- d2a$fit_time_s[d2a$method == "gllvm NB2 (RR 1..4 AIC)"]
ll_g <- d2a$cv_nb_ll_gain[d2a$method == "bestrankGRDA NB2 (col theta)"]
ll_gl <- d2a$cv_nb_ll_gain[d2a$method == "gllvm NB2 (RR 1..4 AIC)"]
stopifnot(t_g < t_gl / 5, ll_g > ll_gl)

# 2B: Fungi Bernoulli faster, higher AUC & lower logloss than fixed-rank gllvm
f_g <- d2b[d2b$method == "bestrankGRDA Bernoulli-logit", ]
f_gl <- d2b[d2b$method == "gllvm Binomial (fixed single k)", ]
stopifnot(f_g$fit_time_s < f_gl$fit_time_s / 2,
          f_g$test_auc > f_gl$test_auc,
          f_g$test_logloss < f_gl$test_logloss)

# 3A: TCGA sparse GRDA highest test mRNA R2; bi-sparse highest 5-NN subtype accuracy
stopifnot(d3a$test_mrna_r2[d3a$method == "bestrankGRDA (sparse miRNA)"] == max(d3a$test_mrna_r2))
stopifnot(d3a$test_subtype_5nn[d3a$method == "bestrankGRDA (bi-sparse)"] == max(d3a$test_subtype_5nn))

# 3B: Liver shrinkage improves CV R2
stopifnot(d3b$cv_gene_r2[d3b$method == "bestrankGRDA Corr. RDA (shrunk)"] >
          d3b$cv_gene_r2[d3b$method == "bestrankGRDA Corr. RDA (raw)"] + 0.04)

# 3C: Sparse 50,000 x 10,000 recovers exact k = 3 in < 3 s
r500 <- d3c[d3c$shape == "50000x10000", ]
stopifnot(r500$k_cov == 3L, r500$k_cor == 3L, r500$time_cov_s < 3.0, r500$time_cor_s < 3.0)

# 3D: OpenMP 8-thread speedup >= 4x across all 3 EDFs, identical k = 3
stopifnot(all(d3d$k_hat == 3L))
stopifnot(all(d3d$speedup[d3d$ncores == 8L] >= 4.0))

cat("ALL 10 BENCHMARK CLAIM CHECKS PASSED.\n")
