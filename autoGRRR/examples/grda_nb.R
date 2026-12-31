# Overdispersed ecological count ordination with common and per-species NB2 sizes
set.seed(102)
n <- 70; q <- 4; p <- 14
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Salinity", "Depth", "OrganicC", "Temp")
C_true <- cbind(c(1.0, -0.8, 0.5, 0), c(0, 0.6, 0.9, -0.7))
V_true <- cbind(seq(-0.8, 0.8, length.out = p), sin(seq(0, 2 * pi, length.out = p)) * 0.7)
eta <- 1.6 + tcrossprod(X %*% C_true, V_true)
Y_abun <- matrix(rnbinom(n * p, size = 5, mu = exp(eta)), n, p)
colnames(Y_abun) <- paste0("Taxon", seq_len(p))

# 1. Known common NB2 size theta = 5
fit_fixed <- grrr(Y_abun, X, family = grda_nb(theta = 5),
                  max_rank = 4L, ncores = 1L)

# 2. Automatic pilot estimation of per-species NB2 dispersion sizes (grrr_nb alias)
fit_col <- grrr(Y_abun, X, family = grrr_nb(), dispersion_mode = "column",
                max_rank = 4L, ncores = 1L)

c(rank_fixed = fit_fixed$k, rank_auto = fit_col$k,
  true_theta = 5, median_est_theta = round(fit_col$theta, 2))
