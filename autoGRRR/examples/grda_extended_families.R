# Extended constrained ordination families: ZINB, ZIP, Dirichlet-Multinomial, Student-t
set.seed(103)
n <- 65; q <- 4; p <- 14
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Moisture", "Temp", "pH", "Disturbance")
C_tr <- cbind(c(1.0, -0.8, 0.5, 0), c(0, 0.7, -0.9, 0.4))
V_tr <- cbind(seq(-0.8, 0.8, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.7)
eta <- tcrossprod(X %*% C_tr, V_tr)

# 1. Zero-inflated ecological / scRNA-seq perturbation counts (ZINB and ZIP)
Y_zinb <- matrix(rnbinom(n * p, mu = exp(1.3 + 0.6 * eta), size = 4), n, p)
Y_zinb[runif(n * p) < 0.30] <- 0
fit_zinb <- grrr(Y_zinb, X, family = grda_zinb(), max_rank = 3L, ncores = 1L)
c(zinb_rank = fit_zinb$k, mean_dropout = round(mean(fit_zinb$pi0), 2))

Y_zip <- matrix(rpois(n * p, exp(1.2 + 0.6 * eta)), n, p)
Y_zip[runif(n * p) < 0.25] <- 0
grrr(Y_zip, X, family = grda_zip(), max_rank = 3L, ncores = 1L)$k

# 2. Overdispersed Dirichlet-Multinomial constrained microbiome ordination
A_dm <- exp(0.8 + 0.55 * eta)
Y_dm <- t(apply(A_dm, 1L, function(a) {
  g <- rgamma(p, a, 1)
  rmultinom(1L, 350L, g / sum(g))
}))
fit_dm <- grrr(Y_dm, X, family = grda_dm(), max_rank = 3L, ncores = 1L)
c(dm_rank = fit_dm$k, max_rowsum_err = max(abs(rowSums(fit_dm$mu) - 1)))

# 3. Outlier-robust Student-t reduced-rank regression under gross assay spikes
Y_t <- 1.4 * eta + matrix(rnorm(n * p, sd = 0.4), n, p)
spikes <- sample.int(n * p, 30L)
Y_t[spikes] <- Y_t[spikes] + 22
grrr(Y_t, X, family = grda_student_t(df = 4), max_rank = 3L, ncores = 1L)$k
