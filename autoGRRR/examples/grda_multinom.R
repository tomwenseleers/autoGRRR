# Reduced-rank multinomial logistic discriminant analysis via Poisson-Multinomial GRDA
set.seed(113)
# 4-class spectral/metabolomic classification driven by a 2-D latent subspace
n <- 100; q <- 8
grp <- factor(rep(c("Healthy", "Mild", "Moderate", "Severe"), each = n / 4))
centers <- rbind(c(-2.0, 0.8), c(-0.5, -1.6), c(0.8, 1.5), c(2.1, -0.6))
Z_lat <- centers[as.integer(grp), ] + matrix(rnorm(n * 2, sd = 0.55), n, 2)
X <- cbind(
  Z_lat %*% matrix(c(1.0, 0.4, -0.8, 0.9, 0.6, -0.5, -0.7, 0.8), 2L, 4L) +
    matrix(rnorm(n * 4, sd = 0.35), n, 4),
  matrix(rnorm(n * 4), n, 4)
)
colnames(X) <- c("Metab1", "Metab2", "Metab3", "Metab4", paste0("Noise", 1:4))

fit_ml <- grda_multinom(X, grp, ridge_c = 0.02, ncores = 1L)
print(fit_ml)
c(selected_rank = fit_ml$k,
  train_acc = round(mean(predict(fit_ml, type = "class") == grp), 3))
