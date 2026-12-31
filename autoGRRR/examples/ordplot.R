# Generic ordplot() dispatching across constrained ordination and discriminant models
set.seed(116)
n <- 60; q <- 4; p <- 14
habitat <- factor(rep(c("Coastal", "Inland", "Montane"), each = n / 3))
X <- cbind(
  Temp     = c(rnorm(20, 1.4, 0.5), rnorm(20, 0.0, 0.5), rnorm(20, -1.4, 0.5)),
  Moisture = c(rnorm(20, 1.0, 0.5), rnorm(20, -1.2, 0.5), rnorm(20, 0.3, 0.5)),
  pH       = rnorm(n),
  Canopy   = rnorm(n)
)
C_tr <- cbind(c(1.1, -0.4, 0.3, 0), c(0.2, 1.0, -0.3, 0.2))
V_tr <- cbind(seq(-0.9, 0.9, length.out = p), sin(seq(0, 2 * pi, length.out = p)) * 0.8)
Y <- matrix(rpois(n * p, exp(1.5 + 0.6 * tcrossprod(X %*% C_tr, V_tr))), n, p,
            dimnames = list(paste0("Site", seq_len(n)), paste0("Sp", seq_len(p))))

fit <- grrr(Y, X, family = poisson("log"),
            row_intercept = TRUE, column_intercept = TRUE,
            max_rank = 4L, ncores = 1L)

p_tri <- ordplot(fit, X = X, groups = habitat, top_responses = 8L,
                 title = "Compositional Poisson GRDA Triplot")
print(p_tri)
