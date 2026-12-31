# Triplots, biplots, scree diagnostics, plot(), and autoplot() for autoGRRR
set.seed(117)
n <- 60; q <- 5; p <- 16
biome <- factor(rep(c("Heathland", "Grassland", "Woodland"), each = n / 3))
X <- cbind(
  pH       = c(rnorm(20, -1.3, 0.5), rnorm(20, 0.2, 0.5), rnorm(20, 1.1, 0.5)),
  Moisture = c(rnorm(20, 1.1, 0.5), rnorm(20, -1.2, 0.5), rnorm(20, 0.1, 0.5)),
  Nitrogen = rnorm(n),
  Canopy   = c(rnorm(20, -0.8, 0.5), rnorm(20, -0.5, 0.5), rnorm(20, 1.3, 0.5)),
  Noise    = rnorm(n)
)
C_tr <- cbind(c(1.0, -0.5, 0.2, 0.9, 0), c(0.3, 1.1, -0.3, -0.4, 0))
V_tr <- cbind(seq(-0.9, 0.9, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.8)
Y <- matrix(rpois(n * p, exp(1.4 + 0.6 * tcrossprod(X %*% C_tr, V_tr))), n, p,
            dimnames = list(paste0("Plot", seq_len(n)), paste0("Sp", seq_len(p))))

fit <- grrr(Y, X, family = poisson("log"),
            row_intercept = TRUE, column_intercept = TRUE,
            max_rank = 4L, ncores = 1L)

# 1. Constrained triplot with vegan-style X correlation arrows, ellipses, and spiders
p_tri <- ordplot(fit, type = "triplot", X = X, groups = biome,
                 scaling = "symmetric", top_responses = 8L,
                 select_responses = "extremes", ellipses = TRUE, spiders = TRUE,
                 title = "Compositional Community GRDA Triplot")
print(p_tri)

# 2. Rank-selection scree path via plot() and biplot via ggplot2::autoplot()
print(plot(fit, type = "scree"))
print(ggplot2::autoplot(fit, type = "biplot", X = X, groups = biome,
                        ellipses = FALSE, hulls = TRUE))
