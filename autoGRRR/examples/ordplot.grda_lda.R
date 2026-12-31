# Discriminant ordination biplot for Fisher LDA (ordplot, plot, and autoplot)
X_iris <- as.matrix(iris[, 1:4])
fit_lda <- grda_lda(X_iris, iris$Species, ncores = 1L)

# 1. Discriminant biplot with 95% ellipses, centroids, and predictor correlations
p_lda <- ordplot(fit_lda, X = X_iris, ellipses = TRUE, centroids = TRUE,
                 title = "Fisher Linear Discriminant Biplot (Iris)")
print(p_lda)

# 2. S3 plot() and ggplot2::autoplot() convenience wrappers with spiders and hulls
print(plot(fit_lda, X = X_iris, ellipses = FALSE, hulls = TRUE, spiders = TRUE))
print(ggplot2::autoplot(fit_lda, X = X_iris))
