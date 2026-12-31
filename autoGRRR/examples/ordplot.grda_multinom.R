# Discriminant ordination biplot for reduced-rank multinomial logistic DA
set.seed(118)
X_iris <- as.matrix(iris[, 1:4])
fit_ml <- grda_multinom(X_iris, iris$Species, ridge_c = 0.02, ncores = 1L)

# 1. Multinomial discriminant biplot with confidence ellipses and predictor arrows
p_ml <- ordplot(fit_ml, X = X_iris, ellipses = TRUE, spiders = TRUE,
                title = "Reduced-Rank Multinomial Logistic DA (Iris)")
print(p_ml)

# 2. S3 plot() and ggplot2::autoplot() methods
print(plot(fit_ml, X = X_iris, ellipses = FALSE, hulls = TRUE))
print(ggplot2::autoplot(fit_ml, X = X_iris))
