# Printing a reduced-rank multinomial logistic discriminant analysis fit
fit_ml <- grda_multinom(as.matrix(iris[, 1:4]), iris$Species,
                        ridge_c = 0.02, ncores = 1L)
print(fit_ml)
