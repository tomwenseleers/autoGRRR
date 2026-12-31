# Predicting classes, softmax probabilities, scores, and log-odds from grda_multinom
set.seed(114)
idx_tr <- c(1:35, 51:85, 101:135)
idx_te <- setdiff(seq_len(nrow(iris)), idx_tr)
X_tr <- as.matrix(iris[idx_tr, 1:4])
X_te <- as.matrix(iris[idx_te, 1:4])

fit_ml <- grda_multinom(X_tr, iris$Species[idx_tr], ridge_c = 0.02, ncores = 1L)

pred_cls  <- predict(fit_ml, newdata = X_te, type = "class")
pred_prob <- predict(fit_ml, newdata = X_te, type = "posterior")
pred_sc   <- predict(fit_ml, newdata = X_te, type = "scores")
pred_eta  <- predict(fit_ml, newdata = X_te, type = "link")

table(Observed = iris$Species[idx_te], Predicted = pred_cls)
max(abs(rowSums(pred_prob) - 1)) # exact softmax normalisation
round(head(pred_prob, 4L), 3)
round(head(pred_sc, 4L), 3)
dim(pred_eta)
