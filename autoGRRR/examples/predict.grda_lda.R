# Out-of-sample class, posterior probability, and canonical score prediction (grda_lda)
set.seed(112)
idx_tr <- c(1:35, 51:85, 101:135)
idx_te <- setdiff(seq_len(nrow(iris)), idx_tr)
X_tr <- as.matrix(iris[idx_tr, 1:4])
X_te <- as.matrix(iris[idx_te, 1:4])

fit_lda <- grda_lda(X_tr, iris$Species[idx_tr], ncores = 1L)

pred_cls  <- predict(fit_lda, newdata = X_te, type = "class")
pred_post <- predict(fit_lda, newdata = X_te, type = "posterior")
pred_sc   <- predict(fit_lda, newdata = X_te, type = "scores")

# Confusion matrix and test-set classification accuracy
table(Observed = iris$Species[idx_te], Predicted = pred_cls)
round(head(pred_post, 4L), 3)
round(head(pred_sc, 4L), 3)
