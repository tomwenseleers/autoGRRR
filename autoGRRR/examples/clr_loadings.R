# Extracting zero-sum Aitchison CLR response loadings from compositional GRDA
set.seed(108)
n <- 65; q <- 4; p <- 14
X <- matrix(rnorm(n * q), n, q)
colnames(X) <- c("Fibre", "Fat", "Age", "BMI")
taxa <- c("Bacteroides", "Prevotella", "Faecalibacterium", "Roseburia",
          "Ruminococcus", "Akkermansia", "Bifidobacterium", "Blautia",
          "Alistipes", "Parabacteroides", "Coprococcus", "Dorea",
          "Dialister", "Veillonella")
C_tr <- cbind(c(1.1, -1.0, 0.2, -0.3), c(0.2, 0.4, 0.9, -0.8))
V_tr <- cbind(seq(-0.9, 0.9, length.out = p), cos(seq(0, 2 * pi, length.out = p)) * 0.7)
depth <- rnorm(n, 0, 0.6)
eta <- outer(depth, rep(1, p)) + outer(rep(1, n), runif(p, 1.0, 2.2)) +
  tcrossprod(X %*% C_tr, V_tr)
Y_gut <- matrix(rpois(n * p, exp(eta)), n, p,
                dimnames = list(paste0("Donor", seq_len(n)), taxa))

fit <- grrr(Y_gut, X, family = poisson("log"),
            row_intercept = TRUE, column_intercept = TRUE,
            max_rank = 4L, ncores = 1L)

V_clr <- clr_loadings(fit, scaled = TRUE)
round(colSums(V_clr), 10) # exact zero-sum CLR contrast per axis
head(sort(V_clr[, 1L]), 3L)
tail(sort(V_clr[, 1L]), 3L)
