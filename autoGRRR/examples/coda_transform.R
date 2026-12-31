# Compositional transformations (CLR, ILR, pseudocount-free CAC, ALR) + Gaussian RDA
set.seed(110)
n <- 55; q <- 3; p <- 10
X <- matrix(rnorm(n * q), n, q, dimnames = list(NULL, c("Temp", "Salinity", "Depth")))
eta <- outer(X[, 1L] - 0.6 * X[, 2L], seq(-0.9, 0.9, length.out = p))
probs <- exp(eta) / rowSums(exp(eta))
Y_cnt <- t(vapply(seq_len(n), function(i) rmultinom(1L, 90L, probs[i, ]), numeric(p)))
colnames(Y_cnt) <- paste0("Genus", seq_len(p))

# 1. CLR (with pseudocount) vs pseudocount-free Centered Arcsine Contrast (CAC)
Y_clr <- coda_transform(Y_cnt, method = "clr", pseudocount = 0.5)
Y_cac <- coda_transform(Y_cnt, method = "cac")
c(max_clr_rowsum = max(abs(rowSums(Y_clr))),
  max_cac_rowsum = max(abs(rowSums(Y_cac))))

# 2. ILR (orthonormal Helmert basis) and ALR relative to reference column
Y_ilr <- coda_transform(Y_cnt, method = "ilr", pseudocount = 0.5)
H <- attr(Y_ilr, "ilr_basis")
max(abs(crossprod(H) - diag(p - 1L)))
Y_alr <- coda_transform(Y_cnt, method = "alr", pseudocount = 0.5, ref = p)
dim(Y_alr)

# 3. Classical CLR-RDA via Gaussian grrr()
fit_clr_rda <- grrr(Y_clr, X, max_rank = 3L, ncores = 1L)
fit_clr_rda$k
