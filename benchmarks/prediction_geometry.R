# Unequal predictor variances can reverse which coefficient is worth keeping.
# Feng (arXiv:2612.21913), Section 13.1. Run from the repository root.
suppressPackageStartupMessages(library(autoGRRR))
out <- file.path("benchmarks","results")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Columns have zero mean, zero cross product and unit second moments.
z <- cbind(c(-1,-1,1,1),c(-1,1,-1,1))
b <- diag(c(4,1))
stopifnot(isTRUE(all.equal(crossprod(z)/4,diag(2))))
# The cap is one by design. A tiny working variance lets the code select
# that component over zero. Its value has no bearing on the rank-one fit.
one <- function(s) {
    x <- sweep(z,2,c(s,1),"*")
    y <- x %*% b
    fit <- grrr(y,x,max_rank=1,dispersion=.001,ncores=1)
    loss <- function(m) sum((y - x %*% m)^2)/nrow(y)
    r <- c(first=loss(diag(c(4,0))),second=loss(diag(c(0,1))))
    k1 <- loss(coef(fit))
    stopifnot(fit$k==1L,abs(k1 - min(r))<1e-10,
              abs(k1-sum((predict(fit,newdata=x)-y)^2)/4)<1e-10,
              abs(r[1]-1)<1e-10,abs(r[2]-16*s^2)<1e-10)
    data.frame(sd1=s,first=unname(r[1]),second=unname(r[2]),
               optimum=k1,rank=fit$k)
}
t <- do.call(rbind,lapply(sort(unique(c(seq(.025,1,.005),.1,.25,1))),one))
print(t[t$sd1 %in% c(.1,.25,1),])
write.csv(t,file.path(out,"prediction_geometry.csv"),row.names=FALSE)
