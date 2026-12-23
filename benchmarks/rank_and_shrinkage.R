# Separate the effect of the fitted rank from post-fit singular value
# shrinkage. Run from the repository root with autoGRRR installed.
suppressPackageStartupMessages(library(autoGRRR))
n <- 120L
p <- 50L
q <- 15L
nt <- 80L
nrep <- 400L
out <- file.path("benchmarks","results")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Each method sees exactly the same data within a replicate. A separate
# deterministic seed for calibration avoids changing the observation stream.
draw <- function(i,s) {
    set.seed(88000L+i)
    x <- matrix(rnorm(n*q),n)
    xt <- matrix(rnorm(nt*q),nt)
    a <- rnorm(p)
    u <- qr.Q(qr(matrix(rnorm(q*3L),q)))
    v <- qr.Q(qr(matrix(rnorm(p*3L),p)))
    coef <- u %*% diag(s*c(1.15,1,.85)) %*% t(v)
    y <- sweep(x %*% coef,2,a,"+") + matrix(rnorm(n*p),n)
    mu <- sweep(xt %*% coef,2,a,"+")
    k <- if (s==0) 0L else 3L
    run <- function(method) {
        f <- grrr(y,x,ic=if (method=="Prediction") "prediction" else "support",
                  null_draws=if (method=="Wishart") 199L else 0L,ncores=1)
        err <- function(sh) mean((mu - predict(f,newdata=xt,shrink=sh))^2)
        c(k=f$k,exact=as.numeric(f$k==k),raw=err(FALSE),shrunk=err(TRUE))
    }
    set.seed(90000L+i)
    ans <- sapply(c("Prediction","Analytic","Wishart"),run)
    stopifnot(all(is.finite(ans)),all(ans["k",]>=0),all(ans["k",]<=q))
    ans
}
each <- function(s) {
    cat("s =",s,"\n")
    a <- simplify2array(lapply(seq_len(nrep),draw,s=s))
    mean_across <- function(x) rowMeans(a[x,,])
    paired <- a["raw",,]-a["shrunk",,]
    delta <- sweep(a["raw",,],2,a["raw","Prediction",],"-")
    data.frame(strength=s,method=colnames(a),n=nrep,rank=mean_across("k"),
        count=rowSums(a["exact",,]),raw=mean_across("raw"),shrunk=mean_across("shrunk"),
        shrink_gain=rowMeans(paired),shrink_se=apply(paired,1,sd)/sqrt(nrep),
        raw_minus_prediction=rowMeans(delta),difference_se=apply(delta,1,sd)/sqrt(nrep))
}
z <- do.call(rbind,lapply(c(0,.5,.85,1.15,1.5,2,3),each))
write.csv(z,file.path(out,"rank_and_shrinkage.csv"),row.names=FALSE)
print(z,digits=4)
