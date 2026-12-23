# Finite-sample check of the global-null screen with estimated variance.
# A fresh calibration sample is simulated at every replicate. The same
# numerator and matched Monte Carlo draws allow a paired comparison.
suppressPackageStartupMessages(library(autoGRRR))
n <- 11L
a <- 4L
b <- 5L
df <- (n-1-a)*b
draws <- 199L
nrep <- 10000L
x <- qr.Q(qr(outer(seq_len(n),seq_len(a),function(i,j) cos(pi*(i-.5)*j/n))))
stopifnot(df==30L,max(abs(colSums(x)))<1e-12)
trial <- function(i) {
    set.seed(140000L+i)
    y <- matrix(rnorm(n*b),n)
    phi <- sum(qr.resid(qr(cbind(1,x)),y)^2)/df
    s2 <- svd(crossprod(x,y),nu=0,nv=0)$d[1]^2
    seed <- sample.int(1e7L,1L)
    raw <- grda_wishart_threshold(a,b,draws=draws,seed=seed,ncores=1)
    adj <- grda_wishart_threshold(a,b,draws=draws,seed=seed,ncores=1,scale_df=df)
    if (i<=40L) {
        set.seed(140000L+i)
        y <- matrix(rnorm(n*b),n)
        fit <- grrr(y,x,ic="support",null_draws=draws,ncores=1L)
        stopifnot(abs(fit$dispersion-phi)<1e-10,
                  identical(fit$wishart_draws,adj$draws),
                  (fit$k>0L)==(s2/phi>adj$threshold))
    }
    c(known=s2>raw$threshold,uncorrected=s2/phi>raw$threshold,
      studentised=s2/phi>adj$threshold)
}
x0 <- vapply(seq_len(nrep),trial,logical(3))
counts <- rowSums(x0)
ci <- t(vapply(counts,function(k) as.numeric(binom.test(k,nrep)$conf.int),numeric(2)))
tab <- data.frame(method=names(counts),df=df,draws=draws,N=nrep,
                  reject=counts,rate=counts/nrep,lower=ci[,1],upper=ci[,2])
print(tab)
dir.create("benchmarks/results",recursive=TRUE,showWarnings=FALSE)
write.csv(tab,"benchmarks/results/orthogonal_calibration.csv",row.names=FALSE)
stopifnot(abs(tab$rate[1]-.05)<.015,abs(tab$rate[3]-.05)<.015,
          tab$rate[2]>tab$rate[3])
