test_that("permutation scores remove Gaussian offsets and use matching conditioning data", {
    set.seed(4302)
    n <- 44L
    p <- 5L
    x <- matrix(rnorm(n*3),n)
    w <- matrix(rnorm(n*2),n)
    q <- qr.Q(qr(cbind(1,w)))
    b <- qr.Q(qr(x-q%*%crossprod(q,x)))
    off <- 1.5+outer(x[,1],1:p)
    y <- 2+off+w[,1]+outer(x[,2],3*(1:p))+matrix(rnorm(n*p),n,p)
    fit <- grrr(y,x,W=w,offset=off,dispersion=4,max_rank=2,scale_X=FALSE,
                ncores=1)
    expect_false(fit$scale_X)
    g <- permute_axes(fit,y,x,W=w,permutations=39,seed=741)
    vs <- permute_axes(fit,methods::as(Matrix::Matrix(y,sparse=TRUE),"dgCMatrix"),
                       x,W=w,permutations=39,seed=741)
    yy <- y-off
    yy <- (yy - q%*%crossprod(q,yy))/2
    get <- function(A) svd(crossprod(A,yy),nu=0,nv=0)$d[seq_len(nrow(g))]^2
    expect_equal(g$statistic,get(b),tolerance=1e-8)
    set.seed(741)
    rr <- matrix(replicate(39,get(b[sample.int(n),,drop=FALSE])),nrow=nrow(g))
    expect_equal(g$perm_mean,rowMeans(rr),tolerance=1e-8)
    expect_equal(g$p_value,(1+rowSums(rr>=get(b)))/40)
    expect_equal(vs,g,tolerance=1e-8)
    expect_error(permute_axes(fit,y,x),"W")
    expect_error(permute_axes(fit,y,x,w,permutations=21.5),"integer")
    expect_error(permute_axes(fit,y[-1,],x,w),"training")
})

test_that("grouped binomial Pearson residuals use the number of trials", {
    set.seed(761)
    n <- 60L
    p <- 5L
    x <- matrix(rnorm(n*3),n)
    W <- matrix(rnorm(n),n)
    q <- qr.Q(qr(cbind(1,W)))
    b <- qr.Q(qr(x-q%*%crossprod(q,x)))
    t <- matrix(sample(2:20,n*p,TRUE),n)
    off <- outer(seq(-.4,.4,length.out=n),seq(-1,1,length.out=p))
    eta <- off+W[,1]*.45+outer(x[,1],seq(-1.5,1.5,length.out=p))
    y <- matrix(rbinom(n*p,t,plogis(eta)),n)/t
    y[c(11,24,49,86,111)] <- NA
    fit <- grrr(y,x,W=W,offset=off,family=binomial(),trials=t,
                max_rank=2,ncores=1)
    g <- permute_axes(fit,y,x,W=W,permutations=19,seed=33L)
    mu <- plogis(sweep(off+tcrossprod(W,fit$Gamma),2,fit$alpha,"+"))
    z <- (y-mu)*sqrt(t/(mu*(1-mu)))
    z[is.na(y)] <- 0
    oracle <- svd(crossprod(b,z),nu=0,nv=0)$d^2
    expect_equal(g$statistic,oracle[seq_len(nrow(g))],tolerance=1e-8)
    expect_true(all(g$p_value>=.05 & g$p_value<=1))
    expect_error(permute_axes(fit,y,x[,1:2],W),"predictor")
})

test_that("complete Gaussian row contrasts use the column precision metric", {
    set.seed(361)
    n <- 60L
    p <- 5L
    x <- matrix(rnorm(n*4),n)
    b <- qr.Q(qr(scale(x,scale=FALSE)))
    phi <- c(.25,1,1,2,4)
    y <- outer(x[,1], c(1,-4,-1,2,4)) + rnorm(n) +
        sweep(matrix(rnorm(n*p),n),2,sqrt(phi),"*")
    fit <- grrr(y,x,row_intercept=TRUE,dispersion=phi,
                dispersion_mode="column",max_rank=1,ncores=1)
    g <- permute_axes(fit,y,x,permutations=19L,seed=725L)
    residual <- y - as.numeric(y%*%(1/phi))/sum(1/phi)
    z <- sweep(residual,2,sqrt(phi),"/")
    expect_equal(g$statistic,svd(crossprod(b,z),nu=0,nv=0)$d[1]^2,
                 tolerance=1e-8)
})
