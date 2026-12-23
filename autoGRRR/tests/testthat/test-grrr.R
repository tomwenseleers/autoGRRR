test_that("a single Bernoulli contrast has an exact null expectation of one", {
    p0 <- .1
    p1 <- .99
    delta <- qlogis(p1)-qlogis(p0)
    expect_identical(grrr,grda)
    expect_identical(validate_terms,validate_axes)
    expect_false("bestrankGRDA" %in% getNamespaceExports("autoGRRR"))
    expect_false(exists("bestrankGRDA", asNamespace("autoGRRR"), inherits = FALSE))
    expect_identical(grrr, glm_rrr)
    expect_identical(grrr_nb,grda_nb)
    obj <- structure(list(k=1L, q=2L, p=2L, family=binomial(),
        phi_vec=c(1,1), r_raw=0L, row_intercept=FALSE,
        alpha=rep(qlogis(p0),2), x_center=c(0,0), x_scale=c(1,1),
        C_std=matrix(c(1,0)), V_scaled=matrix(c(delta,0))),
        class="autoGRRR")
    calc <- function(r) validate_axes(obj,matrix(c(r,0,0,0),2),diag(2))
    z <- do.call(rbind,lapply(0:1,calc))
    p <- dbinom(0:1,1,p0)
    expect_equal(z$e_value,dbinom(0:1,1,p1)/p)
    expect_equal(sum(p*z$e_value),1)
    expect_equal(z$log_e,z$gain/2)
    expect_lt(z$gain[1],0)
    expect_equal(z$p_value,pmin(1,1/z$e_value))
    expect_equal(sum(p[z$confirmed]),0)
    # The former chi-squared reference would reject with probability 0.1.
    old <- pchisq(pmax(0,z$gain),df=1,lower.tail=FALSE)
    expect_equal(sum(p[old <= .05]),.1)
})

test_that("new designs and new offsets are used once for each validation prediction", {
    set.seed(129)
    X <- matrix(rnorm(300),100,3)
    W <- matrix(rnorm(100),100)
    B <- outer(c(1,3,-2),c(-2,1,4,-3))
    Y <- X %*% B + outer(c(W),1:4) + matrix(rnorm(400),100,4)
    i <- 1:80
    f <- grda(Y[i,],X[i,],W=W[i,,drop=FALSE],max_rank=1,dispersion=1,ncores=1)
    expect_equal(f$k,1)
    x <- X[-i,]
    w <- W[-i,,drop=FALSE]
    y <- Y[-i,]
    off <- matrix(rnorm(length(y)),nrow(y))
    y <- y+off
    y[2,3] <- NA
    z <- validate_axes(f,y,x,W_new=w,offset=off)
    alt <- predict(f,newdata=x,W_new=w,type="link",offset_new=off)
    red <- matrix(f$alpha,nrow(y),ncol(y),byrow=TRUE)+tcrossprod(w,f$Gamma)+off
    expect_equal(z$log_e,sum((y-red)^2-(y-alt)^2,na.rm=TRUE)/2)
    expect_error(validate_axes(f,y,x))
    expect_error(validate_axes(f,y,x,W_new=matrix(0,nrow(y),2)))
    expect_error(validate_axes(f,y,x[,1:2],W_new=w))
})

test_that("non-Gaussian predictions and validation work without an intercept or nuisance design", {
    set.seed(36)
    x <- matrix(rnorm(180),90,2)
    rate <- exp(outer(x[,1],seq(-1.1,1.1,length.out=10)))
    y <- matrix(rpois(length(rate),rate),90)
    fit <- grrr(y[1:60,],x[1:60,],family=poisson(),column_intercept=FALSE,
                max_rank=1,ncores=1)
    expect_equal(fit$k,1)
    expect_equal(predict(fit),predict(fit,newdata=x[1:60,]),tolerance=1e-8)
    den <- sum(dpois(y[61:90,],1,log=TRUE))
    pred <- predict(fit,newdata=x[61:90,])
    expect_equal(validate_axes(fit,y[61:90,],x[61:90,])$log_e,
                 sum(dpois(y[61:90,],pred,log=TRUE))-den)
    expect_error(grrr(y,x,dispersion=-1))
})

test_that("a correlation fit profiles the distinct validation response variances", {
    set.seed(102)
    X <- matrix(rnorm(180),90,2)
    Y <- outer(X[,1],1:7) + matrix(rnorm(630),90)
    fit <- grrr(Y[1:60,],X[1:60,],scale_Y=TRUE,max_rank=1,dispersion=.1)
    test <- 61:90
    z <- validate_axes(fit,Y[test,],X[test,])
    expect_equal(fit$k,1)
    expect_equal(z$method,"column scales")
    theta <- predict(fit,newdata=X[test,])
    m0 <- theta - tcrossprod(.compute_new_scores(fit,X[test,]),fit$V_scaled)
    sd1 <- rep(sqrt(.1)*fit$y_scale,each=30)
    sd0 <- rep(sqrt(colMeans((Y[test,]-m0)^2)),each=30)
    expect_equal(z$log_e,sum(dnorm(Y[test,],theta,sd1,log=TRUE) -
                             dnorm(Y[test,],m0,sd0,log=TRUE)))
    expect_error(validate_axes(fit,Y[test,],X[test,],null="fixed"))
})
