test_that("a Gaussian rank null frees both sets of singular vectors", {
    H <- diag(c(4,3,1))
    A <- 3 + H
    pred <- A + .2
    z <- validate_rank(A,pred,0:3,2,FALSE,baseline=3)
    r <- c(26,10,1,0)
    expect_equal(z$rss_lower,r)
    expect_equal(z$log_e,(r-9*.2^2)/4)
    v <- validate_rank(A,pred,0:3,2,TRUE,baseline=3)
    expect_equal(v$log_e,(9*(1+log(r/18))-9*.2^2/2)/2)
    expect_equal(v$e_value[4],0)
    expect_true(all(v$log_e<=z$log_e+1e-10))
    expect_equal(validate_rank(A,pred,1,2,TRUE,baseline=3)$log_e,v$log_e[2])
    expect_error(validate_rank(A,pred,1:2,2,weights=1))
    expect_error(validate_rank(A,1,1,1))
    expect_error(validate_rank(A,pred,0,0))
    expect_error(validate_rank(A,pred,c(0,0),1))
    expect_error(validate_rank(A,pred,-1,1))
    expect_error(validate_rank(A,pred,1,1,cuts=list(1:2)))
    expect_error(validate_rank(A,pred,1,1,cuts=list(3)))
    A[1] <- NA
    expect_error(validate_rank(A,pred,1,1))
})

test_that("reduced-rank regression profile includes residual variation outside the design", {
    set.seed(87)
    X <- matrix(rnorm(60),20,3)
    W <- cbind(1,rnorm(20))
    Y <- X %*% matrix(rnorm(12),3,4) + W %*% matrix(rnorm(8),2,4) + rnorm(80)
    pred <- X %*% matrix(rnorm(12),3,4)
    v <- validate_rank(Y,pred,c(0,1,3),1,design=X,nuisance=W)
    null <- lm.fit(W,Y)
    full <- lm.fit(cbind(W,X),Y)
    d <- svd(full$fitted.values-null$fitted.values,nu=0,nv=0)$d
    expect_equal(v$rss_lower,c(sum(null$residuals^2),sum(null$residuals^2)-d[1]^2,
                               sum(full$residuals^2)))
    shifted <- W %*% matrix(rnorm(8),2,4)
    v2 <- validate_rank(Y+shifted,pred+shifted,c(0,1,3),1,design=X,nuisance=W)
    expect_equal(v2$log_e,v$log_e)
    expect_lte(validate_rank(Y,pred,1,1,design=cbind(X,X),nuisance=W)$rss_lower,
               v$rss_lower[2]+1e-8)
    expect_error(validate_rank(Y,pred,1,1,design=t(X)))
    expect_error(validate_rank(Y,pred,1,1,nuisance=1))
})

test_that("CP bounds use the largest tail across cuts without counting a cut twice", {
    y <- array(10*diag(4),rep(2L,4L))
    cuts <- list(1L,2L,3L,4L,1:2,c(1,3),c(1,4),3:4)
    v <- validate_rank(y,y,0:4,1,FALSE,cuts=cuts)
    expect_equal(v$rss_lower,100*(4:0))
    expect_equal(v$log_e,50*(4:0))
    expect_equal(validate_rank(y,y,2,1,FALSE,cuts=list(1L))$rss_lower,0)
    expect_error(validate_rank(y,y,1,1,design=diag(2)))
})
