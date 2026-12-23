test_that("sparse Gaussian coordinate updates honour the choice of variables in R and C++", {
  set.seed(671)
  x <- qr.Q(qr(matrix(rnorm(56 * 8), 56, 8))) * sqrt(56)
  v <- c(4,2,0,-3,0,0,1.3,0)
  c0 <- c(1.7,-1,rep(0,6))
  y <- outer(drop(x %*% c0),v) + matrix(rnorm(56 * 8,sd=.08),56)
  y[2,2] <- NA
  for (sp in c("predictors","responses","both")) {
    run <- function(compiled) {
      set.seed(100)
      grrr(y,x,column_intercept=FALSE,dispersion=1,compiled=compiled,
           ncores=1,sparse=sp,max_rank=1,ridge_c=.02,sweeps=6)
    }
    native <- run(TRUE)
    reference <- run(FALSE)
    expect_equal(reference$k, 1)
    expect_equal(native$k, 1)
    if (sp != "responses") {
      expect_equal(which(drop(reference$C)!=0), c(1L,2L))
      expect_identical(reference$C != 0, native$C != 0)
    }
    if (sp != "predictors") {
      expect_equal(which(drop(reference$V)!=0), which(v!=0))
      expect_identical(reference$V != 0, native$V != 0)
    }
    expect_equal(predict(native), predict(reference), tolerance=1e-5)
    expect_true(all(diff(reference$trace$gic) <= 1e-8))
  }
})

test_that("the R NB2 fallback scores each fitted response using its own size", {
  set.seed(205)
  x <- matrix(rnorm(50*2),50)
  mu <- exp(1 + outer(x[,1], seq(-.65,.65,length.out=5L)))
  y <- matrix(rnbinom(length(mu),mu=mu,size=rep(c(2,5,3,7,10),each=50)),50)
  f <- grrr(y,x,family=grrr_nb(),dispersion_mode="column",compiled=FALSE,
            max_rank=1,ncores=1,sweeps=4)
  m <- predict(f)
  expected <- sum(vapply(seq_len(ncol(y)),function(j) {
    th <- f$theta_vec[j]
    sum(2 * (dnbinom(y[,j],size=th,mu=y[,j],log=TRUE) -
             dnbinom(y[,j],size=th,mu=m[,j],log=TRUE)))
  },0.0))
  expect_equal(f$loss,expected,tolerance=1e-7)
  expect_true(all(is.finite(f$theta_vec) & f$theta_vec>0))
  expect_true(all(diff(f$trace$gic)<=1e-8))
})
