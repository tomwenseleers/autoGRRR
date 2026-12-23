test_that("thin fits retain adjusted predictions on both fitting paths", {
  set.seed(2031)
  n <- 48L
  w <- matrix(rnorm(n), n, 1)
  x <- cbind(one = rnorm(n) + w[, 1], two = rnorm(n))
  y <- outer(w[, 1], 1:4) + outer(x[, 1], -3:0) + matrix(rnorm(4*n), n)
  for (arg in list(list(), list(scale_Y = TRUE), list(ridge_c = .2),
                   list(row_intercept = TRUE), list(sparse = "predictors"),
                   list(offset = .5), list(column_intercept = FALSE))) {
    run <- function(save) {
      set.seed(72)
      do.call(grrr, c(list(Y = y, X = x, W = w, ncores = 1L,
                          dispersion = 1, materialize = save), arg))
    }
    small <- run(FALSE)
    full <- run(TRUE)
    expect_null(small$eta)
    expect_null(full$W_train)
    expect_equal(small$k, full$k)
    for (sh in c(FALSE, TRUE)) {
      pr <- predict(small, type = "link", shrink = sh)
      same <- predict(small, newdata = x, W_new = w, type = "link",
                      offset_new = arg$offset, shrink = sh,
                      row_intercept_new = small$beta_row)
      expect_equal(unname(pr), unname(predict(full, type = "link", shrink = sh)),
                   tolerance = 1e-7)
      expect_equal(unname(pr), unname(same), tolerance = 1e-7)
    }
  }
  ysp <- Matrix::Matrix(round(y), sparse = TRUE)
  thin <- grda(ysp, x, W = w, ncores = 1)
  expect_null(thin$eta)
  expect_equal(unname(predict(thin)), unname(predict(thin, x, W_new = w)),
               tolerance = 1e-7)
  expect_error(predict(thin, x, W_new = w[-1,, drop = FALSE]), "W_new")
  expect_error(predict(thin, x, W_new = w, offset_new = 1:3), "offset_new")
})

test_that("rank deficient and null conditioning designs have compatible shapes", {
  set.seed(317)
  x <- cbind(z = rnorm(33), z2 = rnorm(33))
  x <- cbind(x, twice = 2*x[,1])
  y <- matrix(rnorm(33*4),33,4)
  for (w in list(matrix(0,33,1),matrix(1,33,1),cbind(x[,2],2*x[,2]))) {
    for (intercept in c(FALSE,TRUE)) for (offset in list(NULL,0)) {
      m <- grrr(y,x,W=w,column_intercept=intercept,materialize=FALSE,
                dispersion=1e6,offset=offset,ncores=1)
      expect_identical(m$k, 0L)
      expect_identical(dim(m$C_std), c(3L,0L))
      expect_identical(dim(m$Gamma), c(4L,ncol(w)))
      expect_equal(unname(predict(m)),unname(predict(m,x,W_new=w)),
                   tolerance=1e-7)
    }
  }
})

test_that("invalid search arguments are caught before optimisation", {
  x <- matrix(seq(-2,2,length.out=12),12,1)
  y <- outer(x[,1],c(1,2))
  for (v in list(-1, NA_real_, Inf, c(1,2), 1.1)) {
    expect_error(grrr(y,x,max_rank=v), "max_rank")
    expect_error(grrr(y,x,anchors=v), "anchors")
    expect_error(grrr(y,x,sweeps=v), "sweeps")
    expect_error(grrr(y,x,cycles=v), "cycles")
    expect_error(grrr(y,x,null_draws=v), "null_draws")
  }
  expect_error(grrr(y,x,tol=Inf), "tol")
  expect_error(grrr(y,x,materialize="TRUE"), "materialize")
  expect_error(grrr(y,x,trials=1:2), "trials")
  expect_error(grrr(y,x,init=list(C=matrix(0,2,1),V=matrix(1,2,1))), "init")
})
