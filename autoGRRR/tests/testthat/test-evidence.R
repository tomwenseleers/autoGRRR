test_that("the two decision rules implement their weighted log thresholds", {
    b <- .ev_choices(.05, "FWER", NULL, 3L)
    d <- .ev_choices(.05, "FDR", NULL, 3L)
    e <- c(120, 35, .001)
    expect_identical(.ev_decide(log(e), b)$confirmed, c(TRUE,FALSE,FALSE))
    z <- .ev_decide(log(e), d)
    expect_identical(z$confirmed, c(TRUE,TRUE,FALSE))
    expect_equal(z$adjusted, c(3/120, 3/(35*2), 1))
    w <- .ev_choices(.05, "fdr", c(.6,.2,.2), 3L)
    expect_equal(.ev_decide(log(c(30,90,1)), w)$adjusted, c(1/36,1/36,1))
    z <- .ev_decide(c(10000,-10000,NA_real_), b)
    expect_identical(z$confirmed, c(TRUE,FALSE,NA))
    expect_equal(z$p_value, c(0,1,NA))
    expect_equal(.ev_decide(log(c(50,NA,NA)), b)$confirmed, c(FALSE,NA,NA))
    expect_equal(nrow(.ev_decide(numeric(),.ev_choices(.05,"FDR",NULL,0))), 0)
    expect_error(.ev_choices(.05,"fdr",c(.3,.4),2L))
    expect_error(.ev_choices(.05,"fdr",c(-1,2),2L))
    expect_error(.ev_choices(1,"FWER",NULL,2L))
    expect_error(.ev_choices(.05,"BH",NULL,2L))
})

test_that("enumeration checks FWER and FDR under dependent true nulls", {
    # Under a complete null, each Bernoulli test may depend on every outcome.
    p <- c(.02,.04,.05,.89)
    E <- rbind(c(50,0,0), c(0,25,0), c(0,0,20), c(0,0,0))
    expect_equal(colSums(p * E), rep(1,3))
    for (mode in c("FWER","FDR")) {
        plan <- .ev_choices(.05,mode,c(.5,.3,.2),3)
        reject <- function(e) .ev_decide(log(e),plan)$confirmed
        expect_lte(sum(p * apply(E,1,function(e) any(reject(e)))), .05)
    }
    # The last hypothesis is false. Each true e-value is used on one
    # outcome only and has expectation one. Both may be tested with no
    # independence restriction. The FDR step-up rule has strictly more power.
    w <- c(.3,.5,.2)
    p <- c(.029,.049,.922)
    E <- rbind(c(1/p[1],0,1e4),c(0,1/p[2],1e4),c(0,0,1e4))
    rates <- function(mode) {
        plan <- .ev_choices(.05,mode,w,3)
        t(apply(E,1,function(e) {
            R <- .ev_decide(log(e),plan)$confirmed
            V <- sum(R[1:2])
            c(V > 0, V / max(1,sum(R)))
        }))
    }
    expect_lte(sum(p*rates("FWER")[,1]), .05)
    expect_equal(sum(p*rates("FDR")[,2]), .039)
    expect_gt(sum(p*rates("FDR")[,1]), .05)
})

test_that("Gaussian scale, weighted projection and certified null agree with direct densities", {
    set.seed(78)
    D <- matrix(rnorm(36),12,3)
    y <- matrix(rowSums(D) + rnorm(12),4,3)
    y[c(2,7)] <- NA
    ok <- is.finite(c(y))
    phi <- rep(c(1,3,2),each=4)
    h <- list(k=3L,family=gaussian(),phi_vec=c(1,3,2),dispersion_method="fixed")
    run <- function(null, nuisance=NULL, b=NULL) {
        .ev_validate(h,y,rowSums(D),function(i) D[,i],dim(y),NULL,.05,
                     "FWER",NULL,null,b,nuisance,matrix_response=TRUE)
    }
    alt <- sum(dnorm(y[ok],rowSums(D)[ok],sqrt(phi[ok]),log=TRUE))
    red <- rowSums(D[,-1])[ok]
    den <- sum(dnorm(y[ok],red,sqrt(phi[ok]),log=TRUE))
    expect_equal(run("auto")$log_e[1], alt-den)
    expect_equal(run("bound",b=rep(den,3))$log_e, rep(alt-den,3))
    expect_equal(run("bound",b=rep(Inf,3))$e_value, rep(0,3))
    expect_error(run("bound",b=den))
    expect_error(run("fixed",b=rep(den,3)))
    U <- cbind(1,seq_len(12))
    L <- stats::lm.wfit(cbind(D[ok,-1],U[ok,]), y[ok], 1/phi[ok])
    den2 <- sum(dnorm(y[ok],L$fitted.values,sqrt(phi[ok]),log=TRUE))
    expect_equal(run("subspace",U)$log_e[1],alt-den2)
    expect_lte(run("subspace",U)$log_e[1],alt-den)
    expect_lte(run("subspace",cbind(U,U))$log_e[1],alt-den2)
    h$dispersion_method <- "pilot"
    expect_error(run("fixed"))
    sig2 <- mean((y[ok]-red)^2/phi[ok])
    den3 <- sum(dnorm(y[ok],red,sqrt(phi[ok]*sig2),log=TRUE))
    expect_equal(run("auto")$log_e[1], alt-den3)
    expect_true(all(is.na(run("auto")$logLR)))
    h$dispersion_mode <- "column"
    z <- run("subspace")
    expect_true(all(z$log_e <= run("auto")$log_e + 1e-8))
    expect_true(all(z$method %in% c("column projections", "saturated")))
    sig2 <- tapply((y[ok]-red)^2, col(y)[ok], mean)
    den4 <- sum(dnorm(y[ok],red,sqrt(sig2[col(y)[ok]]),log=TRUE))
    expect_equal(run("auto")$log_e[1], alt-den4)
    expect_lte(alt-den4,alt-den3)
})

test_that("row conditioning removes each unknown intercept despite missing cells", {
    y <- matrix(c(9,NA,4,0,0,3,2,7,5),3)
    f <- list(k=1L, family=poisson(), dispersion=1, dispersion_method="fixed")
    eta <- matrix(log(1:9),3)
    delta <- matrix(seq(-1,1,length.out=9),3)
    calc <- function(add=0, null="auto") {
        .ev_validate(f,y,eta+add,function(i) c(delta),dim(y),NULL,.05,
                    "FWER",NULL,null,NULL,NULL,row_effect=TRUE,matrix_response=TRUE)
    }
    ll <- function(e) sum(vapply(1:3,function(i) {
        observed <- !is.na(y[i,])
        dmultinom(y[i,observed],prob=exp(e[i,observed]),log=TRUE)
    },numeric(1)))
    expect_equal(calc()$log_e,ll(eta)-ll(eta-delta))
    expect_equal(calc(c(93,-15,2))$log_e,calc()$log_e)
    expect_error(calc(null="fixed"))
    f$family <- gaussian()
    f$phi_vec <- c(1,2,4)
    shift <- c(10,-20,2)
    expect_equal(calc(shift)$log_e,calc()$log_e)
    res <- function(e) sum(vapply(1:3,function(i) {
        r <- y[i,]-e[i,]
        mu <- weighted.mean(r,1/f$phi_vec,na.rm=TRUE)
        sum((r-mu)^2/f$phi_vec,na.rm=TRUE)
    },numeric(1)))
    expect_equal(calc()$log_e,(res(eta-delta)-res(eta))/2)
    f$dispersion_method <- "pilot"
    n <- sum(!is.na(y))-3
    expect_equal(calc()$log_e,(n*(1+log(res(eta-delta)/n))-res(eta))/2)
    f$dispersion_mode <- "column"
    expect_true(is.na(calc()$confirmed))
    expect_error(calc(null="conditional"))
})
