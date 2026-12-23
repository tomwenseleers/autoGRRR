ev_one <- function(family, y, full, reduced, disp=1, estimated=FALSE,
                   size=NULL, trials=1, null="auto") {
    obj <- list(k=1L, family=family, dispersion=disp,theta=size,
                theta_estimated=estimated,
                dispersion_method=if (estimated) "pilot" else "fixed")
    Y <- matrix(y,ncol=1)
    .ev_validate(obj,Y,full,function(i) full-reduced,dim(Y),
                 trials,.05,"FWER",NULL,null,NULL,NULL,matrix_response=TRUE)
}

test_that("simple log ratios match independent reference densities", {
    count <- c(0,1,7,3)
    a <- c(.1,.3,1.4,1.8)
    b <- c(-1,.03,.7,1)
    for (family in list(poisson(), MASS::negative.binomial(2.4))) {
        score <- function(z) if (family$family=="poisson") {
            sum(dpois(count,exp(z),log=TRUE))
        } else sum(dnbinom(count,2.4,mu=exp(z),log=TRUE))
        u <- ev_one(family,count,a,b,size=2.4)
        expect_equal(u$logLR,score(a)-score(b))
        expect_equal(u$gain,2*u$log_e)
    }
    for (link in c("logit","probit","cloglog","cauchit")) {
        f <- binomial(link)
        ll <- function(e) sum(dbinom(count,10,f$linkinv(e),log=TRUE))
        u <- ev_one(f,count/10,a,b,trials=10)
        expect_equal(u$log_e,ll(a)-ll(b))
    }
    expect_equal(ev_one(binomial(),0,0,500)$log_e,500-log(2))
    expect_equal(ev_one(poisson(),1,0,-800)$log_e,799)
    u <- ev_one(poisson("identity"),1,1,-1)
    expect_true(is.na(u$confirmed))
    expect_match(u$reason,"invalid")
    u <- ev_one(quasipoisson(),count,a,b)
    expect_true(is.na(u$confirmed))
    expect_true(is.finite(u$gain))
    expect_error(ev_one(quasipoisson(),count,a,b,null="fixed"))
    expect_error(ev_one(binomial(),.3,1,2))
    expect_error(ev_one(binomial(),1,1,2,trials=.5))
    expect_error(ev_one(poisson(),1,1,2,trials=2))
    expect_error(ev_one(poisson(),1.1,1,2))
    expect_error(ev_one(poisson(),NA_real_,1,2))
    expect_error(ev_one(poisson(),Inf,1,2))
    expect_error(ev_one(Gamma(),0,1,2))
    expect_error(ev_one(gaussian(),2,1,2,estimated=TRUE,null="fixed"))
})

test_that("continuous-family profile bounds dominate candidate likelihoods", {
    y <- c(.1,2,.8,4)
    a <- log(y + c(.1,-.2,.3,-1))
    b <- c(0,.1,.2,.3)
    for (f in list(Gamma("log"),inverse.gaussian("log"))) {
        ll <- function(z,phi) {
            if (f$family=="Gamma") return(sum(dgamma(y,1/phi,scale=exp(z)*phi,log=TRUE)))
            sum(-log(2*pi*phi*y^3)/2-(y-exp(z))^2/(2*phi*exp(2*z)*y))
        }
        u <- ev_one(f,y,a,b,.6)
        expect_equal(u$log_e,ll(a,.6)-ll(b,.6))
        v <- ev_one(f,y,a,b,.6,TRUE)
        den <- optimize(function(x) ll(b,exp(x)),c(-10,10),maximum=TRUE,tol=1e-10)$objective
        expect_lte(v$log_e,ll(a,.6)-den+1e-10)
        if (f$family=="inverse.gaussian") expect_equal(v$log_e,ll(a,.6)-den)
        expect_equal(ev_one(f,y,a,log(y),.6,TRUE)$e_value,0,tolerance=1e-9)
    }
})

test_that("the unknown NB2 size bound includes the whole continuum and both tails", {
    y <- c(0,3,7,8,2,37)
    a <- log(y+.3)
    b <- log(c(.1,1,4,2,8,21))
    f <- MASS::negative.binomial(1.7)
    v <- ev_one(f,y,a,b,size=1.7,estimated=TRUE)
    expect_equal(v$null,"size")
    expect_error(ev_one(f,y,a,b,size=1.7,estimated=TRUE,null="fixed"))
    expect_equal(v$log_e,ev_one(f,y,a,b,size=1.7,null="size")$log_e)
    num <- sum(dnbinom(y,1.7,mu=exp(a),log=TRUE))
    cand <- function(t) sum(dnbinom(y,t,mu=exp(b),log=TRUE))
    upper <- num-v$log_e
    grid <- c(10^seq(-9,9,length.out=317),Inf)
    expect_gte(upper,max(vapply(grid,cand,numeric(1)))-1e-10)
    expect_gte(upper,optimize(cand,c(.001,50),maximum=TRUE)$objective-1e-10)
    expect_lte(upper,sum(dpois(y,y,log=TRUE))+1e-10)
    bound <- .ev_nb_upper(y,exp(b),c(1,1,1,2,2,2),b,"log")
    expect_gte(bound, upper-1e-10)
    expect_equal(.ev_nb_upper(c(0,0),c(.1,.1),NULL,log(c(.1,.1)),"log"),0)
})

test_that("a binomial deletion with an unrestricted intercept is valid at every null mean", {
    # All 64 outcomes, including the two with no finite intercept MLE.
    mat <- as.matrix(expand.grid(rep(list(0:1),6)))
    t <- c(-2,-1,-.5,.5,1,2)
    num <- drop(mat %*% t) - sum(log1p(exp(t)))
    obj <- list(k=1L, family=binomial(), dispersion=1)
    eval_one <- function(i) {
        z <- .ev_validate(obj, matrix(mat[i,],3), t, function(j) t, c(3,2),
                  1, .05, "FWER", NULL, "subspace", NULL,
                  matrix(1,6),matrix_response=TRUE)
        c(log_e=z$log_e, yes=z$confirmed)
    }
    fit <- t(vapply(seq_len(nrow(mat)),eval_one,numeric(2)))
    p <- rowMeans(mat)
    den <- rowSums(matrix(dbinom(mat,1,p,log=TRUE),nrow(mat)))
    expect_equal(fit[,1], num-den, tolerance=1e-8,ignore_attr=TRUE)
    for (pi0 in c(0,.01,.17,.5,.89,1)) {
        mass <- apply(dbinom(mat,1,pi0),1,prod)
        expect_lte(sum(mass*exp(fit[,1])),1+1e-12)
        expect_lte(sum(mass*fit[,2]),.05)
    }
    singular <- .ev_count_max(mat[7,],t,cbind(1,t,2*t),1,"binomial",1)
    expect_true(singular$fallback)
    expect_equal(singular$upper,0)
    separated <- .ev_count_max(as.numeric(t>0),rep(0,6),matrix(t),1,"binomial",1)
    expect_equal(separated$upper,0,tolerance=1e-9)
    expect_true(separated$fallback)
})

test_that("count profiles cover full affine spaces, grouped trials and offsets", {
    n <- 37L
    j <- seq_len(n)
    x <- sin(j)
    z <- cos(j)
    X <- cbind(1,x,z)
    off <- .1*sin(j/4)
    d <- outer(1:n,1:3,function(i,j) cos(i*j/3))
    # Two remaining amplitudes and a nuisance column must be fit jointly.
    for (fam in list(poisson(),binomial(),MASS::negative.binomial(2.5))) {
        id <- if (fam$family=="poisson") "poisson" else
            if (fam$family=="binomial") "binomial" else "nb"
        w <- if (id=="binomial") 4+j%%3 else rep(1,n)
        y <- if (id=="binomial") (j%%5)/w else j%%6
        ll <- function(eta) {
            switch(id, poisson=sum(dpois(y,exp(eta),log=TRUE)),
                binomial=sum(dbinom(round(w*y),w,plogis(eta),log=TRUE)),
                nb=sum(dnbinom(y,2.5,mu=exp(eta),log=TRUE)))
        }
        ref <- optim(rep(0,3),function(b) -ll(off+X%*%b),
                     method="BFGS",control=list(reltol=1e-13))
        sol <- .ev_count_max(y,off+2*x-z,X,w,id,2.5)
        expect_false(sol$fallback)
        expect_gte(sol$upper,-ref$value-1e-9)
        expect_equal(sol$upper,-ref$value,tolerance=1e-8)
        obj <- list(k=3L,family=fam,dispersion=1,theta=2.5)
        D <- cbind(d[,1],x,z)
        out <- .ev_validate(obj,matrix(y),off+rowSums(D),function(i)D[,i],
                        c(n,1),matrix(w),.05,"FWER",NULL,"subspace",NULL,matrix(1,n))
        expect_equal(out$log_e[1],ll(off+rowSums(D))+ref$value,tolerance=1e-8)
        expect_true(all(out$log_e<=out$gain/2+1e-9))
        expect_true(all(is.na(out$logLR)))
    }
})

test_that("conditioning and free amplitudes use the same multinomial measure", {
    set.seed(804)
    Y <- matrix(sample(0:6,56,replace=TRUE),14,4)
    Y[1,] <- 0
    Y[3,2] <- NA
    Y[5,1] <- NA
    t <- matrix(rnorm(56),14)
    d <- matrix(rnorm(56),14)
    a <- matrix(rnorm(56),14)
    obj <- list(k=2L,family=poisson(),dispersion=1)
    test <- function(shift)
        .ev_validate(obj,Y,t+d+a+shift,function(i) c(list(d,a)[[i]]),
            dim(Y),1,.05,"FDR",NULL,"subspace",NULL,NULL,row_effect=TRUE,
            matrix_response=TRUE)
    ll <- function(b) sum(vapply(seq_len(14),function(i) {
        keep <- !is.na(Y[i,])
        dmultinom(Y[i,keep],prob=exp(b[i,keep]),log=TRUE)
    },numeric(1)))
    ref <- optimize(function(u) ll(t+u*a),c(-10,10),
                    maximum=TRUE,tol=1e-9)$objective
    sol <- test(0)
    expect_equal(sol$log_e[1],ll(t+d+a)-ref,tolerance=1e-8)
    expect_equal(test((-6:7)*10)$log_e,sol$log_e,tolerance=1e-7)
    expect_true(all(sol$method=="row totals + profile"))
    Y[!is.na(Y)] <- 0
    expect_equal(test(0)$log_e,c(0,0))
})

test_that("unknown NB2 size and nuisance amplitudes are bounded simultaneously", {
    y <- c(0,1,0,20,7,9,2,12,5,4,0,1)
    z <- rep(c(-1,1),6)
    off <- log(c(2,1.3,1.9,3,7,9,3,4,6,1,20,.02))
    h <- .ev_nb_space(y,off,matrix(z),rep(2,12))
    expect_false(h$fallback)
    sat <- sum(dpois(y,y,log=TRUE))
    expect_lt(h$upper,sat)
    ref <- function(size) optimize(function(b)
        sum(dnbinom(y,size=size,mu=exp(off+b*z),log=TRUE)),
        c(-20,20),maximum=TRUE,tol=1e-9)$objective
    sizes <- c(10^seq(-9,9,length.out=67L),Inf)
    expect_gte(h$upper, max(vapply(sizes,ref,numeric(1)))-1e-8)
    same <- .ev_nb_space(y,off,matrix(z),rep(2,12),rep(1:2,each=6))
    expect_gte(same$upper,h$upper-1e-9)
    obj <- list(k=2L,family=MASS::negative.binomial(2),dispersion=1,
                theta=2,theta_estimated=TRUE)
    eta <- log1p(y)
    u <- .ev_validate(obj,matrix(y),eta,function(i)
        if (i==1) eta-off-z else z,c(12,1),NULL,.05,"FWER",NULL,"subspace",
        NULL,NULL)
    expect_equal(u$log_e[1],sum(dnbinom(y,2,mu=exp(eta),log=TRUE))-h$upper,
                 tolerance=1e-8)
    expect_equal(u$method[1],"size + profile")
})

test_that("heteroscedastic Gaussian subspace relaxation bounds every common slope", {
    y <- matrix(sin(1:80),20)
    x <- seq(-1,1,length.out=20)
    D <- cbind(c(y),rep(x,4))
    obj <- list(k=2L,family=gaussian(),phi_vec=1:4,dispersion_method="pilot",
                dispersion_mode="column")
    z <- .ev_validate(obj,y,rowSums(D),function(i) D[,i],dim(y),NULL,
               .05,"FWER",NULL,"subspace",NULL,matrix(1,length(y)),matrix_response=TRUE)
    residual <- resid(lm(y ~ x))
    s <- matrix(rep(sqrt(colMeans(residual^2)),each=20),20)
    num <- sum(dnorm(y,rowSums(D),rep(sqrt(1:4),each=20),log=TRUE))
    den <- sum(dnorm(y,y-residual,s,log=TRUE))
    expect_equal(z$log_e[1],num-den,tolerance=1e-8)
    expect_equal(z$method[1],"column projections")
})

test_that("a separated binomial stratum cannot certify a finite maximiser by round-off", {
    # Two groups of four cells, each with two trials. In the first group
    # the fitted success rate is one half. In the other it tends to zero.
    a <- c(1,-1,1,-1,-1,1,-1,1)
    y <- c(1,0,0,0,0,0,0,1)
    for (mul in c(1, 1-2*.Machine$double.eps)) {
        z <- .ev_count_max(y, 2.25*mul*a, cbind(2.25*mul*a,1),
                           rep(2,8), "binomial", 1)
        oracle <- sum(stats::dbinom(2*y[a>0], 2, .5, log=TRUE))
        expect_true(z$fallback)
        expect_gte(z$upper,oracle)
        expect_equal(z$upper,0)
    }
})
