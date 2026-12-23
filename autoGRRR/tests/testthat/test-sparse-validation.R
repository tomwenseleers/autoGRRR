test_that("a separated component cannot erase evidence on disjoint supports", {
    # Under H_j the j-th probability is fixed. Other unrestricted
    # logits may diverge, attaining likelihood supremum one in the limit.
    m <- 5L
    p0 <- c(.008,.008,.0001,.0001,.0001)
    p1 <- c(.5,.5,.999,.999,.999)
    z <- diag(qlogis(p1) - qlogis(p0))
    fit <- list(k=m, family=binomial(), dispersion=1, dispersion_method="fixed")
    mat <- as.matrix(expand.grid(rep(list(0:1),m)))
    check <- function(y) {
        num <- sum(dbinom(y,1,p1,log=TRUE))
        ref <- num-dbinom(y,1,p0,log=TRUE)
        fun <- function(rule) .ev_validate(fit,matrix(y),qlogis(p1),
            function(i) z[,i],c(m,1L),1,.05,rule,NULL,"subspace",NULL,NULL)
        b <- fun("FWER")
        d <- fun("FDR")
        fail <- abs(b$log_e-ref)>1e-10 | abs(d$log_e-ref)>1e-10 |
                b$method!="partial saturation" | b$confirmed!=(exp(ref)>=100)
        e <- sort(exp(ref),decreasing=TRUE)
        k <- max(c(0L,which(e*seq_len(m)>=100)))
        c(all(!fail),all(d$confirmed==(exp(ref)>=100/k)),sum(b$confirmed),sum(d$confirmed))
    }
    out <- t(apply(mat,1,check))
    expect_true(all(out[,1:2]==1))
    expect_equal(unname(out[nrow(out),3:4]),c(3,5))
})

test_that("only exactly fixed cells or complete conditional rows are held fixed", {
    z <- matrix(c(0,0,1,1))
    a <- c(-2,.4,.1,.3)
    y <- c(4,2,0,0)
    h <- .ev_count_max(y,a,z,1,"poisson",1)
    expect_true(h$fallback && h$partial)
    expect_equal(h$upper,sum(dpois(y[1:2],exp(a[1:2]),log=TRUE)))
    size <- c(.6,2,2,1.3)
    nb <- .ev_count_max(y,a,z,1,"nb",size)
    expect_equal(nb$upper,sum(dnbinom(y[1:2],size[1:2],mu=exp(a[1:2]),log=TRUE)))
    t <- .ev_nb_space(y,a,z,size)
    expect_true(t$partial)
    ref <- function(b) sum(dnbinom(y[1:2],b,mu=exp(a[1:2]),log=TRUE))
    expect_gte(t$upper,max(vapply(10^(-9:9),ref,numeric(1)))-1e-8)
    expect_lt(t$upper,sum(dpois(y,y,log=TRUE)))
    w <- c(4,5,6,7)
    b <- .ev_count_max(y/w,a,z,w,"binomial",1)
    expect_equal(b$upper,sum(dbinom(y[1:2],w[1:2],plogis(a[1:2]),log=TRUE)))
    # A multinomial probability can move when any cell in its row changes.
    # Row 2 has a nonzero common shift. In row 1 one design entry is zero.
    row <- c(2,1,2,1)
    J <- matrix(c(3,0,3,1e-100))
    r <- .ev_count_max(c(4,2,1,0),a,J,1,"poisson",1,row)
    expect_true(r$fallback && r$partial)
    expect_equal(r$upper, .ev_cond(a[c(1,3)],c(4,1),c(2,2)))
    d <- cbind(z,z)
    g <- .ev_gauss_project(c(2,3,4,5),d,4L)
    expect_equal(g$r,c(2,3,0,0))
    expect_true(g$fallback && g$partial)
    # Tiny coefficients are free. The limiting success rate can be one.
    q <- .ev_count_max(c(1,1),c(-5,-5),matrix(c(0,1e-120)),1,"binomial",1)
    expect_equal(q$upper, log(plogis(-5)))
})
