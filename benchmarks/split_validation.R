# Conditional power with an independently estimated prediction.
# Run from the repository root. Each call tests two rank caps, 0 and 1.
# All hypotheses, weights, validation variance and caps are fixed in advance.
suppressPackageStartupMessages(library(autoGRRR))
nrep <- 400L
unit <- function(v) v / sqrt(sum(v^2))
design <- qr.Q(qr(outer(1:30,1:3,function(i,j) cos(pi*(i-.5)*j/30))))
direction <- outer(design[,1], unit(sin(1:4)))
stopifnot(abs(sum(direction^2)-1) < 1e-10)
measure <- function(i, strength, averages) {
    set.seed(917000L+i)
    mu <- strength*direction
    train <- mu + rnorm(length(mu))/sqrt(averages)
    check <- rnorm(length(mu))
    fit <- grrr(train, design, column_intercept=FALSE, scale_X=FALSE,
                max_rank=1, dispersion=1/averages, ncores=1)
    pred <- predict(fit, type="response")
    stopifnot(identical(dim(mu),dim(pred)),length(check)==120L)
    # Null replicate and aligned replicate couple the noise only for precision
    # of comparisons. There is one family of two tests per scenario.
    score <- function(z,unknown) {
        v <- validate_rank(z, pred, 0:1, dispersion=1, unknown_scale=unknown,
                           design=design, control="FWER")
        stopifnot(all(v$confirmed==(v$log_e>=log(40))),
                  v$log_e[1]>=v$log_e[2]-1e-9)
        v$confirmed
    }
    null <- array(check,dim(mu))
    known <- score(mu+null,FALSE)
    free <- score(mu+null,TRUE)
    a <- score(null,FALSE)
    b <- score(null,TRUE)
    c(fitted=fit$k,known=known[1L],free=free[1L],
      false_known=known[2L],false_free=free[2L],
      absent_known=any(a),absent_free=any(b))
}
grid <- expand.grid(averages=c(1,16),strength=c(0,3,5,8,12))
for (g in seq_len(nrow(grid))) {
    z <- vapply(seq_len(nrep),measure,numeric(7),
                strength=grid$strength[g],averages=grid$averages[g])
    if(g==1L) out <- matrix(0L,nrow(grid),nrow(z),dimnames=list(NULL,rownames(z)))
    out[g,] <- rowSums(z)
    cat(grid$averages[g],grid$strength[g],out[g,],"\n")
}
stopifnot(all(out[,"false_known"]<=out[,"known"]),
          all(out[,"false_free"]<=out[,"free"]),
          all(out[,"free"]<=out[,"known"]),max(out[,5:7])<.10*nrep)
dir.create("benchmarks/results",recursive=TRUE,showWarnings=FALSE)
write.csv(cbind(grid,nrep,out),"benchmarks/results/split_validation.csv",row.names=FALSE)
