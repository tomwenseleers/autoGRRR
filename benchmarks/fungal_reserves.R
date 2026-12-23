# Predict occurrence on entire held-out forest reserves (Abrego et al., 2022).
# From the repository root, Rscript --vanilla benchmarks/fungal_reserves.R [cache-directory]
suppressPackageStartupMessages(library(autoGRRR))
args <- commandArgs(TRUE)
cache <- if (length(args)) args[1] else file.path(tempdir(),"autoGRRR")
out <- file.path("benchmarks","results")
fig <- file.path("autoGRRR-paper","source","figures")
for (d in c(cache,out,fig)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
file <- file.path(cache,"fungi.RData")
url <- "https://raw.githubusercontent.com/cran/gllvm/9c0fd00ac87b399daad1b29bd7985bf1f6a4ec44/data/fungi.RData"
if (!file.exists(file)) {
    options(timeout=max(getOption("timeout"),600))
    temp <- tempfile(tmpdir=cache)
    download.file(url,temp,mode="wb")
    stopifnot(file.rename(temp,file))
}
if (tools::md5sum(file) != "2f8906852ab747a908c0dad52ecc0e25")
    stop("Data version differs from the paper. Verify the source and version.")
load(file)
write_table <- function(x,stem) write.csv(x,file.path(out,paste0("fungal_reserves_",stem,".csv")),row.names=FALSE)

X <- as.data.frame(fungi$X)
keep <- complete.cases(X[,c("DBH.CM","AVERDP","CONNECT10","TEMPR","PRECIP","log.AREA","RESERVE")])
W <- X[keep,]
y <- 1*(as.matrix(fungi$Y)[keep,]>0)
x <- model.matrix(~DBH.CM + AVERDP + I(AVERDP^2) + CONNECT10 + TEMPR + PRECIP + log.AREA,W)[,-1]
id <- as.character(W$RESERVE)
groups <- sort(unique(id),method="radix")
stopifnot(length(groups)==53L,nrow(y)==1666L,all(is.finite(y)))
set.seed(5062)
fold <- sample(rep(1:5,length.out=length(groups)))[match(id,groups)]
auc <- function(y,p) {
    y <- c(y)
    m <- sum(y)
    n <- length(y)-m
    if (!m || !n) return(NA_real_)
    (sum(rank(c(p))[y==1])-m*(m+1)/2)/(n*m)
}
result <- list()
axes <- list()
for (h in 1:5) {
    tr <- which(fold!=h)
    te <- which(fold==h)
    stopifnot(!length(intersect(id[tr],id[te])))
    keep_sp <- colSums(y[tr,])>=10L
    train <- y[tr,keep_sp,drop=FALSE]
    test <- y[te,keep_sp,drop=FALSE]
    # The design has seven columns. Fit the full rank range each time.
    fit <- grrr(train,x[tr,],family=binomial(),ic="prediction",max_rank=ncol(x),ncores=2L)
    score <- predict(fit,newdata=x[te,],type="link")
    # Assays on neighbouring logs and different taxa can be correlated.
    # Record only predictive gains, with no independent-cell significance claim.
    a <- validate_axes(fit,test,x[te,])
    if (nrow(a)) axes[[h]] <- data.frame(fold=h,axis=a$axis,gain=a$gain,cells=length(test))
    pred <- list(Prevalence=matrix((colSums(train)+.5)/(length(tr)+1),
                                   nrow(test),ncol(test),byrow=TRUE),
                 Regression=plogis(score))
    result[[h]] <- do.call(rbind,lapply(names(pred),function(method) {
        p <- pred[[method]]
        within_auc <- vapply(seq_len(ncol(test)),function(j) auc(test[,j],p[,j]),numeric(1))
        l <- if (method=="Regression") {
            mean(pmax(0,score)-test*score+log1p(exp(-abs(score))))
        } else -mean(dbinom(test,1,p,log=TRUE))
        data.frame(fold=h,method=method,training=length(tr),testing=length(te),
                   reserves=length(unique(id[te])),species=ncol(test),rank=if(method=="Regression") fit$k else 0L,
                   logloss=l,pooled_auc=auc(test,p),mean_species_auc=mean(within_auc,na.rm=TRUE),
                   evaluable=sum(!is.na(within_auc)))
    }))
    print(result[[h]])
}
res <- do.call(rbind,result)
write_table(res,"folds")
write_table(do.call(rbind,axes),"deletion")
print(aggregate(cbind(logloss,pooled_auc,mean_species_auc)~method,res,mean))
stopifnot(sum(res$reserves[res$method=="Regression"])==53L,all(is.finite(res$logloss)))
