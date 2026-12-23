# Predict mRNA from microRNA in the supplied, prefiltered mixOmics breast.TCGA split.
# From the repository root, Rscript --vanilla benchmarks/breast_expression.R [cache-directory]
suppressPackageStartupMessages(library(autoGRRR))
args <- commandArgs(TRUE)
cache <- if (length(args)) args[1] else file.path(tempdir(),"autoGRRR")
out <- file.path("benchmarks","results")
fig <- file.path("autoGRRR-paper","source","figures")
for (d in c(cache,out,fig)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
file <- file.path(cache,"breast.TCGA.rda")
url <- "https://raw.githubusercontent.com/mixOmicsTeam/mixOmics/6e148b5912fe8f4da73e8cc0413c0c3e9638589f/data/breast.TCGA.rda"
if (!file.exists(file)) {
    options(timeout=max(getOption("timeout"),600))
    temp <- tempfile(tmpdir=cache)
    download.file(url,temp,mode="wb")
    stopifnot(file.rename(temp,file))
}
if (tools::md5sum(file) != "3910a4e4c17072f14c563716a2d22e12")
    stop("Data version differs from the paper. Verify the source and version.")
load(file)
write_table <- function(x,stem) write.csv(x,file.path(out,paste0("breast_expression_",stem,".csv")),row.names=FALSE)

tr <- breast.TCGA$data.train
te <- breast.TCGA$data.test
x <- as.matrix(tr$mirna)
y <- as.matrix(tr$mrna)
u <- as.matrix(te$mirna)
v <- as.matrix(te$mrna)
stopifnot(nrow(x)==150L,nrow(u)==70L,ncol(x)==184L,ncol(y)==200L,
          identical(rownames(x),rownames(y)),identical(rownames(u),rownames(v)),
          identical(colnames(x),colnames(u)),identical(colnames(y),colnames(v)),
          !length(intersect(rownames(x),rownames(u))),all(is.finite(c(x,y,u,v))))

# A full-rank multi-response ridge competitor, tuned using training data alone.
# The same centring and variance standardisation are fitted within each fold.
path <- 10^seq(-3,3,by=.25)
ridge <- function(x,y,u,path) {
    W <- scale(x)
    Z <- scale(u,center=attr(W,"scaled:center"),scale=attr(W,"scaled:scale"))
    B <- scale(y,scale=FALSE)
    s <- svd(W)
    xu <- Z %*% s$v
    uy <- crossprod(s$u,B)
    lapply(path,function(a) {
        fit <- xu %*% ((s$d/(s$d^2+nrow(W)*a))*uy)
        sweep(fit,2,colMeans(y),"+")
    })
}
set.seed(941)
fold <- sample(rep(1:5,length.out=nrow(y)))
cv <- sapply(1:5,function(h) {
    fit <- ridge(x[fold!=h,],y[fold!=h,],x[fold==h,],path)
    vapply(fit,function(z) mean((y[fold==h,]-z)^2),numeric(1))
})
a <- path[which.min(rowMeans(cv))]
write_table(data.frame(lambda=path,train_mse=rowMeans(cv),selected=path==a),"ridge")
# An additional sensitivity analysis uses the same five training folds
# to tune each reduced-rank procedure. Its ridge parameter has a different
# meaning for sparse coordinates and for the spectral estimator.
tune <- function(type) {
    grid <- if (isFALSE(type)) 10^seq(-2,2,by=.5) else c(0,.01,.1,.25,.5,1,2,4)
    cv <- sapply(1:5,function(h) vapply(grid,function(a) {
        set.seed(165)
        fit <- grrr(y[fold!=h,],x[fold!=h,],sparse=type,max_rank=24L,
                    ic="prediction",ridge_c=a,ncores=1)
        mean((y[fold==h,]-predict(fit,newdata=x[fold==h,]))^2)
    },numeric(1)))
    i <- which.min(rowMeans(cv))
    write_table(data.frame(ridge_c=grid,train_mse=rowMeans(cv),selected=seq_along(grid)==i),
                if (isFALSE(type)) "dense_cv" else "sparse_cv")
    grid[i]
}
sparse_c <- tune("predictors")
dense_c <- tune(FALSE)
cat("Tuned sparse and dense ridge_c",sparse_c,dense_c,"\n")
fit_one <- function(type="predictors",ic="prediction",cap=6L,ridge=.5) {
    set.seed(165)
    grrr(y,x,sparse=type,max_rank=cap,ic=ic,ridge_c=ridge,ncores=1)
}
fits <- list(Sparse=fit_one(),Both=fit_one("both"),
             Detection=fit_one(ic="support"),Dense=fit_one(FALSE),
             Cap12=fit_one(cap=12L),Cap24=fit_one(cap=24L),
             SparseCV=fit_one(cap=24L,ridge=sparse_c),DenseCV=fit_one(FALSE,cap=24L,ridge=dense_c))
base <- matrix(colMeans(y),nrow(v),ncol(v),byrow=TRUE)
pred <- c(list(Mean=base,Ridge=ridge(x,y,u,a)[[1]]),
          lapply(fits,predict,newdata=u))
# Check that a training-row prediction reconstructed through the public
# interface is numerically the stored training prediction for every fit.
for (z in fits) {
    stopifnot(max(abs(predict(z)-predict(z,newdata=x)))<1e-6)
}
k <- c(0,NA,vapply(fits,function(f) f$k,numeric(1)))
used <- c(0,ncol(x),vapply(fits,function(f) sum(rowSums(abs(f$C))>0),numeric(1)))
loss <- vapply(pred,function(m) rowSums((v-m)^2),numeric(nrow(v)))
stopifnot(all(is.finite(loss)))
group <- droplevels(factor(te$subtype))
within <- function(z) {
    w <- z
    for (i in split(seq_len(nrow(z)),group)) w[i,] <- sweep(z[i,],2,colMeans(z[i,]),"-")
    w
}
# The within-subtype diagnostic centres both observed and predicted values
# descriptively on test data. These centres are never used to fit a model.
V0 <- within(v)
r2w <- vapply(pred,function(m) 1-sum((V0-within(m))^2)/sum(V0^2),numeric(1))
# Resample whole tumour rows, preserving all response correlations. We
# condition on the trained fits, the supplied panels and the discovery split.
set.seed(942)
boot <- replicate(2000L, {
    i <- sample.int(nrow(v),replace=TRUE)
    1-colSums(loss[i,])/sum(loss[i,"Mean"])
})
q <- t(apply(boot,1,quantile,c(.025,.975)))
summary <- data.frame(method=names(pred),rank=unname(k),predictors=unname(used),
       rmse=sqrt(colMeans(loss)/ncol(v)),r2=1-colSums(loss)/sum(loss[,"Mean"]),
       lo=q[,1],hi=q[,2],r2_within=r2w)
write_table(summary,"prediction")
cat("Relative ridge penalty from 5-fold CV:",a,"\n")
print(summary,digits=4)
print(quantile(boot["Sparse",]-boot["Ridge",],c(.025,.5,.975)))
write_table(data.frame(metric="Sparse minus ridge R-squared",
            estimate=summary["Sparse","r2"]-summary["Ridge","r2"],
            low=quantile(boot["Sparse",]-boot["Ridge",],.025),
            high=quantile(boot["Sparse",]-boot["Ridge",],.975)),"difference")
# Coefficients and gene rankings use training observations only.
f <- fits$Sparse
b <- coef(f)
# Signed deletion gains with the fitted coefficients fixed on the supplied test panel. The scale
# is the fitted common variance. Correlated genes preclude a literal
# independent-cell interpretation of the likelihood-ratio decisions.
gains <- validate_axes(f,v,u)[,c("axis","gain")]
gains$dispersion <- f$dispersion
gains$delta_sse <- gains$gain*f$dispersion
gains$delta_r2 <- gains$delta_sse/sum(loss[,"Mean"])
gains$deleted_r2 <- summary["Sparse","r2"]-gains$delta_r2
write_table(gains,"deletion")
print(gains)
check_pred <- predict(f,newdata=u)
for (h in seq_len(f$k)) {
    f0 <- f
    f0$V_scaled[,h] <- 0
    direct <- sum((v-predict(f0,newdata=u))^2)-sum((v-check_pred)^2)
    stopifnot(abs(direct-gains$delta_sse[h])<1e-6)
}
impact <- sqrt(rowSums((b*apply(x,2,sd))^2))
ix <- order(impact,decreasing=TRUE)
write_table(data.frame(miRNA=colnames(x)[ix],influence=impact[ix],
        n_axes=rowSums(abs(f$C)>0)[ix]),"predictors")
mu <- predict(f)
g <- data.frame(gene=colnames(y),train_signal=apply(mu,2,sd),
             R2=1-colSums((v-pred$Sparse)^2)/colSums((v-base)^2),
             R2_within=1-colSums((V0-within(pred$Sparse))^2)/colSums(V0^2),
             cor=vapply(seq_len(ncol(v)),function(j) cor(v[,j],pred$Sparse[,j]),numeric(1)))
write_table(g[order(-g$train_signal),],"genes")
print(head(g[order(-g$train_signal),],12))
# Variation of out-of-sample performance by subtype, using the same
# training gene means as reference for each subgroup.
strata <- do.call(rbind,lapply(levels(group),function(h) {
    i <- which(group==h)
    data.frame(subtype=h,n=length(i),method=names(pred),
               R2=1-colSums(loss[i,])/sum(loss[i,"Mean"]))
}))
print(strata[strata$method %in% c("Ridge","Sparse"),])
write_table(strata,"strata")
if (file.exists("benchmarks/plot_breast_expression.R")) source("benchmarks/plot_breast_expression.R")
