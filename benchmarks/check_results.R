# Check the archived tables and the manuscript summaries. No data downloads.
res_dir <- "benchmarks/results"

d1a <- read.csv(file.path(res_dir, "sim_snr_sweep.csv"))
d1b <- read.csv(file.path(res_dir, "sim_edf_grid.csv"))
d1c <- read.csv(file.path(res_dir, "sim_qgt_n_sparse.csv"))
d2a <- read.csv(file.path(res_dir, "eco_mite.csv"))
d2b <- read.csv(file.path(res_dir, "eco_fungi.csv"))
d2c <- read.csv(file.path(res_dir, "eco_microbiome.csv"))
d3a <- read.csv(file.path(res_dir, "genomics_tcga.csv"))
d3b <- read.csv(file.path(res_dir, "genomics_liver.csv"))
d3c <- read.csv(file.path(res_dir, "sparse_scaling.csv"))
d3d <- read.csv(file.path(res_dir, "openmp_scaling.csv"))

# 1A. Small supplementary comparison with shrinkage only in the prediction arm
stopifnot(all(d1a$exact[d1a$s0 == 0] == 1))
for (s in unique(d1a$s0[d1a$s0 > 0])) {
  sub <- d1a[d1a$s0 == s, ]
  pred_mse <- sub$test_mse[sub$method == "GRDA prediction"]
  stopifnot(pred_mse <= min(sub$test_mse) + 1e-12)
}

# 1B: Strong signals and nulls in the nine model settings
stopifnot(all(d1b$null_exact == 1))
stopifnot(all(d1b$sig_exact==1))

# 1C: Compare the sparse and oracle-rank procedures for the simulated signals
for (a in unique(d1c$amp)) {
  sub <- d1c[d1c$amp == a, ]
  r_grda <- sub$test_r2[sub$method == "grrr (sparse X)"]
  r_spls <- sub$test_r2[sub$method == "mixOmics::spls (oracle k=3)"]
  stopifnot(r_grda > r_spls + 0.10)
  stopifnot(sub$exact[sub$method == "grrr (sparse X)"] == 1)
}

# 2A: Mite NB2 faster & higher held-out NB2 LL than gllvm
t_g <- d2a$fit_time_s[d2a$method == "autoGRRR NB2 (col theta)"]
t_gl <- d2a$fit_time_s[d2a$method == "gllvm NB2 (RR 1..4 AIC)"]
ll_g <- d2a$cv_nb_ll_gain[d2a$method == "autoGRRR NB2 (col theta)"]
ll_gl <- d2a$cv_nb_ll_gain[d2a$method == "gllvm NB2 (RR 1..4 AIC)"]
stopifnot(t_g < t_gl / 5, ll_g > ll_gl)

# 2B: Fungi Bernoulli faster, higher AUC & lower logloss than fixed-rank gllvm
f_g <- d2b[d2b$method == "autoGRRR Bernoulli-logit", ]
f_gl <- d2b[d2b$method == "gllvm Binomial (fixed single k)", ]
stopifnot(f_g$fit_time_s < f_gl$fit_time_s / 2,
          f_g$test_auc > f_gl$test_auc,
          f_g$test_logloss < f_gl$test_logloss)

# 3A. Original four comparators at fixed settings, separate from the tuned ridge comparison
stopifnot(d3a$test_mrna_r2[d3a$method == "grrr (sparse miRNA)"] == max(d3a$test_mrna_r2))
stopifnot(d3a$test_subtype_5nn[d3a$method == "grrr (bi-sparse)"] == max(d3a$test_subtype_5nn))

# 3B: Liver shrinkage improves CV R2
stopifnot(d3b$cv_gene_r2[d3b$method == "autoGRRR Corr. RDA (shrunk)"] >
          d3b$cv_gene_r2[d3b$method == "autoGRRR Corr. RDA (raw)"] + 0.04)

# 3C: Sparse 50,000 x 10,000 recovers exact k = 3 in < 3 s
r500 <- d3c[d3c$shape == "50000x10000", ]
stopifnot(r500$k_cov == 3L, r500$k_cor == 3L, r500$time_cov_s < 3.0, r500$time_cor_s < 3.0)

# 3D: OpenMP 8-thread speedup >= 4x across all 3 EDFs, identical k = 3
stopifnot(all(d3d$k_hat == 3L))
stopifnot(all(d3d$speedup[d3d$ncores == 8L] >= 4.0))

# Recompute the published summaries from the independent validation tables.
load_result <- function(name) {
    d <- read.csv(file.path("benchmarks","results",paste0(name,".csv")),
                  stringsAsFactors=FALSE)
    stopifnot(nrow(d)>0L,!anyDuplicated(names(d)))
    d
}
close_value <- function(x,y,tol=1e-5) {
    stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),
              all(is.finite(y)),all(abs(x-y)<=tol))
}
v <- load_result("split_validation")
stopifnot(nrow(v)==10L, all(table(v$averages,v$strength)==1L),
          all(v$nrep==400L),all(v$free<=v$known),all(v$known<=v$fitted),
          all(v$false_known==0L),all(v$false_free==0L),
          all(v$absent_known>=0 & v$absent_known<=v$nrep),
          all(v$absent_free>=0 & v$absent_free<=v$absent_known))
signals <- v[v$strength==5,]
signals <- signals[order(signals$averages),]
stopifnot(nrow(signals)==2L,identical(signals$averages,c(1L,16L)))
close_value(as.vector(as.matrix(signals[,c("fitted","known","free")])),c(350,400,288,382,269,373),0)

d <- load_result("prediction_geometry")
stopifnot(nrow(d)>=196L,all(d$rank==1L),all(d$first==1))
close_value(d$second,16*d$sd1^2)
close_value(d$optimum,pmin(d$first,d$second))
x <- load_result("rank_and_shrinkage")
stopifnot(nrow(x)==21L,all(table(x$strength,x$method)==1L),all(x$n==400),
          all(x$count>=0 & x$count<=x$n),all(x$difference_se>=0))
close_value(x$shrink_gain,x$raw-x$shrunk)
b <- x[x$method=="Prediction",]
close_value(x$raw_minus_prediction,x$raw-b$raw[match(x$strength,b$strength)])
idx <- order(match(x$method,c("Prediction","Analytic","Wishart")),x$strength)
z <- x[idx,]
z <- z[z$strength %in% c(.85,1.15,1.5),]
close_value(z$count,c(0,194,399,0,37,363,124,379,399),0)
close_value(z$raw,c(.05016,.05250,.04609,.05074,.05735,.04809,.05134,.04923,.04615))
close_value(z$shrunk,c(.04190,.04233,.03886,.04671,.04947,.04086,.03581,.03761,.03883))
o <- load_result("orthogonal_calibration")
stopifnot(all(o$N==10000L),all(o$df==30),all(o$draws==199L))
close_value(o$rate,o$reject/o$N)
close_value(o$rate[match(c("known","uncorrected","studentised"),o$method)],c(.0481,.1133,.0482))
for (i in seq_len(nrow(o))) {
    close_value(as.numeric(binom.test(o$reject[i],o$N[i])$conf.int),c(o$lower[i],o$upper[i]))
}
breast <- load_result("breast_expression_prediction")
rownames(breast) <- breast$method
stopifnot(nrow(breast)==10L,all(breast$lo<=breast$r2),all(breast$hi>=breast$r2),
          breast["Sparse","predictors"]==127L,breast["Sparse","rank"]==6L,
          all(breast[c("Cap12","Cap24"),"rank"]==8L))
close_value(breast$r2,1-(breast$rmse/breast["Mean","rmse"])^2)
close_value(breast[c("Sparse","Ridge","Cap12","Cap24","DenseCV","SparseCV"),"r2"],
            c(.24855,.28841,.23005,.23005,.26741,.20878))
dif <- load_result("breast_expression_difference")
close_value(dif$estimate,breast["Sparse","r2"]-breast["Ridge","r2"])
close_value(c(dif$low,dif$high),c(-.06399,-.01877))
del <- load_result("breast_expression_deletion")
close_value(del$delta_sse,del$dispersion*del$gain)
close_value(del$delta_r2,del$delta_sse/(70*200*breast["Mean","rmse"]^2))
close_value(del$deleted_r2,breast["Sparse","r2"]-del$delta_r2)
stopifnot(identical(del$axis[del$gain<0],5:6))
genes <- load_result("breast_expression_genes")
stopifnot(nrow(genes)==200L,all(diff(genes$train_signal)<=0))
stopifnot(nrow(load_result("breast_expression_predictors"))==184L)
for (name in c("sparse_cv","dense_cv","ridge")) {
    grid <- load_result(paste0("breast_expression_",name))
    stopifnot(sum(grid$selected)==1L,which(grid$selected)==which.min(grid$train_mse))
}
f <- load_result("fungal_reserves_folds")
a <- f[f$method=="Regression",]
b <- f[f$method=="Prevalence",]
stopifnot(identical(a$fold,b$fold),nrow(a)==5L,sum(a$reserves)==53L,
          sum(a$testing)==1666L,all(a$training+a$testing==1666L),
          all(a$rank==7L),all(a$logloss < b$logloss),all(a$species==b$species))
fold_means <- function(x) colMeans(x[,c("logloss","pooled_auc","mean_species_auc")])
close_value(fold_means(a),c(.19438,.85000,.70630),6e-5)
close_value(fold_means(b),c(.20865,.80881,.5),6e-5)
del <- load_result("fungal_reserves_deletion")
stopifnot(nrow(del)==35L,all(table(del$fold,del$axis)==1L),
          all(del$gain[del$axis<=2]>0),sum(del$gain[del$axis==7]<0)==3)
d <- load_result("discriminant_srbct")
close_value(d$cv_acc_pct[1:3],c(98.18,91.30,100),.01)
arctic <- load_result("coda_arctic_microbiome")
panels <- load_result("coda_arctic_folds")
methods <- c("coda", "coda_sp", "off", "clr", "cac", "null")
stopifnot(nrow(panels)==30L,all(table(panels$fold,panels$method)==1L),
          all(is.finite(panels$jsd)),all(is.finite(panels$bray_curtis)))
for (i in seq_along(methods)) {
    part <- panels[panels$method==methods[i],]
    stopifnot(identical(part$fold,1:5),sum(part$held_out)==56L,
              identical(part$n_taxa,c(911L,927L,927L,937L,944L)))
    close_value(arctic$cv_jsd[i],mean(part$jsd))
    close_value(arctic$cv_bray_curtis[i],mean(part$bray_curtis))
}
close_value(arctic$cv_jsd,c(.12502,.14676,.12264,.14470,.11370,.19573))
message("Regression, variance, molecular and reserve summaries agree with the archived tables.")
