# Run after prediction_geometry.R, fungal_reserves.R and split_validation.R.
source("benchmarks/plot_style.R")
fig <- file.path("autoGRRR-paper","source","figures")
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
d <- read_table("prediction_geometry")
new_figure("predictor-variation",height=2.74)
layout(matrix(c(1,2),1), widths=c(.87,1.13))
par(mar=c(3.35,3.8,2.4,.65))
plot.new()
plot.window(c(.36,2.65),c(-.06,4.29))
axes(1:2,0:4,ylab="Magnitude",xl=c("First predictor","Second predictor"),grid="")
segments(1:2-.11,0,1:2-.11,c(4,1),col=blue,lwd=2)
points(1:2-.11,c(4,1),pch=16,cex=1.16,col=blue)
segments(1:2+.11,0,1:2+.11,c(.4,1),col=amber,lwd=2)
points(1:2+.11,c(.4,1),pch=17,cex=1.16,col=amber)
text(1.075,3.8,"Coefficient",col=blue,adj=0,cex=.93)
text(c(1.08,1.08),c(2.77,2.33),c("Coefficient times","predictor SD"),col=amber,adj=0,cex=.93)
arrows(1.3,2.05,1.13,.77,col=amber,length=.062)
heading("A","At a first predictor SD of 0.1")
par(mar=c(3.35,4.5,2.4,1.25))
plot.new()
plot.window(log10(c(.04,1.04)),log10(c(.02,20)))
ix <- c(.05,.1,.25,.5,1)
iy <- c(.04,.1,.25,1,4,16)
axes(log10(ix),log10(iy),"Standard deviation of first predictor","Squared prediction error",
     xl=c("0.05","0.1","0.25","0.5","1"),yl=as.character(iy))
abline(v=log10(.25),col=muted,lty=3)
lines(log10(d$sd1),log10(d$first),col=blue,lwd=1.85)
lines(log10(d$sd1),log10(d$second),col=amber,lwd=1.85)
sel <- c(which.min(abs(d$sd1-.05)),sapply(c(.075,.1,.15,.2,.25,.4,.6,.8,1),
                                         function(i) which.min(abs(d$sd1-i))))
points(log10(d$sd1[sel]),log10(d$optimum[sel]),pch=21,bg="white",lwd=1.3,cex=.9)
text(log10(.048),.17,"Keep first",adj=0,col=blue,cex=.95)
text(log10(.21),.89,"Keep second",adj=0,col=amber,cex=.95)
legend("bottomright","Fitted optimum",bty="n",cex=.88,pch=21,pt.lwd=1.3,
       text.col=ink,inset=c(.016,.006))
heading("B","Which predictor should we keep?")
finish_figure("autoGRRR","predictor-variation")

a <- read_table("fungal_reserves_folds")
p <- a[a$method=="Prevalence",]
r <- a[a$method=="Regression",]
stopifnot(identical(p$fold,r$fold))
g <- read_table("fungal_reserves_deletion")
g$change <- 500*g$gain/g$cells # half a gain is the log likelihood difference
new_figure("fungi",height=4.26)
layout(matrix(c(1,2,3,3),2,byrow=TRUE),heights=c(1,.96))
par(mar=c(2.83,3.65,2.45,1.32))
plot.new()
plot.window(c(.166,.242),c(.52,5.55))
axes(seq(.17,.23,.02),1:5,"Mean log loss per observation","Held-out fold",
     yl=5:1,grid="")
segments(r$logloss,5:1,p$logloss,5:1,col=line,lwd=2)
points(r$logloss,5:1,pch=16,cex=1.07,col=teal)
points(p$logloss,5:1,pch=17,cex=1.07,col=muted)
text(.226,1,"Baseline",col=muted,adj=1,cex=.82)
text(.176,5,"Model",col=teal,adj=0,cex=.82)
heading("A","Prediction on new reserves")
par(mar=c(2.83,2.12,2.45,1.3))
plot.new()
plot.window(c(.475,.901),c(.52,5.55))
axes(seq(.5,.9,.1),1:5,"Area under the ROC curve",yl=5:1,grid="")
for (i in seq_len(5L)) {
    segments(c(.5,p$pooled_auc[i]),6-i,c(r$mean_species_auc[i],r$pooled_auc[i]),6-i,
             col=line,lwd=1.9)
}
points(c(rep(.5,5),p$pooled_auc),rep(5:1,2),pch=17,col=muted,cex=.97)
points(c(r$mean_species_auc,r$pooled_auc),rep(5:1,2),pch=16,col=teal,cex=1.03)
text(c(.561,.832),5.45,c("Within species","Pooled"),cex=.82,col=ink)
heading("B","Discrimination depends on pooling")
par(mar=c(3.55,3.65,2.55,1.32))
plot.new()
plot.window(c(.53,7.47),c(-7.3,18.3))
axes(1:7,c(-5,0,5,10,15),"Axis in the fitted model for each fold","Gain per 1,000")
abline(h=0,col=muted,lwd=1)
xg <- g$axis + .094*(g$fold-3)
segments(xg,0,xg,g$change,col=ifelse(g$change>=0,teal,amber),lwd=1.15)
points(xg,g$change,pch=ifelse(g$change>=0,16,17),col=ifelse(g$change>=0,teal,amber),cex=.88)
legend("topright",c("Deletion hurts prediction","Deletion helps prediction"),pch=c(16,17),
       col=c(teal,amber),text.col=ink,cex=.86,bty="o",inset=c(.015,.003),bg="white",box.col=NA)
heading("C","Contribution to held-out log likelihood")
finish_figure("autoGRRR","fungi")

d <- read_table("split_validation")
new_figure("validation-design",height=2.72)
layout(matrix(1:2,1))
for (a in c(1,16)) {
    par(mar=c(3.33,if(a==1) 3.75 else 2.96,2.32,1))
    e <- d[d$averages==a,]
    plot.new()
    plot.window(c(-.3,12.4),c(-4,106))
    axes(e$strength,seq(0,100,25),"Signal norm",if(a==1) "Replicates (%)" else "")
    m <- cbind(e$fitted,e$known,e$free)/e$nrep*100
    matlines(e$strength,m,type="l",lty=c(3,1,2),lwd=c(1.5,1.7,1.5),col=c(muted,teal,amber))
    matpoints(e$strength,m,pch=c(1,16,2),cex=c(1.25,.78,1.04),col=c(muted,teal,amber))
    legend("bottomright",
           c("Rank one fitted","Known variance","Free variance"),lty=c(3,1,2),
           pch=c(1,16,2),col=c(muted,teal,amber),cex=.86,lwd=1.4,text.col=ink,
           bty="n",inset=c(-.008,.02))
    if (a==1) heading("A","One training response matrix") else
        heading("B","Mean of 16 training matrices")
}
finish_figure("autoGRRR","validation-design")
