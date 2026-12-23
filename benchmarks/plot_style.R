# Vector figures at manuscript size. All coordinates and summaries come
# from the benchmark tables. Run from the repository root.
ink <- "#173347"
muted <- "#466170"
line <- "#C6D3DA"
pale <- "#E4ECEE"
teal <- "#007569"
amber <- "#B75117"
blue <- "#2565A3"
plum <- "#80518C"
new_figure <- function(name, width=6.48, height=4.2) {
    dir.create(fig,recursive=TRUE,showWarnings=FALSE)
    grDevices::pdf(file.path(fig,paste0(name,".pdf")),width=width,height=height,
                   family="Helvetica",pointsize=9,useDingbats=FALSE,
                   colormodel="srgb",version="1.4",bg="white",title=name)
    grDevices::dev.control(displaylist="enable")
    par(bg="white",oma=c(.15,.15,.25,.15),font=1,fg=ink,col=ink,col.axis=muted,
        col.lab=ink,col.main=ink,cex=1,lend=1,las=1,tck=-.017,bty="n",
        xaxs="i",yaxs="i",mgp=c(1.7,.28,0),cex.axis=.89,cex.lab=.94)
}
heading <- function(id,label) {
    mtext(paste0(id,"   ",label),side=3,line=.72,adj=0,cex=1.07,font=2,col=ink)
}
axes <- function(xat,yat,xlab="",ylab="",xl=xat,yl=yat,grid="y") {
    if (grepl("y",grid)) abline(h=yat,col=pale,lwd=.8)
    if (grepl("x",grid)) abline(v=xat,col=pale,lwd=.8)
    axis(1,xat,xl,col=line,col.ticks=muted)
    axis(2,yat,yl,col=line,col.ticks=muted)
    title(xlab=xlab,ylab=ylab)
}
read_table <- function(x) read.csv(file.path("benchmarks","results",paste0(x,".csv")),
                                   check.names=FALSE,stringsAsFactors=FALSE)

finish_figure <- function(pkg,stem) {
    plot <- recordPlot()
    dim <- dev.size("in")
    invisible(dev.off())
    dest <- file.path(pkg,"man","figures")
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    grDevices::png(file.path(dest,paste0(stem,".png")),
        width=dim[1],height=dim[2],units="in",res=220,pointsize=9,
        bg="white",type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
    replayPlot(plot)
    invisible(dev.off())
    # Keep the installed vignette and the website figure identical.
    art <- file.path(pkg,"vignettes","figures")
    dir.create(art,recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(file.path(dest,paste0(stem,".png")),art,overwrite=TRUE))
}
