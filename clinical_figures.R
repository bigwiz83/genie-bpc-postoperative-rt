source("RT_start_analysis.R")
g <- score(diagnosis$ca_pros_clin_gscore)
pattern <- diagnosis$ca_pros_clin_gpattern2
gg <- ifelse(g <= 6,1,ifelse(g==8,4,ifelse(g>=9,5,NA)))
gg[which(g==7 & pattern=="Primary pattern 3 secondary pattern 4")] <- 2
gg[which(g==7 & pattern=="Primary pattern 4 secondary pattern 3")] <- 3
cn <- ifelse(grepl("^N[01]",diagnosis$ca_clin_n_stage), substr(diagnosis$ca_clin_n_stage,1,2),"Unknown")
ct <- ifelse(grepl("^T[0-4]",diagnosis$ca_clin_t_stage), substr(diagnosis$ca_clin_t_stage,1,2),"Unknown")
cohort$gg <- ifelse(is.na(gg),"Unknown",as.character(gg))
cohort$ct <- ct
cohort$cn <- cn
clinical <- do.call(rbind,lapply(names(groups(cohort)),function(label) {
  d <- groups(cohort)[[label]]
  levels_count <- function(x, lv) vapply(lv,function(v)sum(x==v),integer(1))
  data.frame(group=label, variable=c("Age at diagnosis","Pre-RT PSA","Diagnosis to RT",
    paste("Grade group",c(1:5,"unknown")), paste("cT",c(1:4,"unknown")),paste("cN",c(0:1,"unknown"))),
    value=c(sapply(list(d$age_per_10_years*10,d$psa,d$earliest_rt_start_days),function(x){
      q <- quartiles(x); sprintf("%.1f [%.1f-%.1f]",q[2],q[1],q[3])
    }),levels_count(d$gg,c(as.character(1:5),"Unknown")), levels_count(d$ct,c(paste0("T",1:4),"Unknown")),
    levels_count(d$cn,c("N0","N1","Unknown"))))
}))
save_table(clinical,"Clinical_details")
save_table(data.frame(records=nrow(gnrh),with_stop=sum(is.finite(gnrh$end)),same_day=sum(gnrh$start==gnrh$end,na.rm=TRUE)), "GnRH_duration")
fig <- "figures"
dir.create(fig, showWarnings=FALSE)
output <- function(name, w,h,draw) {
  pdf(file.path(fig,paste0(name,".pdf")),width=w,height=h,useDingbats=FALSE)
  draw(); dev.off()
  png(file.path(fig,paste0(name,".png")),width=w,height=h,units="in",res=320,bg="white")
  draw(); dev.off()
  tiff(file.path(fig,paste0(name,".tif")),width=w,height=h,units="in",res=1200,
       compression="lzw",bg="white",type="cairo")
  draw(); dev.off()
}
flow <- function(){
  par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i")
  plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  yy <- c(.86,.62,.38,.14)
  titles <- c("Specimen-based comparison cohort","Prostate/pelvic RT initiated","Postoperative RT cohort","Primary Cox model")
  details <- c("502 patients  |  204 MFS events","193 patients","140 patients  |  64 MFS events","134 patients  |  60 MFS events")
  exclusions <- c("309 without qualifying RT","53 without a qualifying\ndated prostate excision*","6 without a clinical\nGleason score")
  for(i in 1:4){
    y <- yy[i]; rect(.035,y-.083,.60,y+.083,col=if(i==3) "#E5EFF2" else "#F7F9FA",border="#3B5664",lwd=1.1)
    text(.06,y+.026,titles[i],adj=0,font=2,cex=.95)
    text(.06,y-.035,details[i],adj=0,cex=.87)
    if(i<4){
      arrows(.31,y-.085,.31,yy[i+1]+.087,length=.067,col="#48616B",lwd=1.2)
      segments(.31,y-.12,.625,y-.12,col="#798991",lwd=1)
      text(.64,y-.12,exclusions[i],adj=c(0,.5),cex=.80)
    }
  }
}
output("Fig1_Cohort",7.2,4.55,flow)
classes <- levels(cohort$category)
stopifnot(identical(classes,c("No panel alteration","Non-truncating only","Truncating")))
kfits <- lapply(split(cohort,cohort$category),function(d)survfit(Surv(follow_up_days,event)~1,d,conf.type="log-log"))
risk <- t(vapply(kfits,function(f)summary(f,times=(0:5)*365.25,extend=TRUE)$n.risk,numeric(6)))
stopifnot(all(risk[,1]==c(114,9,17)),all(risk[,6]==c(40,3,5)))
save_table(data.frame(class=rownames(risk),risk,check.names=FALSE),"KM_risk_0_to_5_years")
km_plot <- function(){
  par(family="sans",oma=c(.1,0,0,0))
  layout(matrix(c(1,2),2,1),heights=c(3.9,1.25))
  palette <- c("#244D74","#48816C","#B44726"); linespec <- c(1,3,2)
  par(mar=c(3.0,6.1,.85,1.15),xaxs="i",yaxs="i",las=1)
  plot.new();plot.window(xlim=c(-.04,5.04),ylim=c(0,1.02))
  abline(h=seq(0,1,.25),col="#E0E4E7",lwd=.7)
  axis(1,0:5,lwd=0,lwd.ticks=.7);axis(2,seq(0,1,.25),paste0(seq(0,100,25),"%"),lwd=0,lwd.ticks=.7)
  box(bty="l",lwd=.8);mtext("Metastasis-free survival",2,line=3.9,las=0,cex=1.03)
  mtext("Years from postoperative RT initiation",1,line=2.0,cex=.98)
  for (i in seq_along(kfits)){
    f <- kfits[[i]]
    # Follow each curve through the last moment with >=5 participants still observed.
    last <- min(5*365.25, max(f$time[f$n.risk>=5]))
    use <- f$time<=last
    if (any(f$time[use]==last & (f$n.risk[use]-f$n.event[use]-f$n.censor[use])<5)) {
      use <- f$time < last
    }
    tt <- c(0,f$time[use],last)/365.25; ss <- c(1,f$surv[use],tail(c(1,f$surv[use]),1))
    lines(tt,ss,type="s",col=palette[i],lty=linespec[i],lwd=2.8)
    cc <- use & f$n.censor>0
    points(f$time[cc]/365.25,f$surv[cc],pch=3,cex=.36,col=palette[i])
  }
  rect(.12,.035,4.62,.35,col="white",border=NA)
  text(.48,.31,"Class",adj=0,font=2,cex=.79)
  columns <- c(2.42,3.90)
  text(columns,.31,c("2-year MFS","5-year MFS"),font=2,cex=.79)
  for (i in seq_along(kfits)) {
    y <- .31 - i*.073
    segments(.18,y,.40,y,col=palette[i],lty=linespec[i],lwd=2.4)
    text(.48,y,classes[i],adj=0,cex=.77)
    est <- summary(kfits[[i]],times=c(2,5)*365.25)
    label <- sprintf("%.1f (%.1f\u2013%.1f)",100*est$surv,100*est$lower,100*est$upper)
    text(columns,y,label,cex=.77)
  }
  par(mar=c(.3,6.1,.1,1.15),xaxs="i",yaxs="i")
  plot.new();plot.window(xlim=c(-.04,5.04),ylim=c(.45,4.55))
  mtext("Number at risk",side=2,at=4.0,line=.05,las=1,cex=.85,font=2)
  for(i in 1:3){
     mtext(c("No alteration","Non-truncating","Truncating")[i],2,at=4-i,line=1.1,las=1,cex=.79)
     text(0:5,4-i,risk[i,],cex=.86,xpd=NA)
  }
}
output("Fig2_MFS",7.2,5.65,km_plot)

logrank <- survdiff(Surv(follow_up_days,event) ~ category, cohort)
print(pchisq(logrank$chisq,length(logrank$n)-1,lower.tail=FALSE))
