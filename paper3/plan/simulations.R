#!/usr/bin/env Rscript
# Simulations behind section 10 of the statistics plan, run on 2026-12-23 before any RNA read of the 24 species was counted.
# Run in this folder (it reads counts24.csv and writes sim_*.csv); it takes long. Needs R with lme4.
suppressMessages({library(lme4); library(parallel)})
d <- read.csv("counts24.csv",check.names=FALSE); d$short <- d$le15+d$`16_30`; d$long <- d$`31_51`
rate <- ifelse(d$group=="plant",.64,.78)
ct <- glmerControl(optimizer="bobyqa",calc.derivs=FALSE)
q <- function(e) suppressWarnings(suppressMessages(tryCatch(e,error=function(e)NULL)))
lr <- function(x,y) if(is.null(x)||is.null(y)) NA else pchisq(max(0,2*(logLik(x)-logLik(y))),1,lower.tail=FALSE)
one <- function(i,pa,pp,sd,share){
  L <- setNames(rnorm(11,0,sd*sqrt(share)),unique(d$lineage)); pl <- d$group=="plant"
  n <- pmax(rbinom(24,d$n,rate),0); ok <- n>0
  y <- rbinom(24,n,plogis(ifelse(pl,qlogis(pp),qlogis(pa))+L[d$lineage]+rnorm(24,0,sd*sqrt(1-share))))
  z <- data.frame(y,n,k=factor(d$group),l=factor(d$lineage),s=factor(1:24))[ok,]; p <- z$y/z$n
  a1<-q(glmer(cbind(y,n-y)~k+(1|s),z,binomial,control=ct)); a0<-q(glmer(cbind(y,n-y)~1+(1|s),z,binomial,control=ct))
  b1<-q(glmer(cbind(y,n-y)~k+(1|l)+(1|s),z,binomial,control=ct)); b0<-q(glmer(cbind(y,n-y)~1+(1|l)+(1|s),z,binomial,control=ct))
  t <- if(is.null(b1)) NA else coef(summary(b1))[2,3]
  c(welch=t.test(p~z$k)$p.value,wilcox=suppressWarnings(wilcox.test(p~z$k)$p.value),glmm_sp_LRT=lr(a1,a0),glmm_lin_LRT=lr(b1,b0),glmm_lin_t9=2*pt(-abs(t),9))
}
RNGkind("L'Ecuyer-CMRG"); set.seed(20261223); mc <- 4
sc <- list(null=c(.65,.65),pilot_gap=c(.49,.81),half_gap=c(.58,.74)); out<-NULL
for(nm in names(sc)) for(sd in c(.5,1)) for(sh in c(0,.5)){
  r <- do.call(rbind,mclapply(1:600,one,sc[[nm]][1],sc[[nm]][2],sd,sh,mc.cores=mc))
  out <- rbind(out,data.frame(sc=nm,sd,share=sh,t(round(colMeans(r<.05,na.rm=TRUE),3)),na=max(colSums(is.na(r))))); print(tail(out,1)); flush.console()
}
write.csv(out,"sim_primary.csv",row.names=FALSE)

two <- function(i,p,slope,sd=.7,share=.3){ # p: plant short, plant long, animal short, animal long
  L <- setNames(rnorm(11,0,sd*sqrt(share)),unique(d$lineage)); pl <- d$group=="plant"
  b <- L[d$lineage]+rnorm(24,0,sd*sqrt(1-share)); e <- rnorm(24,0,slope)
  mk <- function(m,sh) {n<-rbinom(24,m,rate); eta<-qlogis(if(sh) ifelse(pl,p[1],p[3]) else ifelse(pl,p[2],p[4]))+b+e*(if(sh).5 else -.5)
     data.frame(n,y=rbinom(24,n,plogis(eta)),x=if(sh).5 else -.5,k=ifelse(pl,.5,-.5),l=factor(d$lineage),s=factor(1:24))}
  z <- rbind(mk(d$short,TRUE),mk(d$long,FALSE)); z <- z[z$n>0,]
  g <- function(f) {m<-q(glmer(f,z,binomial,control=ct)); if(is.null(m)) NA else coef(summary(m))["k:x",3]}
  t0 <- g(cbind(y,n-y)~k*x+(1|l)+(1|s)); t1 <- g(cbind(y,n-y)~k*x+(1|l)+(1|s)+(0+x|s))
  c(noslope_z=2*pnorm(-abs(t0)),slope_z=2*pnorm(-abs(t1)),slope_t22=2*pt(-abs(t1),22))
}
set.seed(20261224); out2<-NULL
S2 <- list(null=c(.65,.72,.65,.72),null_maineffect=c(.8,.85,.5,.58),pilot=c(.85,.77,.42,.77),half=c(.75,.77,.55,.77))
for(nm in names(S2)) for(sl in c(0,.5,1)){ r<-do.call(rbind,mclapply(1:500,two,S2[[nm]],sl,mc.cores=4))
 out2<-rbind(out2,data.frame(sc=nm,slope_sd=sl,t(round(colMeans(r<.05,na.rm=TRUE),3)),na=max(colSums(is.na(r))))); print(tail(out2,1)); flush.console()}
write.csv(out2,"sim_interaction.csv",row.names=FALSE)

three <- function(i,pa,pp,prate,extra,sd=.7,share=.3){
  D <- d[,c("group","lineage","n")]; if(extra>0) D <- rbind(D,data.frame(group="plant",lineage=paste0("new",1:extra),n=20))
  N <- nrow(D); pl <- D$group=="plant"; u <- unique(D$lineage); L <- setNames(rnorm(length(u),0,sd*sqrt(share)),u)
  n <- rbinom(N,D$n,ifelse(pl,prate,.78)); y <- rbinom(N,n,plogis(ifelse(pl,qlogis(pp),qlogis(pa))+L[D$lineage]+rnorm(N,0,sd*sqrt(1-share))))
  z <- data.frame(y,n,k=factor(D$group),l=factor(D$lineage),s=factor(1:N)); z <- z[z$n>0,]
  m <- q(glmer(cbind(y,n-y)~k+(1|l)+(1|s),z,binomial,control=ct)); t <- if(is.null(m)) NA else coef(summary(m))[2,3]
  c(p=2*pt(-abs(t),length(unique(z$l))-2),plant_n=sum(z$n[z$k=="plant"]),sp5=sum(z$k=="plant"&z$n>=5))}
set.seed(20261225); out3<-NULL
for(ex in c(0,2)) for(pr in c(.2,.3,.4,.5,.64)) for(nm in c("pilot_gap","half_gap")){ r<-do.call(rbind,mclapply(1:1000,three,sc[[nm]][1],sc[[nm]][2],pr,ex,mc.cores=4))
 out3<-rbind(out3,data.frame(extra=ex,plant_rate=pr,sc=nm,plant_classified=mean(r[,2]),species_ge5=mean(r[,3]),power=round(mean(r[,1]<.05,na.rm=TRUE),3),na=sum(is.na(r[,1]))))}
print(out3); write.csv(out3,"sim_plant_denominator.csv",row.names=FALSE); cat(R.version.string, as.character(packageVersion("lme4")),"\n")
