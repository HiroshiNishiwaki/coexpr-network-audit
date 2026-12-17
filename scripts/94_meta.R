# Random-effects (DerSimonian-Laird) meta-analysis of the frozen laminin score, external HNSCC cohorts only.
setwd("."); library(data.table)
se_ci <- function(lo,hi) (log(hi)-log(lo))/(2*qnorm(.975))
D <- data.table(
  cohort=c("GSE65858","CPTAC-3 HNSCC","GSE41613","GSE117973"),
  n=c(252,104,97,77), events=c(84,39,51,16), endp=c("OS","OS","OS","DSS"),
  HR=c(1.230,1.1283,1.6860,0.6553), lo=c(0.9728,0.7872,1.2160,0.3220), hi=c(1.556,1.6172,2.338,1.334))
D[,beta:=log(HR)][,se:=se_ci(lo,hi)]
dl <- function(b,s){ w <- 1/s^2; mf <- sum(w*b)/sum(w); Q <- sum(w*(b-mf)^2); df <- length(b)-1
  C <- sum(w)-sum(w^2)/sum(w); tau2 <- max(0,(Q-df)/C); wr <- 1/(s^2+tau2)
  mu <- sum(wr*b)/sum(wr); semu <- sqrt(1/sum(wr)); I2 <- max(0,(Q-df)/Q)*100
  pi <- if(length(b)>2) mu+c(-1,1)*qt(.975,df-1)*sqrt(tau2+semu^2) else c(NA,NA)
  list(mu=mu,se=semu,tau2=tau2,Q=Q,df=df,pQ=pchisq(Q,df,lower.tail=FALSE),I2=I2,
       fixed=mf,se_fixed=sqrt(1/sum(w)),pi=pi) }
R <- dl(D$beta,D$se)
cat("== external HNSCC cohorts only (TCGA excluded as the discovery set)\n"); print(D[,.(cohort,n,events,endp,HR=round(HR,3),lo=round(lo,3),hi=round(hi,3),p=signif(2*pnorm(-abs(beta/se)),3))])
cat(sprintf("\nrandom effects (DL): HR %.3f (%.3f-%.3f), p=%.4f\n", exp(R$mu),exp(R$mu-1.96*R$se),exp(R$mu+1.96*R$se), 2*pnorm(-abs(R$mu/R$se))))
cat(sprintf("fixed effect:        HR %.3f (%.3f-%.3f), p=%.4f\n", exp(R$fixed),exp(R$fixed-1.96*R$se_fixed),exp(R$fixed+1.96*R$se_fixed), 2*pnorm(-abs(R$fixed/R$se_fixed))))
cat(sprintf("heterogeneity: Q=%.2f (df=%d, p=%.3f), I2=%.1f%%, tau2=%.4f\n", R$Q,R$df,R$pQ,R$I2,R$tau2))
cat(sprintf("95%% prediction interval: %.3f-%.3f\n", exp(R$pi[1]),exp(R$pi[2])))
## sensitivity: OS-only cohorts (drop the DSS one)
S <- D[endp=="OS"]; RS <- dl(S$beta,S$se)
cat(sprintf("\nOS-only (3 cohorts): HR %.3f (%.3f-%.3f), p=%.4f, I2=%.1f%%\n", exp(RS$mu),exp(RS$mu-1.96*RS$se),exp(RS$mu+1.96*RS$se),2*pnorm(-abs(RS$mu/RS$se)),RS$I2))
## leave-one-out
cat("\nleave-one-out (random effects):\n")
for(i in seq_len(nrow(D))){ r <- dl(D$beta[-i],D$se[-i]); cat(sprintf("  without %-14s HR %.3f (%.3f-%.3f) p=%.4f\n",D$cohort[i],exp(r$mu),exp(r$mu-1.96*r$se),exp(r$mu+1.96*r$se),2*pnorm(-abs(r$mu/r$se)))) }
fwrite(rbind(D[,.(cohort,n,events,endp,HR,lo,hi,beta,se)],
  data.table(cohort="Random effects (DL)",n=sum(D$n),events=sum(D$events),endp="pooled",HR=exp(R$mu),lo=exp(R$mu-1.96*R$se),hi=exp(R$mu+1.96*R$se),beta=R$mu,se=R$se)),
  "results/meta/laminin_meta.csv")
## forest plot
png("results/meta/forest_laminin.png",width=1500,height=900,res=160)
par(mar=c(4.5,11,3,8)); k <- nrow(D); ylim <- c(0.2,k+1.6); xl <- log(c(0.25,4))
plot(NA,xlim=xl,ylim=ylim,axes=FALSE,xlab="hazard ratio per 1 SD of the laminin score",ylab="")
at <- c(0.25,0.5,1,2,4); axis(1,at=log(at),labels=at); abline(v=0,lty=2,col="grey50")
for(i in seq_len(k)){ y <- k-i+1.6
  lines(log(c(D$lo[i],D$hi[i])),c(y,y),lwd=2,col="grey25")
  points(log(D$HR[i]),y,pch=15,cex=0.7+1.6*sqrt((1/D$se[i]^2)/sum(1/D$se^2)),col="steelblue4")
  mtext(sprintf("%s  (n=%d, %d events, %s)",D$cohort[i],D$n[i],D$events[i],D$endp[i]),side=2,line=0.3,at=y,las=1,adj=1,cex=0.75)
  mtext(sprintf("%.2f (%.2f-%.2f)",D$HR[i],D$lo[i],D$hi[i]),side=4,line=0.3,at=y,las=1,adj=0,cex=0.75) }
yd <- 0.6; mu <- exp(R$mu); ml <- exp(R$mu-1.96*R$se); mh <- exp(R$mu+1.96*R$se)
polygon(log(c(ml,mu,mh,mu)),c(yd,yd+0.22,yd,yd-0.22),col="firebrick",border=NA)
mtext(sprintf("Random effects (I²=%.0f%%)",R$I2),side=2,line=0.3,at=yd,las=1,adj=1,cex=0.8,font=2)
mtext(sprintf("%.2f (%.2f-%.2f)",mu,ml,mh),side=4,line=0.3,at=yd,las=1,adj=0,cex=0.8,font=2)
title(main="Frozen TCGA-HNSC laminin module (232 genes): external head and neck cohorts",cex.main=0.95)
dev.off(); cat("\nwrote results/meta/forest_laminin.png\n")
