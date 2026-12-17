# Exploratory: the same frozen score in every external cohort of any cancer type (sign test + forest).
setwd("."); library(data.table)
se_ci <- function(lo,hi) (log(hi)-log(lo))/(2*qnorm(.975))
g <- fread("results/geo/laminin_all.csv"); c3 <- fread("results/cptac/laminin_validation.csv")
c3 <- c3[time=="tm"]; c3[,cohort:=paste0("CPTAC-",type)]
A <- rbind(
  g[!is.na(HR),.(cohort,cancer=c(GSE41613="head and neck",GSE117973="head and neck",GSE39582="colon",GSE84437="gastric",
      GSE68465="lung adeno",`GSE37642-GPL96`="AML",GSE87211="rectum",GSE20685="breast",GSE30219="lung",GSE44001="cervix")[cohort],
    endp,n,events,HR,lo,hi)],
  c3[,.(cohort,cancer=tolower(type),endp="OS",n,events,HR,lo,hi)],
  data.table(cohort="GSE65858",cancer="head and neck",endp="OS",n=252,events=84,HR=1.230,lo=0.9728,hi=1.556))
A[,beta:=log(HR)][,se:=se_ci(lo,hi)][,p:=2*pnorm(-abs(beta/se))]
A <- A[order(-HR)]; fwrite(A,"results/meta/laminin_all_cohorts.csv")
cat("== frozen laminin score in all",nrow(A),"external cohorts (any cancer)\n")
print(A[,.(cohort,cancer,endp,n,events,HR=round(HR,3),lo=round(lo,3),hi=round(hi,3),p=signif(p,3))])
k <- sum(A$HR>1); cat(sprintf("\nHR>1 in %d of %d cohorts; sign test p=%.4f\n",k,nrow(A),binom.test(k,nrow(A))$p.value))
cat(sprintf("p<0.05 and HR>1: %d cohorts (%s)\n",sum(A$p<.05&A$HR>1),paste(A[p<.05&HR>1,cohort],collapse=", ")))
cat(sprintf("p<0.05 and HR<1: %d cohorts\n",sum(A$p<.05&A$HR<1)))
dl <- function(b,s){ w <- 1/s^2; mf <- sum(w*b)/sum(w); Q <- sum(w*(b-mf)^2); df <- length(b)-1
  C <- sum(w)-sum(w^2)/sum(w); t2 <- max(0,(Q-df)/C); wr <- 1/(s^2+t2)
  list(mu=sum(wr*b)/sum(wr),se=sqrt(1/sum(wr)),I2=max(0,(Q-df)/Q)*100,Q=Q,df=df) }
R <- dl(A$beta,A$se)
cat(sprintf("\nexploratory pooled (random effects, mixing cancer types): HR %.3f (%.3f-%.3f), p=%.4f, I2=%.0f%%\n",
  exp(R$mu),exp(R$mu-1.96*R$se),exp(R$mu+1.96*R$se),2*pnorm(-abs(R$mu/R$se)),R$I2))
png("results/meta/forest_laminin_allcancers.png",width=1600,height=1250,res=160)
par(mar=c(4.5,13,3,8)); k2 <- nrow(A); plot(NA,xlim=log(c(0.2,5)),ylim=c(0.2,k2+1.6),axes=FALSE,
  xlab="hazard ratio per 1 SD of the laminin score",ylab="")
at <- c(0.2,0.5,1,2,5); axis(1,at=log(at),labels=at); abline(v=0,lty=2,col="grey50")
for(i in seq_len(k2)){ y <- k2-i+1.6; lines(log(c(A$lo[i],A$hi[i])),c(y,y),lwd=2,col="grey25")
  points(log(A$HR[i]),y,pch=15,cex=0.6+1.4*sqrt((1/A$se[i]^2)/sum(1/A$se^2)),
    col=ifelse(A$cancer[i]=="head and neck","firebrick","steelblue4"))
  mtext(sprintf("%s  %s (n=%d, %s)",A$cohort[i],A$cancer[i],A$n[i],A$endp[i]),side=2,line=0.3,at=y,las=1,adj=1,cex=0.6)
  mtext(sprintf("%.2f (%.2f-%.2f)",A$HR[i],A$lo[i],A$hi[i]),side=4,line=0.3,at=y,las=1,adj=0,cex=0.6) }
yd <- 0.6; mu <- exp(R$mu); polygon(log(c(exp(R$mu-1.96*R$se),mu,exp(R$mu+1.96*R$se),mu)),c(yd,yd+0.25,yd,yd-0.25),col="darkorange3",border=NA)
mtext(sprintf("pooled, exploratory (I²=%.0f%%)",R$I2),side=2,line=0.3,at=yd,las=1,adj=1,cex=0.7,font=2)
mtext(sprintf("%.2f (%.2f-%.2f)",mu,exp(R$mu-1.96*R$se),exp(R$mu+1.96*R$se)),side=4,line=0.3,at=yd,las=1,adj=0,cex=0.7,font=2)
title(main="Frozen laminin module in external cohorts of any cancer type (exploratory)",cex.main=0.9)
dev.off(); cat("wrote results/meta/forest_laminin_allcancers.png\n")
