# Final pooling: endpoint-stratified (PRIMARY, pre-registered in 判定基準_外部拡張2_計算前.md) + mixed (secondary).
setwd("."); library(data.table)
A <- rbind(fread("results/geo2/scores_all.csv"),fread("results/geo2/scores_2658.csv"),fill=TRUE)
A <- A[!is.na(HR)]; W <- dcast(A,cohort+endp+n+events+genes+frac~score,value.var=c("HR","lo","hi","beta","se","p","cindex"))
CAN <- c(GSE41613="head and neck",GSE117973="head and neck",GSE65858="head and neck",`CPTAC-HNSCC`="head and neck",
 GSE39582="colon",GSE84437="gastric",`CPTAC-GASTRIC`="gastric",GSE68465="lung adeno",`CPTAC-LUAD`="lung adeno",
 `GSE37642-GPL96`="AML",GSE87211="rectum",GSE20685="breast",GSE21653="breast",GSE30219="lung",GSE44001="cervix",
 GSE2658="myeloma",GSE10846="DLBCL",GSE32894="bladder",`CPTAC-CCRCC`="kidney (ccRCC)",`CPTAC-LSCC`="lung squamous",
 `CPTAC-PDAC`="pancreas",`CPTAC-GBM`="glioblastoma",`CPTAC-CM`="melanoma",`CPTAC-UCEC`="endometrium")
W[,cancer:=CAN[cohort]]; W[,batch:=ifelse(cohort %in% c("GSE2658","GSE10846","GSE32894","GSE21653"),2L,1L)]
setorder(W,-HR_PC); fwrite(W,"results/meta/laminin_all_cohorts_v2.csv")
cat("== frozen laminin module in",nrow(W),"external cohorts (TCGA-HNSC excluded as discovery)\n")
print(W[,.(cohort,cancer,endp,batch,n,events,HR=round(HR_PC,3),lo=round(lo_PC,3),hi=round(hi_PC,3),p=signif(p_PC,3),
  HR_fix=round(HR_fixed,3),p_fix=signif(p_fixed,3))],nrows=40)
dl <- function(b,s){ w <- 1/s^2; mf <- sum(w*b)/sum(w); Q <- sum(w*(b-mf)^2); df <- length(b)-1
  C <- sum(w)-sum(w^2)/sum(w); t2 <- max(0,(Q-df)/C); wr <- 1/(s^2+t2)
  mu <- sum(wr*b)/sum(wr); se <- sqrt(1/sum(wr))
  list(k=length(b),HR=exp(mu),lo=exp(mu-1.96*se),hi=exp(mu+1.96*se),p=2*pnorm(-abs(mu/se)),
       I2=max(0,(Q-df)/max(Q,1e-9))*100,mu=mu,se=se) }
cat("\n== PRIMARY: pooled by endpoint (random effects)\n")
pe <- rbindlist(lapply(c("OS","DSS","DFS"),function(e){ s <- W[endp==e]; r <- dl(s$beta_PC,s$se_PC)
  rs <- dl(s$beta_fixed,s$se_fixed)
  data.table(endpoint=e,cohorts=r$k,n=sum(s$n),events=sum(s$events),HR_PC=round(r$HR,3),ci_PC=sprintf("%.3f-%.3f",r$lo,r$hi),p_PC=signif(r$p,3),
    I2=round(r$I2),HR_fixed=round(rs$HR,3),p_fixed=signif(rs$p,3)) }))
print(pe)
cat("\n== SECONDARY: all endpoints pooled together\n")
rall <- dl(W$beta_PC,W$se_PC); rallf <- dl(W$beta_fixed,W$se_fixed)
cat(sprintf("  PC score    : HR %.3f (%.3f-%.3f), p=%.2e, I2=%.0f%%, k=%d\n",rall$HR,rall$lo,rall$hi,rall$p,rall$I2,rall$k))
cat(sprintf("  fixed weights: HR %.3f (%.3f-%.3f), p=%.2e, I2=%.0f%%\n",rallf$HR,rallf$lo,rallf$hi,rallf$p,rallf$I2))
k <- sum(W$HR_PC>1); cat(sprintf("\nHR>1 in %d of %d cohorts; sign test p=%.4f\n",k,nrow(W),binom.test(k,nrow(W))$p.value))
cat(sprintf("significant and HR>1: %d (%s)\n",sum(W$p_PC<.05&W$HR_PC>1),paste(W[p_PC<.05&HR_PC>1,cohort],collapse=", ")))
cat(sprintf("significant and HR<1: %d (%s)\n",sum(W$p_PC<.05&W$HR_PC<1),paste(W[p_PC<.05&HR_PC<1,cohort],collapse=", ")))
cat(sprintf("\nsolid tumours only (excluding AML, myeloma, DLBCL): "))
S <- W[!cancer %in% c("AML","myeloma","DLBCL")]; rs <- dl(S$beta_PC,S$se_PC)
cat(sprintf("HR %.3f (%.3f-%.3f), p=%.2e, I2=%.0f%%, k=%d; HR>1 in %d/%d\n",rs$HR,rs$lo,rs$hi,rs$p,rs$I2,rs$k,sum(S$HR_PC>1),nrow(S)))
H <- W[cancer %in% c("AML","myeloma","DLBCL")]; rh <- dl(H$beta_PC,H$se_PC)
cat(sprintf("blood cancers only (AML, myeloma, DLBCL): HR %.3f (%.3f-%.3f), p=%.3f, k=%d\n",rh$HR,rh$lo,rh$hi,rh$p,rh$k))
## forest plot, grouped by endpoint
png("results/meta/forest_laminin_v2.png",width=1700,height=1500,res=160)
par(mar=c(4.5,14,3,8)); rows <- list(); y <- 0
for(e in c("DFS","DSS","OS")){ s <- W[endp==e][order(HR_PC)]; for(i in seq_len(nrow(s))){ y <- y+1; rows[[length(rows)+1]] <- cbind(s[i],ypos=y) }
  y <- y+0.9; rows[[length(rows)+1]] <- data.table(cohort=paste0("pooled ",e),cancer="",endp=e,ypos=y,
    HR_PC=dl(s$beta_PC,s$se_PC)$HR,lo_PC=dl(s$beta_PC,s$se_PC)$lo,hi_PC=dl(s$beta_PC,s$se_PC)$hi,n=sum(s$n),events=sum(s$events),pool=TRUE)
  y <- y+1.1 }
P <- rbindlist(rows,fill=TRUE); P[is.na(pool),pool:=FALSE]
plot(NA,xlim=log(c(0.2,5)),ylim=c(0.3,max(P$ypos)+0.8),axes=FALSE,xlab="hazard ratio per 1 SD of the laminin score",ylab="")
axis(1,at=log(c(0.2,0.5,1,2,5)),labels=c(0.2,0.5,1,2,5)); abline(v=0,lty=2,col="grey55")
for(i in seq_len(nrow(P))){ r <- P[i]; yy <- max(P$ypos)+0.8-r$ypos
  lines(log(c(r$lo_PC,r$hi_PC)),c(yy,yy),lwd=if(r$pool) 1 else 2,col="grey25")
  if(r$pool){ polygon(log(c(r$lo_PC,r$HR_PC,r$hi_PC,r$HR_PC)),c(yy,yy+0.25,yy,yy-0.25),col="firebrick",border=NA)
    mtext(sprintf("%s (k=%d, n=%d)",r$cohort,sum(P$endp==r$endp&!P$pool),r$n),side=2,line=0.3,at=yy,las=1,adj=1,cex=0.68,font=2)
  } else { points(log(r$HR_PC),yy,pch=15,cex=0.55+1.3*sqrt((1/W$se_PC[match(r$cohort,W$cohort)]^2)/sum(1/W$se_PC^2)),
      col=ifelse(r$cancer %in% c("AML","myeloma","DLBCL"),"darkorange3","steelblue4"))
    mtext(sprintf("%s  %s (n=%d, %d ev)",r$cohort,r$cancer,r$n,r$events),side=2,line=0.3,at=yy,las=1,adj=1,cex=0.6) }
  mtext(sprintf("%.2f (%.2f-%.2f)",r$HR_PC,r$lo_PC,r$hi_PC),side=4,line=0.3,at=yy,las=1,adj=0,cex=if(r$pool) 0.68 else 0.6,font=if(r$pool) 2 else 1) }
title(main="Frozen TCGA-HNSC laminin module (232 genes) in 24 external cohorts, by endpoint",cex.main=0.92)
legend("bottomright",pch=15,col=c("steelblue4","darkorange3"),legend=c("solid tumour","blood cancer"),bty="n",cex=0.7)
dev.off(); cat("\nwrote results/meta/forest_laminin_v2.png\n")
