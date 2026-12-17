setwd("."); src <- readLines("scripts/12_comp.R"); a <- grep("^LAM <-",src)
Sys.setenv(CT="HNSC"); src0 <- sub("pick\\(E,5000\\); rm\\(E\\)","pick(E,5000); E0 <- E",sub("pick\\(M,5000\\); rm\\(M\\)","pick(M,5000); M0 <- M",src[1:a])); eval(parse(text=src0))
R <- readRDS("results/comp/HNSC_comp.rds"); S6 <- R$STAR_2000$S[,"C6"]; v6 <- R$STAR_2000$V[,"C6"]
rk <- function(M,g){ m <- M[rowMeans(M)>1,]; r <- rank(-matrixStats::rowVars(m)); r[match(g,rownames(m))] }
print(data.frame(gene=LAM,STAR=rk(M0,LAM),PanCan=rk(E0,LAM),PanCan_has=LAM%in%rownames(E0)))
cat("genes passing mean>1: STAR",sum(rowMeans(M0)>1),"PanCan",sum(rowMeans(E0)>1),"\n")
for(p in c(2000,5000)) cat("overlap",p,length(intersect(colnames(D[[paste0("STAR_",p)]]),colnames(D[[paste0("PanCan_",p)]]))),"\n")
g <- intersect(colnames(D$STAR_2000),rownames(E0)); cat("STAR2000 genes in PanCan",length(g),"\n"); pt <- intersect(colnames(M0),colnames(E0)); cat("common patients",length(pt),"\n")
tst <- list(PanCan_STARgenes=t(E0[g,]), STAR_samegenes_samepts=t(M0[g,pt]), PanCan_samegenes_samepts=t(E0[g,pt]))
g2 <- rownames(E0)[rownames(E0)%in%rownames(M0)[rowMeans(M0)>1]]; m <- E0[g2,]; tst$PanCan_2000_exprfilterSTAR <- t(m[order(-matrixStats::rowVars(m))[1:2000],])
for(n in names(tst)) R[[n]] <- comp(tst[[n]],nc)
for(n in setdiff(names(R),"STAR_2000")){ r <- R[[n]]; i <- intersect(rownames(r$S),names(S6)); cc <- cor(r$S[i,],S6[i]); o <- order(-abs(cc))[1:3]; q <- cox(r$S,rownames(r$S)); qq <- q[match(colnames(r$S)[o],module)]
 cat("\n##",n,"K",r$K,"p",nrow(r$V),"LAM genes",sum(LAM%in%rownames(r$V)),"  R2 of C6 score from all comps:",round(summary(lm(S6[i]~r$S[i,]))$r.squared,3),"\n"); print(data.frame(comp=colnames(r$S)[o],cor=round(cc[o],3),HR=round(qq$HR*1,3),lo=round(qq$lo,3),hi=round(qq$hi,3),p=signif(qq$p,2),q=signif(qq$q,2)))
 for(k in colnames(r$S)[o[1]]) cat(paste(rownames(r$V)[order(-abs(r$V[,k]))[1:15]]),"\n") }
cat("\n## STAR C6 weights projected on PanCan\n"); Z <- zs(t(E0[g,])); s <- cbind(C6proj=as.numeric(Z%*%v6[g])); rownames(s) <- colnames(E0); cat("cor",cor(s[pt,1],S6[pt]),"\n"); for(z in sets) print(cox(s,rownames(s),z))
cat("\n## STAR C6, stage definitions\n"); C <- K[match(names(S6),pat)]; z <- as.numeric(scale(S6)); for(x in c("st4","path4","clin4")) print(round(summary(coxph(Surv(C$tm,C$OS)~z+C$age+C[[x]]+C$hpv))$conf.int[1,],3)); print(table(C$st4,useNA="a"))
