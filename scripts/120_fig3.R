# Figure 3 at 100 runs: matched comparison and the mergeCutHeight sweep.
# Same design as 104_merge.R (judging rules fixed in 判定基準_シグネチャ対決と人工データ_計算前.md 追記4),
# repetitions raised from 40 to 100 and deepSplit fixed at 2, with fresh seeds.
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))
dir.create("results/fig3",showWarnings=FALSE)
REP <- 25L; MCH <- c(.15,.25,.35,.45,.55,.65,.75); DS <- 2L; PWF <- c(9L,12L)

fromcor_multi <- function(C,X,P,mchs){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=DS,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc()
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]
    r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  lapply(mchs,function(mc){ l <- l0
    if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors); l }) }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  rbindlist(lapply(c("raw","trunc"),function(a){ cc <- clean(ee,a,edge,p,N)
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(NULL)
    rbindlist(lapply(PWF,function(pw){ LS <- fromcor_multi(cc$C,X,pw,MCH)
      rbindlist(lapply(seq_along(MCH),function(j)
        cbind(data.table(mat=a,power=pw,mergeCutHeight=MCH[j]),ev2(LS[[j]],truth)))) })) }),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261216L+600000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],mat="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/fig3/fig3_runs.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(mat,err)])
D <- R[is.na(err)]
S <- D[,.(runs=.N,ARI=round(mean(ari),4),ARI_se=round(sd(ari)/sqrt(.N),4),
  jac_small=round(mean(jac_small),4),jac_small_se=round(sd(jac_small)/sqrt(.N),4),
  det=round(mean(detected),3),false_mod=round(mean(false_modules),3),mods=round(mean(modules),2)),
  by=.(mat,power,mergeCutHeight)]
fwrite(S,"results/fig3/fig3_summary.csv")
cat("\n== ARI (mean +- s.e., 100 runs) ==\n")
for(pw in PWF){ cat("power",pw,":\n"); print(dcast(S[power==pw],mat~mergeCutHeight,value.var="ARI")) }
cat("\n== small-module Jaccard ==\n")
for(pw in PWF){ cat("power",pw,":\n"); print(dcast(S[power==pw],mat~mergeCutHeight,value.var="jac_small")) }
cat("\n== false modules per run ==\n")
for(pw in PWF){ cat("power",pw,":\n"); print(dcast(S[power==pw],mat~mergeCutHeight,value.var="false_mod")) }
cat("\n################ the two headline numbers ################\n")
m1 <- S[mat=="trunc"&power==12&mergeCutHeight==.45]; m0 <- S[mat=="raw"&power==12&mergeCutHeight==.45]
cat(sprintf("matched (power 12, mch .45): small-module Jaccard trunc %.4f (se %.4f) vs raw %.4f (se %.4f) = %.2fx\n",
  m1$jac_small,m1$jac_small_se,m0$jac_small,m0$jac_small_se,m1$jac_small/m0$jac_small))
b1 <- S[mat=="trunc"][order(-ARI)][1]; b0 <- S[mat=="raw"][order(-ARI)][1]
cat(sprintf("best-vs-best: trunc %d/%.2f jac_small %.4f vs raw %d/%.2f jac_small %.4f = %.2fx\n",
  b1$power,b1$mergeCutHeight,b1$jac_small,b0$power,b0$mergeCutHeight,b0$jac_small,b1$jac_small/b0$jac_small))
cat(sprintf("best-vs-best ARI: trunc %.4f (se %.4f) vs raw %.4f (se %.4f)\n",b1$ARI,b1$ARI_se,b0$ARI,b0$ARI_se))
# paired test on the matched comparison
kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
za <- D[mat=="trunc"&power==12&mergeCutHeight==.45]; zb <- D[mat=="raw"&power==12&mergeCutHeight==.45]
mm <- merge(za[,.(k=kk(.SD),a=jac_small),.SDcols=c("n","rho","rep")],
            zb[,.(k=kk(.SD),b=jac_small),.SDcols=c("n","rho","rep")],by="k")
cat(sprintf("paired Wilcoxon on small-module Jaccard (matched): p = %.3g, wins %d/%d\n",
  wilcox.test(mm$a,mm$b,paired=TRUE)$p.value,sum(mm$a>mm$b),nrow(mm)))
cat("#########################################################\n\ndone 120_fig3\n")
