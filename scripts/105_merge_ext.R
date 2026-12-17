# Block E: is the extra false-module count after truncation a merge-threshold artefact?
# Rules fixed in results/check/判定基準_シグネチャ対決と人工データ_計算前.md (追記4) before any result was read.
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))   # helpers, gen3, ev2, SIZES, SMALL, LARGE
REP <- 10
MCH <- c(.45,.55,.65,.75); DS <- c(1L,2L,3L); PWF <- c(9,12)

# WGCNA from a correlation matrix, TOM computed once, then several cut/merge settings
fromcor_multi <- function(C,X,P,mchs,dss){ S <- (1+C)/2; A <- S^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; h <- fastcluster::hclust(as.dist(d),"average")
  rbindlist(lapply(dss,function(ds){
    l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=ds,minClusterSize=30,cutHeight=.995,pamRespectsDendro=TRUE,verbose=0))
    if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]
      r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r
      if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
    rbindlist(lapply(mchs,function(mc){ l <- l0
      if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors)
      data.table(deepSplit=ds,mergeCutHeight=mc,l=list(l)) })) })) }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  rbindlist(lapply(c("raw","trunc"),function(a){ cc <- clean(ee,a,edge,p,N)
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(NULL)
    rbindlist(lapply(PWF,function(pw){ r <- fromcor_multi(cc$C,X,pw,MCH,DS)
      rbindlist(lapply(seq_len(nrow(r)),function(i) cbind(data.table(mat=a,power=pw,deepSplit=r$deepSplit[i],
        mergeCutHeight=r$mergeCutHeight[i]),ev2(r$l[[i]],truth)))) })) }),fill=TRUE) }

G <- CJ(n=c(200,800),p=2000,rho=c(.15,.3),rep=1:REP); G[,seed:=20261215L+300000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],mat="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim5_merge_ext.csv"); print(R[!is.na(err),.N,by=.(mat,err)])

S <- R[is.na(err),.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),
  det=round(mean(detected),3),false_mod=round(mean(false_modules),3),mods=round(mean(modules),2)),
  by=.(mat,power,deepSplit,mergeCutHeight)]
fwrite(S,"results/sim/sim5_summary.csv")
for(pw in PWF){ cat("\n=== power",pw,": ARI ===\n")
  print(dcast(S[power==pw],mat+deepSplit~mergeCutHeight,value.var="ARI"))
  cat("--- false modules per run ---\n")
  print(dcast(S[power==pw],mat+deepSplit~mergeCutHeight,value.var="false_mod"))
  cat("--- modules detected ---\n")
  print(dcast(S[power==pw],mat+deepSplit~mergeCutHeight,value.var="mods")) }
cat("\n=== best setting per matrix (by ARI) ===\n")
print(S[order(-ARI)][,.SD[1:3],by=mat])
cat("\n=== WGCNA defaults (deepSplit 2, mergeCutHeight 0.25) for reference ===\n")
print(S[deepSplit==2&mergeCutHeight==.25])
cat("\n################ hypothesis test ################\n")
for(pw in PWF){ d <- S[power==pw&deepSplit==2]
  b <- d[mat=="trunc"][order(-ARI)][1]; dfl <- d[mat=="trunc"&mergeCutHeight==.25]
  cat(sprintf("power %d trunc: default mch .25 -> ARI %.4f, false %.2f | best mch %.2f -> ARI %.4f, false %.2f\n",
    pw,dfl$ARI,dfl$false_mod,b$mergeCutHeight,b$ARI,b$false_mod))
  rb <- d[mat=="raw"][order(-ARI)][1]; rdf <- d[mat=="raw"&mergeCutHeight==.25]
  cat(sprintf("power %d raw  : default mch .25 -> ARI %.4f, false %.2f | best mch %.2f -> ARI %.4f, false %.2f\n",
    pw,rdf$ARI,rdf$false_mod,rb$mergeCutHeight,rb$ARI,rb$false_mod)) }
cat("################################################\n\ndone 105_merge_ext\n")
