# Post hoc: Fig. 2 ablation (changing beta) for unsigned networks, beta 5, 6, 7. Rules: 判定基準_仕組みunsigned_計算前.md
# Same data and steps as scripts/188_ablation.R; only the adjacency (|r|^beta), TOM type (unsigned) and powers differ.
L <- readLines("./scripts/170_avgtom.R"); eval(parse(text=L[grep("^source",L)[1]])); eval(parse(text=L[grep("^tomS",L)])); SD0 <- 20261216L
D <- readLines("scripts/180_sc_dev.R"); for(p in c("^ld <- ","^ari <- ","^co <- ")) eval(parse(text=D[grep(p,D)]))
U <- lapply(readRDS("results/truth/bulk_X.rds"),function(u) list(src="bulk",ds=u$ds,ct="bulk",X=u$X)); for(f in list.files("./scratch/sc_ext","^dev1_.*rds$",full.names=TRUE)){ b <- sub("^dev1_(.*)\\.rds$","\\1",basename(f)); U[[length(U)+1]] <- list(src="sc",ds=sub("_.*","",b),ct=sub("^[^_]*_","",b),f=f) }
PR <- list(1:2,c(1,3),2:3)
one <- function(u){ X <- if(is.null(u$X)) readRDS(u$f)$X else u$X; X <- X[,apply(X,2,sd)>0]; C <- co(X); up <- upper.tri(C)
 A <- lapply(c(5,6,7),function(p) abs(C)^p); TT <- lapply(A,function(a) TOMsimilarity(a,TOMType="unsigned",verbose=0)); out <- list()
 for(tm in c("TOM","none")) for(ln in c("average","complete")) { R <- lapply(1:3,function(i){ S <- if(tm=="TOM") TT[[i]] else A[[i]]; d <- 1-S; dimnames(d) <- NULL; diag(d) <- 0; h <- fastcluster::hclust(as.dist(d),ln); list(dyn=as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2L,minClusterSize=30L,cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)),k30=cutree(h,30),h=as.vector(cophenetic(h))) })
  cp <- mean(sapply(PR,function(q) cor(R[[q[1]]]$h,R[[q[2]]]$h,method="spearman"))); for(ct in c("dyn","k30")) out[[length(out)+1]] <- data.table(tom=tm,link=ln,cut=ct,change="beta",ARI=mean(sapply(PR,function(q) ari(R[[q[1]]][[ct]],R[[q[2]]][[ct]]))),coph=cp,nmod=mean(sapply(R,function(r) length(setdiff(unique(r[[ct]]),0))))) }
 rk <- mean(sapply(PR,function(q) cor(TT[[q[1]]][up],TT[[q[2]]][up],method="spearman"))); g <- knn(C); e <- as_edgelist(g$g,names=FALSE)
 lv <- list(L_beta=function(i) ld(list(g=g$g,w=A[[i]][e]),1),L_tom=function(i){ T1 <- TT[[i]]; dimnames(T1) <- NULL; ld(knn(T1),1) })
 for(n in names(lv)){ l <- lapply(1:3,lv[[n]]); out[[length(out)+1]] <- data.table(tom=n,link="leiden",cut="leiden",change="beta",ARI=mean(sapply(PR,function(q) ari(l[[q[1]]],l[[q[2]]]))),coph=NA_real_,nmod=mean(sapply(l,function(x) length(setdiff(unique(x),0))))) }
 r <- rbindlist(out); r[,`:=`(src=u$src,ds=u$ds,ct=u$ct,rankTOM=rk)]; r }
R <- rbindlist(mclapply(U,function(u) tryCatch(one(u),error=function(e){ cat("FAIL",u$ds,u$ct,conditionMessage(e),"\n"); NULL }),mc.cores=12,mc.preschedule=FALSE)); fwrite(R,"results/truth/ablation_unsigned.csv")
Q <- R[,.(ARI=mean(ARI,na.rm=TRUE),coph=mean(coph),rankTOM=mean(rankTOM)),by=.(src,change,tom,link,cut,ds)]
S <- Q[,.(nds=sum(is.finite(ARI)),ARI=median(ARI,na.rm=TRUE),coph=median(coph),rankTOM=median(rankTOM)),by=.(src,tom,link,cut)]; options(width=200); print(S[order(src,tom,link,cut)],digits=3); cat("units",length(unique(paste(R$ds,R$ct))),"\nALLDONE\n")
