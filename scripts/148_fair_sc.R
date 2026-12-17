# Single-cell networks when each type uses its own appropriate power.
# Rules: 判定基準_相関推定量_計算前.md 追記2. Never writes predictions.csv / sc_results.csv.
src <- readLines("./scripts/140_hdwgcna.R")
cut <- grep("stage 1 : descriptors", src); stopifnot(length(cut)==1L)
eval(parse(text=src[seq_len(cut-1L)]))            # loaders, metacells(), prep(), cutx(), mmerge(), jnet()
library(parallel)
src2 <- readLines("scripts/138_pathway_targets.R")
grab <- function(a,b) eval(parse(text=src2[grep(a,src2)[1]:(grep(b,src2)[1]-1L)]), envir=globalenv())
NTOP3 <- 3L
grab("^rdgmt <- ","^COL <- list"); grab("^top3 <- ","^## -.*idea 1")
COL <- list(KEGG=rdgmt("data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"),
            GOBP=rdgmt("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"))
stopifnot(!sapply(COL,is.null))
dir.create("results/sc/rds",showWarnings=FALSE)

UN <- list()
for(ds in names(DS)){ z <- DS[[ds]](); cat("==",ds,ncol(z$M),"\n"); flush.console()
  for(k in KS){ mc <- tryCatch(metacells(z$M,z$lab,k),error=function(e){ cat("metacell FAIL",ds,k,conditionMessage(e),"\n"); NULL })
    if(is.null(mc)) next
    for(ct in z$types){ cells <- names(mc$grp)[mc$grp==ct]
      if(length(cells)<40){ cat(" skip",ds,ct,k,length(cells),"\n"); next }
      X <- prep(as.matrix(mc$mat[,cells,drop=FALSE])); if(ncol(X)<200) next
      UN[[length(UN)+1L]] <- list(ds=ds,ct=ct,k=k,X=X) } } }
cat("units:",length(UN),"\n"); flush.console()

saveRDS(UN,"results/sc/rds_metacell_X.rds")
pick <- function(S,pv) tryCatch(pickSoftThreshold.fromSimilarity(S,powerVector=pv,RsquaredCut=.8,verbose=0)$powerEstimate,error=function(e) NA)
one <- function(u){ X <- u$X; gn <- colnames(X); C <- cor(X); dimnames(C) <- NULL
  ps <- pick((1+C)/2,PWG); pu <- pick(abs(C),c(1:12,14,16,18)); S <- list(faq=c(12L,6L),own=c(if(is.na(ps)) 12L else ps,if(is.na(pu)) 6L else pu),same=rep(if(is.na(ps)) 18L else ps,2))
  HS <- lapply(COL,function(cl){ h <- lapply(cl,function(s) intersect(s,gn)); h[sapply(h,length)>=5] })
  big <- function(l){ t <- table(l[l!=0]); if(!length(t)) character(0) else gn[l==as.integer(names(t)[which.max(t)])] }
  rbindlist(lapply(names(S),function(m) rbindlist(lapply(c(.25,.45),function(mc){ la <- mmerge(cutx(C,S[[m]][1],"signed"),X,mc); lb <- mmerge(cutx(C,S[[m]][2],"unsigned"),X,mc); J <- unname(jnet(la,lb)["wt"])
    rbindlist(lapply(names(HS),function(cn){ x <- top3(big(la),gn,HS[[cn]]); y <- top3(big(lb),gn,HS[[cn]])
      data.table(ds=u$ds,ct=u$ct,k=u$k,mode=m,mch=mc,ps=S[[m]][1],pu=S[[m]][2],J=J,coll=cn,nx=length(x),ny=length(y),changed=as.integer(!(length(x)&&length(y)&&x[1]==y[1]))) })) })))) }
Rz <- mclapply(UN,function(u) tryCatch(one(u),error=function(e) paste(u$ds,u$ct,u$k,conditionMessage(e))),mc.cores=12,mc.preschedule=FALSE)
bad <- !sapply(Rz,is.data.frame); cat("failed units:",sum(bad),"\n"); if(any(bad)) print(Rz[bad]); R <- rbindlist(Rz[!bad]); fwrite(R,"results/sc/sc_fair.csv")
cat("\n===== FAIR POWER, SINGLE CELL =====\n")
Ju <- unique(R[,.(ds,ct,k,mode,mch,J)])[,.(J=if(all(is.na(J))) NA_real_ else median(J,na.rm=TRUE)),by=.(ds,ct,k,mode)]
Ju <- merge(Ju,fread("results/sc/predictions.csv")[,.(ds,ct,k,Jhat2)],by=c("ds","ct","k"))
print(Ju[is.finite(J),{ z <- suppressWarnings(cor.test(Jhat2,J,method="spearman",exact=FALSE)); .(units=.N,medianJ=round(median(J),3),below.5=sum(J<.5),rho=round(z$estimate,3),p=signif(z$p.value,3)) },by=.(mode,k)][order(mode,k)])
U <- R[nx>0|ny>0]; print(U[,.(usable=.N,changed=sum(changed),vanished=sum(nx==0|ny==0),both=sum(nx>0&ny>0),replaced=sum(nx>0&ny>0&changed==1)),by=.(mode,k,coll)][order(mode,k,coll)])
print(dcast(Ju[k==25],ds+ct+Jhat2~mode,value.var="J"),digits=3); cat("done\n")
