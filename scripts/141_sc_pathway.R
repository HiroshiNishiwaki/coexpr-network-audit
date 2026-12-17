# Card 1 secondary: pathway flips on single-cell metacell networks (largest module per setting).
# Rules: results/check/判定基準_NC本気3枚_計算前.md, card 1 (1-4) + 追記7. Never writes predictions.csv / sc_results.csv.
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

one <- function(u){ X <- u$X; N <- nrow(X); p <- ncol(X); gn <- colnames(X)
  ev <- eigen(crossprod(zs(X))/N,symmetric=TRUE); lam <- pmax(ev$values,0); V <- ev$vectors
  C <- V %*% (lam*t(V)); d <- sqrt(pmax(diag(C),1e-12)); C <- C/tcrossprod(d); diag(C) <- 1; C <- pmin(pmax(C,-1),1)
  f <- pickSoftThreshold.fromSimilarity((1+C)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  p0 <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L),sorted=FALSE)[,power:=pmax(1L,p0+dp)]
  setorder(G,type,mch,dp); fails <- 0L
  L <- lapply(seq_len(nrow(G)),function(j) tryCatch(mmerge(cutx(C,G$power[j],G$type[j]),X,G$mch[j]),
        error=function(e){ fails <<- fails+1L; integer(p) }))
  saveRDS(list(ds=u$ds,ct=u$ct,k=u$k,p0=p0,G=G,L=do.call(cbind,L),gn=gn,fails=fails),
          sprintf("results/sc/rds/%s_%s_k%d.rds",u$ds,gsub("[^A-Za-z0-9]","",u$ct),u$k))
  big <- lapply(L,function(l){ t <- table(l[l!=0]); if(!length(t)) character(0) else gn[l==as.integer(names(t)[which.max(t)])] })
  HS <- lapply(COL,function(cl){ h <- lapply(cl,function(s) intersect(s,gn)); h[sapply(h,length)>=5] })
  TP <- lapply(HS,function(h) lapply(big,function(g) top3(g,gn,h)))
  out <- list(); jt <- c()
  for(i in 1:nrow(G)) for(j in 1:nrow(G)) if(i<j){ a <- G[i]; b <- G[j]
    ax <- if(a$type!=b$type && a$mch==b$mch && a$dp==b$dp) "type"
     else if(a$mch!=b$mch && a$type==b$type && a$dp==b$dp) "mch"
     else if(a$type==b$type && a$mch==b$mch && abs(a$dp-b$dp)==4) "power" else NA
    if(is.na(ax)) next
    if(ax=="type") jt <- c(jt,jnet(L[[i]],L[[j]])["wt"])
    for(cn in names(TP)){ x <- TP[[cn]][[i]]; y <- TP[[cn]][[j]]; e <- !length(x)&&!length(y)
      out[[length(out)+1L]] <- data.table(ds=u$ds,ct=u$ct,k=u$k,coll=cn,axis=ax,both_empty=e,one_empty=xor(!length(x),!length(y)),
        top1_change=if(e) NA_integer_ else as.integer(!(length(x)&&length(y)&&x[1]==y[1])), top3_jacc=jac(x,y)) } }
  list(P=rbindlist(out), J=data.table(ds=u$ds,ct=u$ct,k=u$k,p0_new=p0,J_new=median(jt,na.rm=TRUE),fails=fails)) }
Rz <- mclapply(UN,function(u) tryCatch(one(u),error=function(e) paste(u$ds,u$ct,u$k,conditionMessage(e))),mc.cores=12,mc.preschedule=FALSE)
bad <- !sapply(Rz,is.list); cat("failed units:",sum(bad),"\n"); if(any(bad)) print(Rz[bad])
P <- rbindlist(lapply(Rz[!bad],`[[`,"P")); J <- rbindlist(lapply(Rz[!bad],`[[`,"J"))
fwrite(P,"results/sc/sc_pathway_pairs.csv")
chk <- merge(J,fread("results/sc/sc_results.csv")[,.(ds,ct,k,p0,J_type)],by=c("ds","ct","k"),all=TRUE)
fwrite(chk,"results/sc/sc_recompute_check.csv")
cat("\nrecomputation check: max |dJ| =",max(abs(chk$J_new-chk$J_type),na.rm=TRUE)," NA mismatch",sum(is.na(chk$J_new)!=is.na(chk$J_type)),
    " p0 mismatch",sum(chk$p0_new!=chk$p0,na.rm=TRUE)," setting errors",sum(chk$fails,na.rm=TRUE),"\n")
S <- P[both_empty==FALSE,.(pairs=.N,top1=mean(top1_change),j3=mean(top3_jacc),one_empty=mean(one_empty)),by=.(ds,ct,k,coll,axis)]
fwrite(S,"results/sc/sc_pathway_units.csv")
cat("\nunit-level medians:\n"); print(S[,.(units=.N,top1=round(median(top1),3),top3_jacc=round(median(j3),3),one_empty=round(mean(one_empty),3)),by=.(k,coll,axis)][order(k,coll,axis)])
cat("\nexcluded (both settings without any FDR<0.05 set):\n"); print(P[,.(pairs=.N,both_empty=sum(both_empty)),by=.(k,coll,axis)][order(k,coll,axis)])
cat("\ntype axis by unit, k=25:\n"); print(S[k==25&axis=="type"])
cat("\ndone\n")
