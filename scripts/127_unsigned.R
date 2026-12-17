# Cliff boundary P* for each network type, measured on the same artificial data.
# Needed before the PMC audit can classify papers (rules in results/check/判定基準_PMC監査_計算前.md 5-1).
# P* = the smallest power at which the RAW-correlation ARI falls below 50% of that type's best raw ARI.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/method",showWarnings=FALSE)
REP <- 5L; PWS <- c(1:18,20L,24L); MCHS <- c(.25,.45)

adj <- function(C,P,type) switch(type,
  signed=((1+C)/2)^P, unsigned=abs(C)^P, hybrid={ A <- C; A[A<0] <- 0; A^P })

cut_t <- function(C,X,P,type){ A <- adj(C,P,type); dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType=if(type=="signed") "signed" else "unsigned",verbose=0)
  d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc()
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k)
    s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]; r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  l0 }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Cs <- list(raw=clean(ee,"raw",edge,p,N)$C, trunc=clean(ee,"trunc",edge,p,N)$C)
  out <- list()
  for(ty in c("signed","unsigned","hybrid")) for(ar in names(Cs)) for(P in PWS){
    l0 <- tryCatch(cut_t(Cs[[ar]],X,P,ty),error=function(z) NULL); if(is.null(l0)) next
    for(mc in MCHS) out[[length(out)+1L]] <- cbind(data.table(type=ty,matrix=ar,power=P,mch=mc),
      ev2(mmerge(l0,X,mc),truth)) }
  rbindlist(out,fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]
cat("runs:",nrow(G),"x",length(PWS),"powers x 3 types x 2 matrices x 2 mch\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],type="ALL",err=conditionMessage(z))),mc.cores=min(nc,10),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/method/netype_sweep.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(type,err)])
D <- R[is.na(err)]
for(mc in MCHS){ cat("\n================ mergeCutHeight",mc,"================\n")
  W <- D[mch==mc,.(ari=mean(ari),jac=mean(jac_small),mods=mean(modules)),by=.(type,matrix,power)]
  print(dcast(W,power~type+matrix,value.var="ari"))
  cat("\n-- cliff boundary P* (raw, ARI < 50% of that type's best raw ARI) --\n")
  for(ty in c("signed","unsigned","hybrid")){ z <- W[type==ty & matrix=="raw"][order(power)]
    best <- max(z$ari); thr <- best/2; bad <- z$power[z$ari<thr]
    ps <- if(length(bad)) min(bad[bad>=z$power[which.max(z$ari)]]) else NA_integer_
    cat(sprintf("%-9s best ARI %.3f at power %d ; half = %.3f ; P* = %s\n",
      ty,best,z$power[which.max(z$ari)],thr,ifelse(is.na(ps),"none in range",ps))) } }
cat("\nP* at mergeCutHeight 0.45 is what the PMC audit uses to classify papers.\n")
