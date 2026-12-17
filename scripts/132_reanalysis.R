# Direct re-analysis of a published WGCNA study that used a power above the measured cliff boundary.
# Target and rules frozen in results/check/判定基準_既報再解析_計算前.md before the data was downloaded.
# [article 01, ID withheld] reports: unsigned network, power 8, deepSplit 3, minModuleSize 30, mergeCutHeight 0.25.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/reanalysis",showWarnings=FALSE)
NTOP <- 2000L; REPS <- 20L
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)

M0 <- as.matrix(data.table::fread(cmd="zcat data/reanalysis/GSE150910/counts.csv.gz",header=TRUE),rownames=1)
grp <- sub("_.*$","",colnames(M0))
cat("samples:",ncol(M0)," genes:",nrow(M0),"\n"); print(table(grp))
lib <- colSums(M0); M <- log2(t(t(M0)/lib)*1e6+1)
M <- M[is.finite(rowSums(M)),,drop=FALSE]
mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o])
N <- nrow(X); p <- ncol(X); cat("matrix:",N,"x",p,"\n"); flush.console()

adjm <- function(C,P,type) switch(type, signed=((1+C)/2)^P, unsigned=abs(C)^P)
cutx <- function(C,Xs,P,type,ds,msz){ A <- adjm(C,P,type); dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType=if(type=="signed") "signed" else "unsigned",verbose=0)
  d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=ds,minClusterSize=msz,
         cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc(); l0 }
cmats <- function(Xs){ Z <- zs(Xs); n <- nrow(Z); pp <- ncol(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(pp/n))^2, shmax(Z,5))
  list(raw=clean(ee,"raw",edge,pp,n)$C, trunc=clean(ee,"trunc",edge,pp,n)$C,
       edge=edge, k=sum(ee$values>edge), lam1=ee$values[1]/sum(ee$values)) }

arms <- function(cm,Xs){ list(
  original      = mmerge(cutx(cm$raw  ,Xs, 8L,"unsigned",3L,30L),Xs,.25),   # the published settings
  prescription  = mmerge(cutx(cm$trunc,Xs,12L,"signed"  ,2L,30L),Xs,.45),
  safe_unsigned = mmerge(cutx(cm$raw  ,Xs, 3L,"unsigned",2L,30L),Xs,.45)) }

hall1 <- function(g,gn){ U <- length(gn)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  pv <- sapply(HS,function(h){ q <- length(intersect(g,h))
    if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) })
  q <- p.adjust(pv,"BH"); i <- which.min(q)
  if(isTRUE(q[i]<.05)) c(names(HS)[i],signif(q[i],3)) else c(NA_character_,signif(min(q,na.rm=TRUE),3)) }

cm <- cmats(X)
cat("\nnoise edge:",round(cm$edge,3)," eigenvalues above it:",cm$k," lam1_frac:",round(cm$lam1,3),"\n")
A <- arms(cm,X)
gn <- colnames(X)
MOD <- rbindlist(lapply(names(A),function(a){ l <- A[[a]]; ks <- setdiff(sort(unique(l)),0)
  rbindlist(lapply(ks,function(k){ g <- gn[l==k]; hb <- hall1(g,gn)
    me <- svd(scale(X[,l==k,drop=FALSE]),nu=1,nv=0)$u[,1]
    pv <- sapply(c("ipf","chp"),function(gg){ i <- grp %in% c(gg,"control")
      wilcox.test(me[i]~factor(grp[i]))$p.value })
    data.table(arm=a,module=k,size=length(g),hallmark=hb[1],hallmark_q=as.numeric(hb[2]),
      p_ipf=pv[1],p_chp=pv[2],genes=paste(head(g,25),collapse=";")) })) }),fill=TRUE)
MOD[,q_ipf:=p.adjust(p_ipf,"BH"),by=arm][,q_chp:=p.adjust(p_chp,"BH"),by=arm]
fwrite(MOD,"results/reanalysis/modules.csv")
cat("\n== modules per arm ==\n")
print(MOD[,.(modules=.N,min_size=min(size),median_size=as.numeric(median(size)),max_size=max(size),
  hallmark_sets=uniqueN(hallmark[!is.na(hallmark)]),
  assoc_ipf=sum(q_ipf<.05),assoc_chp=sum(q_chp<.05)),by=arm])
for(a in names(A)) cat(sprintf("%-14s grey genes: %d (%.0f%%)\n",a,sum(A[[a]]==0),100*mean(A[[a]]==0)))

## which genes are grey (or inside the biggest module) under the published settings
## but form their own annotated module under the prescription?
lo <- A$original; lp <- A$prescription
big <- if(any(lo>0)) as.integer(names(which.max(table(lo[lo>0])))) else NA_integer_
cat("\nlargest module under the published settings:",big," size:",sum(lo==big),"\n")
NEW <- rbindlist(lapply(setdiff(sort(unique(lp)),0),function(k){ i <- which(lp==k)
  data.table(module=k,size=length(i),
    frac_grey_before=mean(lo[i]==0), frac_in_big_before=mean(lo[i]==big),
    hallmark=hall1(gn[i],gn)[1], hallmark_q=as.numeric(hall1(gn[i],gn)[2]),
    q_ipf=MOD[arm=="prescription" & module==k,q_ipf], q_chp=MOD[arm=="prescription" & module==k,q_chp]) }),fill=TRUE)
fwrite(NEW,"results/reanalysis/new_modules.csv")
cat("\n== prescription modules vs what the published settings did with the same genes ==\n")
print(NEW[order(-frac_grey_before)])
cat("\nPRIMARY: a module that was grey or swallowed by the big module before, is its own annotated module now\n")
hit <- NEW[(frac_grey_before>=.5 | frac_in_big_before>=.5) & !is.na(hallmark)]
print(hit)
cat(ifelse(nrow(hit)>0,"=> such modules EXIST\n","=> no such module; report as a negative result\n"))

## split-half reproducibility, same three arms
set.seed(20261216L)
SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
SH <- rbindlist(mclapply(1:REPS,function(r){
  hs <- lapply(1:2,function(h){ ii <- SP[[r]][[h]]; Xs <- X[ii,,drop=FALSE]; arms(cmats(Xs),Xs) })
  rbindlist(lapply(names(hs[[1]]),function(a) data.table(arm=a,r=r,ari=ari(hs[[1]][[a]],hs[[2]][[a]]))))
},mc.cores=min(nc,10),mc.preschedule=FALSE),fill=TRUE)
fwrite(SH,"results/reanalysis/splithalf.csv")
cat("\n== split-half ARI (20 splits) ==\n")
print(SH[,.(ari=round(mean(ari,na.rm=TRUE),4),se=round(sd(ari,na.rm=TRUE)/sqrt(.N),4)),by=arm])
