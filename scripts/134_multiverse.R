# Multiverse audit of the parameters that published papers do not report.
# Rules frozen in results/check/判定基準_マルチバース_計算前.md before anything was computed.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
s13 <- readLines("scripts/113_tcga_auto.R")
e13 <- new.env(); eval(parse(text=paste(s13[1:(grep("^## ---- the frozen rule",s13)-1)],collapse="\n")),e13)
dir.create("results/multiverse",showWarnings=FALSE)
NTOP <- 2000L; NHUB <- 20L
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)
hall1 <- function(g,gn){ U <- length(gn)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  if(!length(HS)) return(NA_character_)
  pv <- sapply(HS,function(h){ q <- length(intersect(g,h))
    if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) })
  q <- p.adjust(pv,"BH"); i <- which.min(q); if(isTRUE(q[i]<.05)) names(HS)[i] else NA_character_ }
adjm <- function(C,P,type) switch(type, signed=((1+C)/2)^P, unsigned=abs(C)^P)
cutx <- function(C,Xs,P,type){ A <- adjm(C,P,type); dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType=if(type=="signed") "signed" else "unsigned",verbose=0)
  d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2L,minClusterSize=30L,
        cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc(); l }
prep <- function(M){ storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(max(M,na.rm=TRUE)>100){ lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }

## ---- the six cohorts and their reference power -----------------------------
CO <- list()
CO$GSE150910 <- function(){ M <- as.matrix(fread(cmd="zcat data/reanalysis/GSE150910/counts.csv.gz",header=TRUE),rownames=1)
  X <- prep(M); list(X=X,grp=ifelse(sub("_.*$","",rownames(X))=="control","control","case"),p0=8L) }
CO$GSE156063 <- function(){ M <- as.matrix(fread(cmd="zcat data/reanalysis/GSE156063/counts.csv.gz",header=TRUE),rownames=1)
  sm <- readLines("data/reanalysis/GSE156063/series_matrix.txt.gz")
  ds <- grep("disease state",grep("^!Sample_characteristics",sm,value=TRUE),value=TRUE)[1]
  st <- sub("^disease state: ","",gsub('"','',strsplit(ds,"\t")[[1]][-1]))
  ti <- gsub('"','',strsplit(grep("^!Sample_title",sm,value=TRUE)[1],"\t")[[1]][-1])
  map <- setNames(ifelse(st=="no virus","control","case"),sub("^([^_]+_[^_]+)_.*$","\\1",ti))
  X <- prep(M); list(X=X,grp=unname(map[rownames(X)]),p0=15L) }
CO$GSE113439 <- function(){ sm <- readLines("data/reanalysis/GSE113439/series_matrix.txt.gz")
  i0 <- grep("^!series_matrix_table_begin",sm); i1 <- grep("^!series_matrix_table_end",sm)
  M <- as.matrix(fread(text=sm[(i0+1):(i1-1)],header=TRUE),rownames=1)
  lab <- gsub('"','',strsplit(grep("^!Sample_title",sm,value=TRUE)[1],"\t")[[1]][-1])
  X <- prep(M); list(X=X,grp=ifelse(grepl("hypertension",lab,ignore.case=TRUE),"case","control"),p0=29L) }
for(t in c("BRCA","LUAD","HNSC")) local({ tt <- t
  CO[[tt]] <<- function(){ X <- e13$loadT(tt,NTOP)
    f <- pickSoftThreshold.fromSimilarity((1+cor(X))/2,powerVector=c(4:12,14,16,18),RsquaredCut=.8,verbose=0)
    p0 <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
    list(X=X,grp=NULL,p0=p0,pats=rownames(X)) } })

one <- function(nm){ z <- CO[[nm]](); X <- z$X; N <- nrow(X); p <- ncol(X); gn <- colnames(X)
  Z <- zs5(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax5(Z,5)); C <- clean5(ee,"raw",edge,p,N)$C
  G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L))[,power:=z$p0+dp]
  out <- list()
  for(i in seq_len(nrow(G))){ g <- G[i]
    l <- tryCatch(mmerge(cutx(C,X,max(1L,g$power),g$type),X,g$mch),error=function(e) NULL)
    if(is.null(l)||!any(l>0)) next
    ks <- setdiff(sort(unique(l)),0)
    sc <- sapply(ks,function(k){ me <- svd(scale(X[,l==k,drop=FALSE]),nu=1,nv=0)$u[,1]
      if(is.null(z$grp)){ cx <- tryCatch(e13$coxq(ifelse(l==k,1L,0L),X,z$pats),error=function(e) NULL)
        if(is.null(cx)) 1 else min(cx$p,na.rm=TRUE)
      } else wilcox.test(me~factor(z$grp))$p.value })
    kbest <- ks[which.min(sc)]; idx <- which(l==kbest)
    me <- svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
    kme <- abs(as.numeric(cor(X[,idx,drop=FALSE],me)))
    hub <- gn[idx[order(-kme)][1:min(NHUB,length(idx))]]
    out[[length(out)+1L]] <- data.table(cohort=nm,type=g$type,mch=g$mch,power=g$power,dp=g$dp,
      modules=length(ks),dm_size=length(idx),dm_p=min(sc),
      hallmark=hall1(gn[idx],gn),
      genes=paste(gn[idx],collapse=";"),hubs=paste(hub,collapse=";")) }
  rbindlist(out,fill=TRUE) }

R <- rbindlist(lapply(names(CO),function(nm){ cat("== ",nm,"\n"); flush.console()
  tryCatch(one(nm),error=function(e) data.table(cohort=nm,err=conditionMessage(e))) }),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/multiverse/multiverse.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(cohort,err)])
D <- R[is.na(err)]
jac <- function(a,b){ A <- strsplit(a,";")[[1]]; B <- strsplit(b,";")[[1]]
  length(intersect(A,B))/length(union(A,B)) }
ov <- function(a,b) length(intersect(strsplit(a,";")[[1]],strsplit(b,";")[[1]]))
cat("\n== settings that ran, per cohort ==\n"); print(D[,.N,by=cohort])
res <- rbindlist(lapply(unique(D$cohort),function(nm){ z <- D[cohort==nm]
  ref <- z[type=="unsigned" & mch==.25 & dp==0L]
  if(!nrow(ref)) return(NULL)
  z[,j_ref:=sapply(genes,jac,b=ref$genes[1])][,h_ref:=sapply(hubs,ov,b=ref$hubs[1])]
  ## pairs that differ ONLY in network type
  pr <- merge(z[type=="unsigned"],z[type=="signed"],by=c("cohort","mch","dp"),suffixes=c("_u","_s"))
  pr[,j_type:=mapply(jac,genes_u,genes_s)][,h_type:=mapply(ov,hubs_u,hubs_s)]
  data.table(cohort=nm,settings=nrow(z),
    j_ref_med=median(z$j_ref),h_ref_med=median(z$h_ref),
    j_type_med=median(pr$j_type),h_type_med=median(pr$h_type),
    hall_match=mean(z$hallmark==ref$hallmark[1] | (is.na(z$hallmark)&is.na(ref$hallmark[1]))),
    dm_size_min=min(z$dm_size),dm_size_max=max(z$dm_size)) }),fill=TRUE)
fwrite(res,"results/multiverse/summary.csv")
cat("\n== multiverse summary ==\n"); print(res)
cat(sprintf("\nPRIMARY: median Jaccard of the disease module when ONLY the network type is switched = %.3f\n",
  median(res$j_type_med,na.rm=TRUE)))
cat("  <0.5 -> switching one unreported parameter replaces most of the reported module\n")
cat("  0.5-0.8 -> a substantial part is replaced ; >=0.8 -> stable, withdraw this claim\n")
cat(sprintf("hub genes shared when only the type is switched: median %.1f of %d\n",
  median(res$h_type_med,na.rm=TRUE),NHUB))
