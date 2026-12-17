# Re-analysis 2 and 3, declared in results/check/判定基準_既報再解析_計算前.md 追記3 before the data was read.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/reanalysis",showWarnings=FALSE)
NTOP <- 2000L; REPS <- 20L
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)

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
hall1 <- function(g,gn){ U <- length(gn)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  if(!length(HS)) return(c(NA_character_,NA))
  pv <- sapply(HS,function(h){ q <- length(intersect(g,h))
    if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) })
  q <- p.adjust(pv,"BH"); i <- which.min(q)
  if(isTRUE(q[i]<.05)) c(names(HS)[i],signif(q[i],3)) else c(NA_character_,signif(min(q,na.rm=TRUE),3)) }

run <- function(tag,X,grp,orig,safe_type,safe_pw,do_hall){
  N <- nrow(X); p <- ncol(X); cm <- cmats(X)
  cat("\n################",tag,"################\n")
  cat("samples:",N," genes:",p," edge:",round(cm$edge,3)," k:",cm$k," lam1_frac:",round(cm$lam1,3),"\n")
  print(table(grp)); flush.console()
  arms <- function(cmx,Xs) list(
    original      = mmerge(cutx(cmx$raw  ,Xs,orig$pw,orig$type,orig$ds,orig$msz),Xs,orig$mch),
    prescription  = mmerge(cutx(cmx$trunc,Xs,12L,"signed",2L,30L),Xs,.45),
    safe_unsigned = mmerge(cutx(cmx$raw  ,Xs,safe_pw,safe_type,2L,30L),Xs,.45))
  A <- arms(cm,X); gn <- colnames(X); lev <- setdiff(unique(grp),"control")
  MOD <- rbindlist(lapply(names(A),function(a){ l <- A[[a]]; ks <- setdiff(sort(unique(l)),0)
    if(!length(ks)) return(NULL)
    rbindlist(lapply(ks,function(k){ g <- gn[l==k]
      hb <- if(do_hall) hall1(g,gn) else c(NA_character_,NA)
      me <- svd(scale(X[,l==k,drop=FALSE]),nu=1,nv=0)$u[,1]
      pv <- sapply(lev,function(gg){ i <- grp %in% c(gg,"control")
        if(uniqueN(grp[i])<2) NA_real_ else wilcox.test(me[i]~factor(grp[i]))$p.value })
      data.table(arm=a,module=k,size=length(g),hallmark=hb[1],hallmark_q=as.numeric(hb[2]),
                 p_case=min(pv,na.rm=TRUE)) })) }),fill=TRUE)
  MOD[,q_case:=p.adjust(p_case,"BH"),by=arm]
  fwrite(MOD,paste0("results/reanalysis/modules_",tag,".csv"))
  cat("\n== modules per arm ==\n")
  print(MOD[,.(modules=.N,min_size=min(size),max_size=max(size),
    hallmark_sets=uniqueN(hallmark[!is.na(hallmark)]),assoc=sum(q_case<.05,na.rm=TRUE)),by=arm])
  for(a in names(A)) cat(sprintf("%-14s grey: %d (%.0f%%)\n",a,sum(A[[a]]==0),100*mean(A[[a]]==0)))
  lo <- A$original; lp <- A$prescription
  big <- if(any(lo>0)) as.integer(names(which.max(table(lo[lo>0])))) else NA_integer_
  NEW <- rbindlist(lapply(setdiff(sort(unique(lp)),0),function(k){ i <- which(lp==k)
    hb <- if(do_hall) hall1(gn[i],gn) else c(NA_character_,NA)
    data.table(module=k,size=length(i),frac_grey_before=round(mean(lo[i]==0),3),
      frac_in_big_before=round(mean(lo[i]==big),3),hallmark=hb[1],
      q_case=MOD[arm=="prescription" & module==k,q_case]) }),fill=TRUE)
  fwrite(NEW,paste0("results/reanalysis/new_modules_",tag,".csv"))
  cat("\n== prescription modules vs the published settings (largest published module:",big,") ==\n")
  print(NEW[order(-frac_grey_before)])
  hit <- NEW[(frac_grey_before>=.5 | frac_in_big_before>=.5) & (!do_hall | !is.na(hallmark))]
  cat("\nPRIMARY: modules meeting the rule:",nrow(hit),"\n"); if(nrow(hit)) print(hit)
  set.seed(20261216L)
  SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
  SH <- rbindlist(mclapply(1:REPS,function(r){
    hs <- lapply(1:2,function(h){ ii <- SP[[r]][[h]]; Xs <- X[ii,,drop=FALSE]; arms(cmats(Xs),Xs) })
    rbindlist(lapply(names(hs[[1]]),function(a) data.table(arm=a,r=r,ari=ari(hs[[1]][[a]],hs[[2]][[a]]))))
  },mc.cores=min(nc,10),mc.preschedule=FALSE),fill=TRUE)
  fwrite(SH,paste0("results/reanalysis/splithalf_",tag,".csv"))
  cat("\n== split-half ARI ==\n")
  print(SH[,.(ari=round(mean(ari,na.rm=TRUE),4),se=round(sd(ari,na.rm=TRUE)/sqrt(.N),4)),by=arm]) }

prep <- function(M){ storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(max(M,na.rm=TRUE)>100){ lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }

## ---- 2: GSE156063, nasopharyngeal swab. Published swab settings: signed, 15, mch 0.15, minSize 15
M <- as.matrix(fread(cmd="zcat data/reanalysis/GSE156063/counts.csv.gz",header=TRUE),rownames=1)
sm <- readLines("data/reanalysis/GSE156063/series_matrix.txt.gz")
ds <- grep("disease state",grep("^!Sample_characteristics",sm,value=TRUE),value=TRUE)[1]
st <- gsub('"','',strsplit(ds,"\t")[[1]][-1]); st <- sub("^disease state: ","",st)
ti <- gsub('"','',strsplit(grep("^!Sample_title",sm,value=TRUE)[1],"\t")[[1]][-1])
key <- sub("^([^_]+_[^_]+)_.*$","\\1",ti)              # RR057e_00202_N05_S78 -> RR057e_00202
map <- setNames(ifelse(st=="no virus","control",ifelse(st=="SC2","SC2","other_virus")),key)
X2 <- prep(M)
g2 <- unname(map[rownames(X2)])
cat("unmatched sample labels:",sum(is.na(g2)),"\n")
if(any(is.na(g2))) g2[is.na(g2)] <- "unknown"
run("GSE156063",X2,g2,list(pw=15L,type="signed",ds=2L,msz=15L,mch=.15),"signed",8L,TRUE)

## ---- 3: GSE113439, PAH lung, series matrix (probe IDs, no Hallmark). Published: 29, type unreported -> default unsigned
sm3 <- readLines("data/reanalysis/GSE113439/series_matrix.txt.gz")
i0 <- grep("^!series_matrix_table_begin",sm3); i1 <- grep("^!series_matrix_table_end",sm3)
tt <- fread(text=sm3[(i0+1):(i1-1)],header=TRUE)
M3 <- as.matrix(tt,rownames=1)
ti <- grep("^!Sample_title",sm3,value=TRUE)[1]
lab <- strsplit(gsub('"','',sub("^!Sample_title\t","",ti)),"\t")[[1]]
g3 <- ifelse(grepl("hypertension",lab,ignore.case=TRUE),"case","control")
X3 <- prep(M3)
run("GSE113439",X3,g3,list(pw=29L,type="unsigned",ds=2L,msz=30L,mch=.25),"unsigned",3L,FALSE)
