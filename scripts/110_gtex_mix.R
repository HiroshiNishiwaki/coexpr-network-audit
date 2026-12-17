# GTEx EXPLORATORY: three tissues pooled into one heterogeneous cohort (判定基準_GTEx検証_計算前.md 追記2).
# results/check/判定基準_GTEx検証_計算前.md before any expression value was read.
# One tissue per job:  Rscript scripts/108_gtex.R <1|2|3>
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))   # libs, nc, nm/zs/shmax/clean, ari, jac1
dir.create("results/gtex",showWarnings=FALSE)

ARGV <- commandArgs(trailingOnly=TRUE)
ti   <- as.integer(ARGV[1])
REPS <- 20L                                   # split-half repetitions (pre-registered)
PWG  <- c(4:12,14,16,18)                      # power sweep (pre-registered)
MCHG <- c(.25,.45)                            # merge thresholds (pre-registered)
DSG  <- 2L                                    # deepSplit fixed at the WGCNA default
NTOP <- 2000L
ATTR <- "data/gtex_dl/SampleAttributes.txt"
GCT  <- "data/gtex_dl/gene_tpm.gct.gz"
GMT  <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"

## ---- 1. tissue selection: re-derive the frozen rule and assert it ----------
at <- fread(ATTR,sep="\t",quote="")
at <- at[SMAFRZE=="RNASEQ"]
drop <- c("Whole Blood","Cells - EBV-transformed lymphocytes","Cells - Cultured fibroblasts")
cn <- at[!SMTSD %in% drop,.N,by=SMTSD][N>=250][order(-N,SMTSD)]
TIS <- cn$SMTSD[1:3]
cat("tissue counts (top 6 after exclusions):\n"); print(head(cn,6))
stopifnot(identical(TIS,c("Muscle - Skeletal","Skin - Sun Exposed (Lower leg)","Adipose - Subcutaneous")))
tis <- "Mixed: Muscle+Skin+Adipose"; ids <- at[SMTSD %in% TIS,SAMPID]
cat("\n== tissue",ti,":",tis,"  samples",length(ids),"==\n"); flush.console()

## ---- 2. pull just this tissue's columns out of the 1.6 GB GCT -------------
hdr <- strsplit(system(paste("zcat",shQuote(GCT),"| sed -n '3p;3q'"),intern=TRUE),"\t")[[1]]
jj  <- which(hdr %in% ids)
cat("columns matched in GCT:",length(jj),"of",length(ids),"\n"); flush.console()
stopifnot(length(jj)>=250)
D <- fread(cmd=paste0("zcat ",shQuote(GCT)," | cut -f1,2,",paste(jj,collapse=",")),
           sep="\t",skip=2,showProgress=FALSE)
setnames(D,1:2,c("ensg","sym"))
cat("GCT subset:",nrow(D),"genes x",ncol(D)-2,"samples\n"); flush.console()

## ---- 3. preprocessing (pre-registered) ------------------------------------
M <- as.matrix(D[,-(1:2)])                                  # TPM
med <- matrixStats::rowMedians(M)
keep <- med>1                                               # median TPM > 1 in this tissue
M <- M[keep,,drop=FALSE]; sym <- D$sym[keep]
L <- log2(M+1); rm(M); gc()
mu <- rowMeans(L); L <- L[mu>=median(mu),,drop=FALSE]; sym <- sym[mu>=median(mu)]
vv <- matrixStats::rowVars(L); o <- order(-vv)[1:min(NTOP,nrow(L))]
L <- L[o,,drop=FALSE]; sym <- sym[o]
X <- t(L); colnames(X) <- make.unique(sym); rm(L); gc()
p <- ncol(X); N <- nrow(X)
cat("after filtering: N =",N,"samples, p =",p,"genes\n"); flush.console()

## ---- helpers ---------------------------------------------------------------
cors <- function(Xs){ Z <- zs(Xs); n <- nrow(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(ncol(Z)/n))^2, shmax(Z,5))
  list(raw=clean(ee,"raw",edge,ncol(Z),n)$C, trunc=clean(ee,"trunc",edge,ncol(Z),n)$C,
       edge=edge, k=sum(ee$values>edge)) }

sftfit <- function(C){ S <- (1+C)/2
  f <- pickSoftThreshold.fromSimilarity(S,powerVector=PWG,RsquaredCut=.8,verbose=0)
  list(est=f$powerEstimate, tab=as.data.table(f$fitIndices)) }

# TOM once per (matrix, power); then cut and merge at each mergeCutHeight
mods <- function(C,Xs,P,mchs){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=DSG,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0))
  rm(d); gc()
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k)
    sv <- svd(scale(Xs[,i]),nu=1,nv=0)$u[,1]
    r <- as.numeric(cor(Xs[,i],sv)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  lapply(mchs,function(mc){ l <- l0
    if(nm(l)>1) l <- as.integer(mergeCloseModules(Xs,l,cutHeight=mc,verbose=0)$colors); l }) }

## ---- 4a. full-data R2 curves and automatic power (endpoint a) --------------
CC <- cors(X)
cat("MP/shuffle edge:",round(CC$edge,3),"  eigenvalues above edge:",CC$k,"\n"); flush.console()
FIT <- list(); AUTO <- c()
for(a in c("raw","trunc")){ f <- sftfit(CC[[a]])
  FIT[[a]] <- cbind(data.table(tissue=tis,mat=a),f$tab)
  AUTO[a] <- if(is.na(f$est)) max(PWG) else f$est }
cat("\n== (a) scale-free R2 curve ==\n")
print(dcast(rbindlist(FIT)[,.(mat,Power,R2=round(`SFT.R.sq`,3))],Power~mat,value.var="R2"))
cat("auto power: raw =",AUTO["raw"]," trunc =",AUTO["trunc"],"\n"); flush.console()
fwrite(rbindlist(FIT),sprintf("results/gtex/gtex_t%d_sft.csv",ti))

## ---- 4b. split-half reproducibility (endpoint b, PRIMARY) ------------------
set.seed(20261215L+9000L+ti)
SPL <- lapply(1:REPS,function(r){ i <- sample(N); list(a=i[1:floor(N/2)],b=i[(floor(N/2)+1):N]) })
HV <- CJ(rep=1:REPS,half=c("a","b"))
cat("\nstage A: correlation matrices for",nrow(HV),"halves\n"); flush.console()
CH <- mclapply(seq_len(nrow(HV)),function(i){
  idx <- SPL[[HV$rep[i]]][[HV$half[i]]]; cors(X[idx,,drop=FALSE]) },mc.cores=min(nc,20))
cat("stage A done\n"); flush.console()

TASK <- CJ(i=seq_len(nrow(HV)),mat=c("raw","trunc"),power=PWG)
cat("stage B:",nrow(TASK),"module runs on",nc,"cores\n"); flush.console()
LAB <- mclapply(seq_len(nrow(TASK)),function(k){ tk <- TASK[k]
  idx <- SPL[[HV$rep[tk$i]]][[HV$half[tk$i]]]
  tryCatch(mods(CH[[tk$i]][[tk$mat]],X[idx,,drop=FALSE],tk$power,MCHG),
           error=function(z) conditionMessage(z)) },mc.cores=nc,mc.preschedule=FALSE)
bad <- which(sapply(LAB,is.character))
if(length(bad)) print(cbind(TASK[bad],err=unlist(LAB[bad])))

key <- function(r,hf,m,pw) TASK[,which(i==HV[,which(rep==r&half==hf)]&mat==m&power==pw)]
SH <- rbindlist(lapply(c("raw","trunc"),function(m) rbindlist(lapply(PWG,function(pw)
  rbindlist(lapply(1:REPS,function(r){
    ka <- key(r,"a",m,pw); kb <- key(r,"b",m,pw)
    if(is.character(LAB[[ka]])||is.character(LAB[[kb]])) return(NULL)
    rbindlist(lapply(seq_along(MCHG),function(j){
      la <- LAB[[ka]][[j]]; lb <- LAB[[kb]][[j]]
      data.table(tissue=tis,mat=m,power=pw,mergeCutHeight=MCHG[j],rep=r,
                 ari=ari(la,lb),mods_a=nm(la),mods_b=nm(lb),
                 grey_a=mean(la==0),grey_b=mean(lb==0)) })) }))))))
fwrite(SH,sprintf("results/gtex/gtex_t%d_splithalf.csv",ti))
SS <- SH[,.(reps=.N,ARI=round(mean(ari),4),sd=round(sd(ari),4),
            mods=round(mean(c(mods_a,mods_b)),2),grey=round(mean(c(grey_a,grey_b)),3)),
         by=.(mat,power,mergeCutHeight)]
fwrite(SS,sprintf("results/gtex/gtex_t%d_splithalf_summary.csv",ti))
cat("\n== (b) split-half ARI (20 repetitions) ==\n")
print(dcast(SS,mat+power~mergeCutHeight,value.var="ARI"))
cat("--- modules per half ---\n"); print(dcast(SS,mat+power~mergeCutHeight,value.var="mods"))

## ---- 4c. Hallmark recovery on the full data (endpoint c) -------------------
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)
HS <- lapply(gl,function(z) intersect(z[-(1:2)],colnames(X)))
HS <- HS[sapply(HS,length)>=5]
cat("\nHallmark sets with >=5 genes in this tissue's 2000:",length(HS),"\n"); flush.console()
hall <- function(l){ U <- p; res <- data.table()
  ks <- setdiff(sort(unique(l)),0); if(!length(ks)) return(data.table(modules=0L,enriched=NA_real_,sets=0L))
  pv <- sapply(ks,function(k){ g <- colnames(X)[l==k]
    min(sapply(HS,function(hsx){ q <- length(intersect(g,hsx))
      if(!q) 1 else phyper(q-1,length(hsx),U-length(hsx),length(g),lower.tail=FALSE) })) })
  best <- sapply(ks,function(k){ g <- colnames(X)[l==k]
    pp <- sapply(HS,function(hsx){ q <- length(intersect(g,hsx))
      if(!q) 1 else phyper(q-1,length(hsx),U-length(hsx),length(g),lower.tail=FALSE) })
    names(HS)[which.min(pp)] })
  q <- p.adjust(pv,"BH")
  data.table(modules=length(ks),enriched=mean(q<.05),sets=uniqueN(best[q<.05])) }

HC <- rbindlist(lapply(c("raw","trunc"),function(m) rbindlist(lapply(unique(c(PWG,AUTO[m])),function(pw){
  ml <- tryCatch(mods(CC[[m]],X,pw,MCHG),error=function(z) NULL); if(is.null(ml)) return(NULL)
  rbindlist(lapply(seq_along(MCHG),function(j)
    cbind(data.table(tissue=tis,mat=m,power=pw,mergeCutHeight=MCHG[j],
                     is_auto=(pw==AUTO[m])),hall(ml[[j]])))) }))))
fwrite(HC,sprintf("results/gtex/gtex_t%d_hallmark.csv",ti))
cat("\n== (c) Hallmark recovery (full data) ==\n")
print(dcast(HC,mat+power~mergeCutHeight,value.var="sets"))
cat("--- fraction of modules significantly enriched ---\n")
print(dcast(HC,mat+power~mergeCutHeight,value.var="enriched"))

## ---- 5. pre-registered verdict ---------------------------------------------
cat("\n################ pre-registered verdict ################\n")
cliff <- function(m,mc){ d <- SS[mat==m&mergeCutHeight==mc]
  au <- d[power==AUTO[m],ARI]; bs <- max(d$ARI); bp <- d[which.max(ARI),power]
  list(auto=AUTO[m],auto_ari=au,best=bs,best_power=bp,cliff=(length(au)==1 && au < .8*bs)) }
for(mc in MCHG) for(m in c("raw","trunc")){ z <- cliff(m,mc)
  cat(sprintf("mch %.2f %-5s: auto power %2d -> ARI %.4f | best power %2d -> ARI %.4f | cliff(<0.8x): %s\n",
    mc,m,z$auto,ifelse(length(z$auto_ari),z$auto_ari,NA),z$best_power,z$best,z$cliff)) }
pr <- SS[mat=="trunc"&power==12&mergeCutHeight==.45]
df <- SS[mat=="raw"&power==AUTO["raw"]&mergeCutHeight==.25]
cat(sprintf("\nsecondary: default (raw/auto %d/mch .25) ARI %.4f vs prescription (trunc/12/mch .45) ARI %.4f\n",
  AUTO["raw"],ifelse(nrow(df),df$ARI,NA),ifelse(nrow(pr),pr$ARI,NA)))
hd <- HC[mat=="raw"&power==AUTO["raw"]&mergeCutHeight==.25]; hp <- HC[mat=="trunc"&power==12&mergeCutHeight==.45]
cat(sprintf("secondary: Hallmark sets recovered  default %s vs prescription %s\n",
  ifelse(nrow(hd),hd$sets,NA),ifelse(nrow(hp),hp$sets,NA)))
cat("#######################################################\n\ndone 108_gtex tissue",ti,tis,"\n")
