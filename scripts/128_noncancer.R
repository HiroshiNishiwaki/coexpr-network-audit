# Non-cancer large disease cohorts. Rules frozen in results/check/判定基準_非がんコホート_計算前.md
# (including 追記1, written after seeing only column names and gene-id format).
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
source("scripts/peel_core.R")
dir.create("results/noncancer",showWarnings=FALSE)
REPS <- 20L; PWG <- c(4:12,14,16,18); NTOP <- 2000L; PW <- 12L; MCH <- .45
DD <- "data/noncancer"
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)
hall <- function(l,gn){ U <- length(gn); ks <- setdiff(sort(unique(l)),0)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  if(!length(ks)||!length(HS)) return(0L)
  pv <- t(sapply(ks,function(k){ g <- gn[l==k]
    sapply(HS,function(h){ q <- length(intersect(g,h))
      if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) }) }))
  best <- colnames(pv)[apply(pv,1,which.min)]; q <- p.adjust(apply(pv,1,min),"BH")
  uniqueN(best[q<.05]) }

## ---- loaders: one sample per patient / one tissue only, exactly as frozen -------------
load_193677 <- function(){ M <- as.matrix(data.table::fread(cmd=paste0("zcat ",DD,"/GSE193677/counts.txt.gz"),
    header=TRUE),rownames=1)
  pat <- sub("^MSCCR_reGRID_([^_]+)_Biopsy_.*$","\\1",colnames(M))
  keep <- !duplicated(pat); M <- M[,keep,drop=FALSE]; colnames(M) <- pat[keep]; M }
load_205672 <- function(){ d <- data.table::fread(cmd=paste0("zcat ",DD,"/GSE205672/fpkm.txt.gz"),header=TRUE)
  cn <- names(d); sel <- grep("_PBMC_unstim_(HC|SS)_FPKM$",cn,value=TRUE)
  M <- as.matrix(d[,..sel]); rownames(M) <- make.unique(as.character(d[["SymbolID"]])); M }
load_141910 <- function(){ td <- file.path(DD,"GSE141910","x"); dir.create(td,showWarnings=FALSE)
  if(!length(list.files(td))) system(paste("tar -xf",file.path(DD,"GSE141910","raw.tar"),"-C",td))
  fs <- list.files(td,full.names=TRUE)
  L <- lapply(fs,function(f){ z <- data.table::fread(cmd=paste("zcat",f),header=TRUE)
    setnames(z,c("gene","val")); z })
  gn <- Reduce(intersect,lapply(L,`[[`,"gene"))
  M <- sapply(L,function(z) z[match(gn,z$gene)][["val"]]); rownames(M) <- gn
  colnames(M) <- sub("^GSM[0-9]+_","",sub("\\.csv\\.gz$","",basename(fs))); M }
LOAD <- list(GSE193677=load_193677,GSE205672=load_205672,GSE141910=load_141910)

prep <- function(co){ M <- LOAD[[co]]()
  storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(max(M,na.rm=TRUE) > 100) { lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }   # counts/FPKM -> log2 CPM-like
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }

cmats <- function(Xs){ Z <- zs(Xs); n <- nrow(Z); pp <- ncol(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(pp/n))^2, shmax(Z,5))
  list(raw=clean(ee,"raw",edge,pp,n)$C, trunc=clean(ee,"trunc",edge,pp,n)$C, edge=edge) }

arms <- function(cm,Xs,pa){ list(
  default      = list(l=mmerge(cut0(cm$raw,Xs,pa),Xs,.25), power=pa,  rounds=1L),
  raw12        = list(l=mmerge(cut0(cm$raw,Xs,PW),Xs,MCH), power=PW,  rounds=1L),
  prescription = list(l=mmerge(cut0(cm$trunc,Xs,PW),Xs,MCH),power=PW, rounds=1L),
  peel_residual= { py <- pk_peel(Xs,cut0,mmerge,PW,MCH,"Y"); list(l=py$l,power=PW,rounds=py$rounds) }) }

one <- function(co){ X <- prep(co); N <- nrow(X); p <- ncol(X)
  cm <- cmats(X)
  f <- pickSoftThreshold.fromSimilarity((1+cm$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  pa <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  r2max <- max(as.data.table(f$fitIndices)[["SFT.R.sq"]])
  A <- arms(cm,X,pa)
  hv <- if(co=="GSE205672") sapply(A,function(z) hall(z$l,colnames(X))) else setNames(rep(NA_integer_,length(A)),names(A))
  set.seed(20261216L+sum(utf8ToInt(co)))
  SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
  SH <- rbindlist(mclapply(1:REPS,function(r){
    hs <- lapply(1:2,function(h){ ii <- SP[[r]][[h]]; Xs <- X[ii,,drop=FALSE]; cs <- cmats(Xs)
      fa <- pickSoftThreshold.fromSimilarity((1+cs$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
      p2 <- if(is.na(fa$powerEstimate)) 18L else as.integer(fa$powerEstimate)
      lapply(arms(cs,Xs,p2),`[[`,"l") })
    rbindlist(lapply(names(hs[[1]]),function(a) data.table(arm=a,r=r,ari=ari(hs[[1]][[a]],hs[[2]][[a]]))))
  },mc.cores=min(nc,10),mc.preschedule=FALSE),fill=TRUE)
  rbindlist(lapply(names(A),function(a){ z <- A[[a]]
    data.table(cohort=co,N=N,p=p,arm=a,power=z$power,rounds=z$rounds,modules=nm(z$l),
      genes=sum(z$l>0),hall_sets=hv[[a]],ari_sh=mean(SH[arm==a,ari],na.rm=TRUE),
      r2max=r2max,auto_power=pa) }),fill=TRUE) }

R <- rbindlist(lapply(names(LOAD),function(co){ cat("== ",co,"\n"); flush.console()
  tryCatch(one(co),error=function(e) data.table(cohort=co,arm="ERR",err=conditionMessage(e))) }),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/noncancer/noncancer.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(cohort,err)])
D <- R[is.na(err)]
cat("\n== non-cancer cohorts: split-half ARI (20 splits) ==\n")
print(dcast(D,cohort+N+p+r2max+auto_power~arm,value.var="ari_sh"))
cat("\n== modules ==\n"); print(dcast(D,cohort~arm,value.var="modules"))
cat("\n== rounds (peel) and Hallmark sets ==\n"); print(D[,.(cohort,arm,rounds,hall_sets)])
cat("\n== means ==\n")
print(D[,.(cohorts=.N,ari=round(mean(ari_sh,na.rm=TRUE),4),modules=round(mean(modules),2)),by=arm])
cat("\nVERDICT (pre-set): prescription beats default in how many of 3 cohorts on split-half ARI?\n")
pr <- D[arm=="prescription"]; de <- D[arm=="default"]; pe <- D[arm=="peel_residual"]
m <- merge(pr[,.(cohort,pr=ari_sh)],de[,.(cohort,de=ari_sh)],by="cohort")
m <- merge(m,pe[,.(cohort,pe=ari_sh)],by="cohort"); print(m)
cat("prescription > default :",sum(m$pr>m$de),"/",nrow(m),
    " | peel_residual > prescription :",sum(m$pe>m$pr),"/",nrow(m),"\n")
