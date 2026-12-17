# Phase diagram: spectral descriptors of every cohort we have, to separate
# "safe even with WGCNA defaults" from "rescued by MP truncation" from "below the detection limit".
# Descriptors only; the outcome columns are joined from results already on disk.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
dir.create("results/phase",showWarnings=FALSE)
NTOP <- 2000L

desc <- function(X,src,co){ n <- nrow(X); p <- ncol(X)
  Z <- zs5(X); ee <- eigen(crossprod(Z)/n,symmetric=TRUE); v <- pmax(ee$values,0)
  mp <- (1+sqrt(p/n))^2; sh <- shmax5(Z,5); edge <- max(mp,sh)
  k <- sum(v>edge); above <- v[v>edge]
  f <- as.data.table(pickSoftThreshold.fromSimilarity((1+clean5(ee,"raw",edge,p,n)$C)/2,
        powerVector=c(4:12,14,16,18),RsquaredCut=.8,verbose=0)$fitIndices)
  data.table(source=src,cohort=co,n=n,p=p,gamma=p/n,
    lam1=v[1], lam1_frac=v[1]/sum(v),                       # how much variance the first eigenvalue holds
    mp_edge=mp, sh_edge=sh, edge=edge,
    k_edge=k,
    r_top=v[1]/edge,                                        # safety of the largest module
    r_last=if(k>0) min(above)/edge else NA_real_,           # the module sitting closest to the edge
    r_med=if(k>0) median(above)/edge else NA_real_,
    frac_near=if(k>0) mean(above/edge < 2) else NA_real_,   # fraction of detected structure in the rescue zone
    r2max=max(f$SFT.R.sq), r2_reaches=as.integer(max(f$SFT.R.sq)>=.8)) }

OUT <- list()
## ---- TCGA 33 cancers ----
s13 <- readLines("scripts/113_tcga_auto.R")
e13 <- new.env(); eval(parse(text=paste(s13[1:(grep("^## ---- the frozen rule",s13)-1)],collapse="\n")),e13)
ty <- c("HNSC",readLines("data/types.txt"))
OUT$tcga <- rbindlist(mclapply(ty,function(t) tryCatch(desc(e13$loadT(t,NTOP),"TCGA",t),
  error=function(e) data.table(source="TCGA",cohort=t,n=NA_integer_)),mc.cores=6),fill=TRUE)
cat("TCGA done\n"); flush.console()
## ---- external GEO cohorts ----
s14 <- readLines("scripts/114_ext_auto.R")
e14 <- new.env(); eval(parse(text=paste(s14[1:(grep("^gl <- strsplit",s14)-1)],collapse="\n")),e14)
OUT$ext <- rbindlist(mclapply(e14$COH,function(co) tryCatch(desc(e14$prep(co),"GEO_ext",co),
  error=function(e) data.table(source="GEO_ext",cohort=co,n=NA_integer_)),mc.cores=6),fill=TRUE)
cat("external done\n"); flush.console()
## ---- non-cancer cohorts ----
s128 <- readLines("scripts/128_noncancer.R")
e28 <- new.env(); eval(parse(text=paste(s128[1:(grep("^cmats <- function",s128)-1)],collapse="\n")),e28)
OUT$nc <- rbindlist(lapply(names(e28$LOAD),function(co) tryCatch(desc(e28$prep(co),"non_cancer",co),
  error=function(e) data.table(source="non_cancer",cohort=co,n=NA_integer_))),fill=TRUE)
cat("non-cancer done\n"); flush.console()

P <- rbindlist(OUT,fill=TRUE)
fwrite(P,"results/phase/descriptors.csv")
cat("\n== descriptors ==\n")
print(P[!is.na(n),.(source,cohort,n,gamma=round(gamma,2),lam1_frac=round(lam1_frac,3),k=k_edge,
  r_top=round(r_top,1),r_last=round(r_last,2),frac_near=round(frac_near,2),
  r2max=round(r2max,3))][order(source,-n)])

## ---- join the outcomes already measured ----
j <- function(f,key,...) if(file.exists(f)) fread(f) else NULL
ex <- j("results/auto/ext_auto.csv"); tc <- j("results/auto/tcga33_auto4.csv"); ncv <- j("results/noncancer/noncancer.csv")
res <- list()
if(!is.null(ex)) res$ext <- dcast(ex[arm %in% c("default","prescription")],cohort~arm,value.var="ari_sh")[
  ,.(source="GEO_ext",cohort,gain=prescription-default)]
if(!is.null(ncv)) res$nc <- dcast(ncv[arm %in% c("default","prescription")],cohort~arm,value.var="ari_sh")[
  ,.(source="non_cancer",cohort,gain=prescription-default)]
if(!is.null(tc)) res$tcga <- dcast(tc[arm %in% c("default","prescription")],type~arm,value.var="n_prog")[
  ,.(source="TCGA",cohort=type,gain=prescription-default)]
RS <- rbindlist(res,fill=TRUE)
M <- merge(P,RS,by=c("source","cohort"),all.x=TRUE)
fwrite(M,"results/phase/phase.csv")
cat("\n== descriptors vs benefit (gain: ARI difference for cohorts, prognostic-module difference for TCGA) ==\n")
print(M[!is.na(gain) & !is.na(r_last),.(source,cohort,n,gamma=round(gamma,2),lam1_frac=round(lam1_frac,3),
  r_last=round(r_last,2),frac_near=round(frac_near,2),r2max=round(r2max,3),gain=round(gain,3))][order(source,-gain)])
for(s in unique(M[!is.na(gain),source])){ z <- M[source==s & !is.na(gain) & !is.na(r_last)]
  if(nrow(z)>4) cat(sprintf("\n%s (n=%d): Spearman(gain, lam1_frac)=%.3f  (gain, r_last)=%.3f  (gain, frac_near)=%.3f  (gain, r2max)=%.3f\n",
    s,nrow(z),cor(z$gain,z$lam1_frac,method="spearman"),cor(z$gain,z$r_last,method="spearman"),
    cor(z$gain,z$frac_near,method="spearman"),cor(z$gain,z$r2max,method="spearman"))) }
