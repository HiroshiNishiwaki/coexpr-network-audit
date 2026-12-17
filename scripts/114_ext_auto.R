# External cohorts under the frozen automatic rule auto_BA.
# Rules fixed in results/check/判定基準_外部コホート自動規則_計算前.md before any value was read.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))   # libs, nullq, p_snr, p_auto, cut0, MEs, merge_gap, mmerge
clean5 <- clean; zs5 <- zs; shmax5 <- shmax   # 97/41 header below overwrites clean() with a 3-arg version
s97 <- readLines("scripts/97_geo2_run.R")
eval(parse(text=paste(s97[1:(grep("^scores <- function",s97)-1)],collapse="\n")))   # ldg, ldgse, ldcp
dir.create("results/auto",showWarnings=FALSE)
REPS <- 20L; PWG <- c(4:12,14,16,18); NTOP <- 2000L
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
COH <- c(list.files("data/geo/proc"),"GSE65858")

prep <- function(co){ z <- if(co=="GSE65858") ldgse() else ldg(co); M <- z$M
  M <- M[is.finite(rowSums(M)),,drop=FALSE]
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }

gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)
hall <- function(l,gn){ U <- length(gn); ks <- setdiff(sort(unique(l)),0)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  if(!length(ks)||!length(HS)) return(list(sets=0L,frac=NA_real_))
  pv <- t(sapply(ks,function(k){ g <- gn[l==k]
    sapply(HS,function(h){ q <- length(intersect(g,h))
      if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) }) }))
  best <- colnames(pv)[apply(pv,1,which.min)]; q <- p.adjust(apply(pv,1,min),"BH")
  list(sets=uniqueN(best[q<.05]),frac=mean(q<.05)) }

arms3 <- function(C_raw,C_tr,X,s95,pa,PB){
  l_d <- mmerge(cut0(C_raw,X,pa),X,.25)
  l12 <- cut0(C_tr,X,12L); l_p <- mmerge(l12,X,.45); ga <- merge_gap(l12,X)
  gb  <- merge_gap(cut0(C_tr,X,PB),X)
  list(default=list(l=l_d,power=pa,mch=.25),prescription=list(l=l_p,power=12L,mch=.45),
       semi_A=list(l=ga$l,power=12L,mch=ga$mch),
       auto_BA=list(l=gb$l,power=PB,mch=gb$mch)) }

cmats <- function(Xs){ Z <- zs5(Xs); n <- nrow(Z); pp <- ncol(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(pp/n))^2, shmax5(Z,5))
  list(raw=clean5(ee,"raw",edge,pp,n)$C, trunc=clean5(ee,"trunc",edge,pp,n)$C, s95=nullq(Z), edge=edge) }

one <- function(co){ X <- prep(co); N <- nrow(X); p <- ncol(X)
  if(N < 100) return(data.table(cohort=co,arm="SKIP",N=N))
  cm <- cmats(X)
  f <- pickSoftThreshold.fromSimilarity((1+cm$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  pa <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  r2max <- max(as.data.table(f$fitIndices)[["SFT.R.sq"]])
  PB <- p_snr(cm$trunc,cm$s95,1/p)
  A <- arms3(cm$raw,cm$trunc,X,cm$s95,pa,PB)
  hv <- lapply(A,function(z) hall(z$l,colnames(X)))
  # split-half
  set.seed(20261216L+sum(utf8ToInt(co)))
  SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
  sh <- rbindlist(lapply(1:REPS,function(r) rbindlist(lapply(1:2,function(h){
    idx <- SP[[r]][[h]]; Xi <- X[idx,,drop=FALSE]; ci <- cmats(Xi)
    fi <- pickSoftThreshold.fromSimilarity((1+ci$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
    pai <- if(is.na(fi$powerEstimate)) 18L else as.integer(fi$powerEstimate)
    PBi <- p_snr(ci$trunc,ci$s95,1/p); Ai <- arms3(ci$raw,ci$trunc,Xi,ci$s95,pai,PBi)
    rbindlist(lapply(names(Ai),function(a) data.table(rep=r,half=h,arm=a,l=list(Ai[[a]]$l),
      power=Ai[[a]]$power,mch=Ai[[a]]$mch))) }))))
  SH <- rbindlist(lapply(names(A),function(a) rbindlist(lapply(1:REPS,function(r){
    z <- sh[arm==a&rep==r]; if(nrow(z)<2) return(NULL)
    data.table(arm=a,rep=r,ari=ari(z$l[[1]],z$l[[2]]),mods=mean(c(nm(z$l[[1]]),nm(z$l[[2]]))),
      power=mean(z$power),mch=mean(z$mch,na.rm=TRUE)) }))))
  rbindlist(lapply(names(A),function(a){ s <- SH[arm==a]
    data.table(cohort=co,N=N,p=p,arm=a,power_full=A[[a]]$power,mch_full=round(A[[a]]$mch,3),
      modules_full=nm(A[[a]]$l),hall_sets=hv[[a]]$sets,hall_frac=round(hv[[a]]$frac,3),
      ari_sh=round(mean(s$ari),4),ari_sd=round(sd(s$ari),3),mods_sh=round(mean(s$mods),2),
      power_sh=round(mean(s$power),2),mch_sh=round(mean(s$mch,na.rm=TRUE),3),
      r2max_raw=round(r2max,3),r2_reached=r2max>=.8) }),fill=TRUE) }

cat("cohorts:",length(COH),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(COH,function(co) tryCatch(one(co),error=function(e) data.table(cohort=co,arm="ERR",err=conditionMessage(e))),
  mc.cores=min(nc,8),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/auto/ext_auto.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(cohort,err)])
if(nrow(R[arm=="SKIP"])) { cat("\nskipped (N<100):\n"); print(R[arm=="SKIP",.(cohort,N)]) }
D <- R[is.na(err)&arm!="SKIP"]
cat("\n== split-half ARI by cohort and arm ==\n")
print(dcast(D,cohort+N+modules_full~arm,value.var="ari_sh"))
cat("\n== modules (split halves) ==\n"); print(dcast(D,cohort~arm,value.var="mods_sh"))
cat("\n== values auto_BA chose (full data) ==\n")
print(D[arm=="auto_BA",.(cohort,N,power_full,mch_full,modules_full,hall_sets)][order(cohort)])
cat("\n== summary ==\n")
print(D[,.(cohorts=.N,ARI=round(mean(ari_sh),4),mods=round(mean(mods_sh),2),
  hall=round(mean(hall_sets),2),power=round(mean(power_full),2),mch=round(mean(mch_full,na.rm=TRUE),3)),by=arm])
cat("\n################ pre-registered verdict ################\n")
w <- dcast(D,cohort~arm,value.var="ari_sh")
cat(sprintf("cohorts where auto_BA beats default      : %d of %d\n",sum(w$auto_BA>w$default),nrow(w)))
cat(sprintf("cohorts where semi_A  beats default      : %d of %d\n",sum(w$semi_A>w$default),nrow(w)))
cat(sprintf("cohorts where auto_BA >= 0.95*prescription: %d of %d\n",sum(w$auto_BA>=.95*w$prescription),nrow(w)))
cat(sprintf("cohorts where semi_A  >= 0.95*prescription: %d of %d\n",sum(w$semi_A>=.95*w$prescription),nrow(w)))
cat(sprintf("cohorts where raw R2 never reaches 0.8   : %d of %d\n",
  sum(!D[arm=="default",r2_reached]),nrow(w)))
cat(sprintf("=> primary: %s\n", if(sum(w$auto_BA>w$default)>=8) "auto_BA better than WGCNA defaults on real data" else "no improvement demonstrated on real data"))
cat("#######################################################\n\ndone 114_ext_auto\n")
