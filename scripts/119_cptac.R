# CPTAC proteome check. Rules fixed in results/check/判定基準_CPTACプロテオーム_計算前.md
# before any expression value was read. Two arms only (automation was dropped on 2026-12-16).
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax            # the 97/41 header below redefines clean()
s97 <- readLines("scripts/97_geo2_run.R")
eval(parse(text=paste(s97[1:(grep("^scores <- function",s97)-1)],collapse="\n")))   # ldcp
dir.create("results/cptacprot",showWarnings=FALSE)
REPS <- 20L; PWG <- c(4:12,14,16,18); NTOP <- 2000L
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
TYPES <- sub("\\.genes\\.csv$","",basename(Sys.glob("data/cptac/*.genes.csv")))

prep <- function(t){ z <- ldcp(t); M <- z$M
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
  if(is.null(dim(pv))) pv <- matrix(pv,nrow=1)
  best <- colnames(pv)[apply(pv,1,which.min)]; q <- p.adjust(apply(pv,1,min),"BH")
  list(sets=uniqueN(best[q<.05]),frac=mean(q<.05)) }

cmats <- function(Xs){ Z <- zs5(Xs); n <- nrow(Z); pp <- ncol(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(pp/n))^2, shmax5(Z,5))
  list(raw=clean5(ee,"raw",edge,pp,n)$C, trunc=clean5(ee,"trunc",edge,pp,n)$C, edge=edge,
       k=sum(ee$values>edge)) }

one <- function(t){ X <- prep(t); N <- nrow(X); p <- ncol(X)
  if(N < 100) return(data.table(type=t,arm="SKIP",N=N))
  cm <- cmats(X)
  f <- pickSoftThreshold.fromSimilarity((1+cm$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  ft <- as.data.table(f$fitIndices); pa <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  r2max <- max(ft[["SFT.R.sq"]])
  ld <- mmerge(cut0(cm$raw,X,pa),X,.25); lp <- mmerge(cut0(cm$trunc,X,12L),X,.45)
  hd <- hall(ld,colnames(X)); hp <- hall(lp,colnames(X))
  # split-half ARI, per power, both arms
  set.seed(20261216L+sum(utf8ToInt(t)))
  SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
  SH <- rbindlist(lapply(1:REPS,function(r){
    hv <- lapply(1:2,function(h){ idx <- SP[[r]][[h]]; Xi <- X[idx,,drop=FALSE]; ci <- cmats(Xi)
      fi <- pickSoftThreshold.fromSimilarity((1+ci$raw)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
      pai <- if(is.na(fi$powerEstimate)) 18L else as.integer(fi$powerEstimate)
      list(default=mmerge(cut0(ci$raw,Xi,pai),Xi,.25), prescription=mmerge(cut0(ci$trunc,Xi,12L),Xi,.45),
           pa=pai) })
    rbindlist(lapply(c("default","prescription"),function(a)
      data.table(rep=r,arm=a,ari=ari(hv[[1]][[a]],hv[[2]][[a]]),
        mods=mean(c(nm(hv[[1]][[a]]),nm(hv[[2]][[a]]))),pa=mean(c(hv[[1]]$pa,hv[[2]]$pa))))) }))
  # cliff check: raw across the whole power sweep (mch 0.25)
  SW <- rbindlist(lapply(PWG,function(pw) data.table(power=pw,
    ari=mean(sapply(1:min(REPS,10L),function(r){
      la <- mmerge(cut0(cmats(X[SP[[r]][[1]],,drop=FALSE])$raw,X[SP[[r]][[1]],,drop=FALSE],pw),X[SP[[r]][[1]],,drop=FALSE],.25)
      lb <- mmerge(cut0(cmats(X[SP[[r]][[2]],,drop=FALSE])$raw,X[SP[[r]][[2]],,drop=FALSE],pw),X[SP[[r]][[2]],,drop=FALSE],.25)
      ari(la,lb) })))))
  best <- SW[which.max(ari)]
  au <- SH[arm=="default",mean(ari)]
  rbindlist(list(
    data.table(type=t,N=N,p=p,arm="default",power=pa,mch=.25,modules=nm(ld),hall_sets=hd$sets,
      ari_sh=round(SH[arm=="default",mean(ari)],4),mods_sh=round(SH[arm=="default",mean(mods)],2),
      r2max=round(r2max,3),r2_reached=r2max>=.8,k=cm$k,
      best_power=best$power,best_ari=round(best$ari,4),cliff=(au < .8*best$ari)),
    data.table(type=t,N=N,p=p,arm="prescription",power=12L,mch=.45,modules=nm(lp),hall_sets=hp$sets,
      ari_sh=round(SH[arm=="prescription",mean(ari)],4),mods_sh=round(SH[arm=="prescription",mean(mods)],2),
      r2max=round(r2max,3),r2_reached=r2max>=.8,k=cm$k,
      best_power=best$power,best_ari=round(best$ari,4),cliff=NA)),fill=TRUE) }

cat("CPTAC types:",paste(TYPES,collapse=", "),"\ncores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(TYPES,function(t) tryCatch(one(t),error=function(e) data.table(type=t,arm="ERR",err=conditionMessage(e))),
  mc.cores=min(nc,5),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/cptacprot/cptac_prot.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(type,err)])
if(nrow(R[arm=="SKIP"])) { cat("\nskipped (N<100):\n"); print(R[arm=="SKIP",.(type,N)]) }
D <- R[is.na(err)&arm!="SKIP"]
cat("\n== split-half ARI by tumour type ==\n")
print(dcast(D,type+N+k~arm,value.var="ari_sh"))
cat("\n== modules (split halves) ==\n"); print(dcast(D,type~arm,value.var="mods_sh"))
cat("\n== Hallmark sets recovered ==\n"); print(dcast(D,type~arm,value.var="hall_sets"))
cat("\n== summary ==\n")
print(D[,.(types=.N,ARI=round(mean(ari_sh),4),mods=round(mean(mods_sh),2),hall=round(mean(hall_sets),2)),by=arm])
w <- dcast(D,type~arm,value.var="ari_sh")
cat("\n################ pre-registered verdict ################\n")
cat(sprintf("prescription beats default in %d of %d tumour types\n",sum(w$prescription>w$default),nrow(w)))
cat(sprintf("=> primary: %s\n", if(sum(w$prescription>w$default)>nrow(w)/2) "reproduced in the proteome" else "NOT reproduced in the proteome"))
h <- dcast(D,type~arm,value.var="hall_sets")
cat(sprintf("Hallmark: prescription >= default in %d of %d\n",sum(h$prescription>=h$default),nrow(h)))
cat(sprintf("cliff (raw auto < 0.8x best): %d of %d\n",sum(D[arm=="default",cliff],na.rm=TRUE),nrow(w)))
cat(sprintf("R2 never reaches 0.8: %d of %d\n",sum(!D[arm=="default",r2_reached]),nrow(w)))
cat("#######################################################\n\ndone 119_cptac\n")
