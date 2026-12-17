# Step 5a: TCGA 33 cancers under the frozen fully-automatic rule auto_BA
# (frozen in results/check/判定基準_自動規則_計算前.md 追記4), vs WGCNA defaults and the hand-tuned prescription.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
s80 <- readLines("scripts/80_pancan_rw.R")
eval(parse(text=paste(s80[grep("^jac1 <- function",s80):(grep("^one <- function",s80)-1)],collapse="\n")))
dir.create("results/auto",showWarnings=FALSE); set.seed(20261216); NPERM <- 200
ty <- c("HNSC",readLines("data/types.txt"))

## ---- the frozen rule's two components -------------------------------------
nullq <- function(Z,B=5L,q=.95){ n <- nrow(Z)
  mean(sapply(1:B,function(b){ Zs <- apply(Z,2,sample); Cs <- crossprod(Zs)/n
    quantile(abs(Cs[upper.tri(Cs)]),q,names=FALSE) })) }
p_snr <- function(C,s95,eps){ off <- abs(C[upper.tri(C)]); c99 <- quantile(off,.99,names=FALSE)
  if(!(c99>s95)) return(18L)
  as.integer(min(18,max(4,ceiling(log(eps)/log((1+s95)/(1+c99)))))) }

cut0 <- function(C,X,P){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc()
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]
    r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  l0 }
MEmat <- function(l,X){ ks <- setdiff(sort(unique(l)),0); if(!length(ks)) return(NULL)
  M <- sapply(ks,function(k) svd(scale(X[,which(l==k)]),nu=1,nv=0)$u[,1]); colnames(M) <- as.character(ks); M }
merge_gap <- function(l,X){ M <- MEmat(l,X); if(is.null(M)||ncol(M)<3) return(list(l=as.integer(l),mch=NA_real_))
  hh <- sort(fastcluster::hclust(as.dist(1-abs(cor(M))),"average")$height)
  g <- diff(hh); i <- which.max(g); mc <- (hh[i]+hh[i+1])/2
  list(l=if(nm(l)>1) as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors) else as.integer(l),mch=mc) }
mmerge <- function(l,X,mc) if(nm(l)>1) as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors) else as.integer(l)

one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X)
  pats <- rownames(X); CT <<- t
  e <- eig(X); sv <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(sv$Z,5)); s95 <- nullq(sv$Z)
  Cr <- clean(e,"raw")$C; Ct <- clean(e,"trunc",edge)$C
  pa <- official(X)$P; if(is.na(pa)) pa <- 18
  PB <- p_snr(Ct,s95,1/p)
  arms <- list()
  ld <- mmerge(cut0(Cr,X,pa),X,.25);            arms$default      <- list(l=ld,power=pa, mch=.25)
  l12 <- cut0(Ct,X,12L)
  arms$prescription <- list(l=mmerge(l12,X,.45),power=12L,mch=.45)
  ga <- merge_gap(l12,X);                       arms$semi_A       <- list(l=ga$l,power=12L,mch=ga$mch)
  gb <- merge_gap(cut0(Ct,X,PB),X);             arms$auto_BA      <- list(l=gb$l,power=PB, mch=gb$mch)
  rbindlist(lapply(names(arms),function(a){ z <- arms[[a]]; cx <- coxq(z$l,X,pats)
    v <- permnull(z$l,X,pats,NPERM)
    data.table(type=t,N=N,arm=a,power=z$power,mch=round(z$mch,3),modules=nm(z$l),genes=sum(z$l>0),
      n_prog=if(is.null(cx)) 0L else sum(cx$q<.05), best_q=if(is.null(cx)) NA_real_ else min(cx$q,na.rm=TRUE),
      perm_mean=mean(v),perm_fpr=mean(v>0),edge=edge,s95=s95,auto_power_R2=pa) }),fill=TRUE) }

cat("cancers:",length(ty),"\n"); flush.console()
R <- rbindlist(mclapply(ty,function(t) tryCatch(one(t),error=function(e) data.table(type=t,arm="ERR",err=conditionMessage(e))),
  mc.cores=6,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/auto/tcga33_auto4.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(type,err)])
D <- R[is.na(err)]
cat("\n== per-arm totals across",uniqueN(D$type),"cancers ==\n")
print(D[,.(cancers_with_hit=sum(n_prog>0),prognostic_modules=sum(n_prog),mean_modules=round(mean(modules),2),
  mean_power=round(mean(power),2),mean_mch=round(mean(mch,na.rm=TRUE),3),
  perm_mean=round(mean(perm_mean),3),perm_fpr=round(mean(perm_fpr),4)),by=arm])
cat("\n== values auto_BA chose per cancer ==\n")
print(D[arm=="auto_BA",.(type,N,power,mch,modules,n_prog,auto_power_R2)][order(type)])
cat("\n== per cancer: prognostic modules by arm ==\n")
print(dcast(D,type+N~arm,value.var="n_prog")[order(-auto_BA)])
cat("\ndone 113_tcga_auto\n")
