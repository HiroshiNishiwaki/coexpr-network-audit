# Parameter-free rules for soft power and mergeCutHeight.
# Rules fixed in results/check/判定基準_自動規則_計算前.md before any result was read.
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))   # libs, nc, helpers, gen3, ev2, SIZES, SMALL
dir.create("results/sim",showWarnings=FALSE)
REP <- 25L; PRANGE <- c(4L,18L); MCH_GRID <- seq(.05,.80,by=.05)

## ---- noise floor of the correlation distribution (gene-wise shuffles) ------
nullq <- function(Z,B=5L,q=.95){ n <- nrow(Z); p <- ncol(Z)
  v <- sapply(1:B,function(b){ Zs <- apply(Z,2,sample); Cs <- crossprod(Zs)/n
    quantile(abs(Cs[upper.tri(Cs)]),q,names=FALSE) }); mean(v) }

clampP <- function(x) as.integer(min(PRANGE[2],max(PRANGE[1],ceiling(x))))

## ---- power rules -----------------------------------------------------------
# P-A / P-B : signal-to-noise rule.  ((1+s95)/(1+c99))^P <= eps
p_snr <- function(C,s95,eps){ off <- abs(C[upper.tri(C)]); c99 <- quantile(off,.99,names=FALSE)
  if(!(c99>s95)) return(PRANGE[2])
  clampP(log(eps)/log((1+s95)/(1+c99))) }
# P-C : WGCNA's own median connectivity, first power where median.k < 1% of p
p_medk <- function(C){ S <- (1+C)/2
  f <- pickSoftThreshold.fromSimilarity(S,powerVector=PRANGE[1]:PRANGE[2],RsquaredCut=.8,verbose=0)
  ft <- as.data.table(f$fitIndices); i <- which(ft[["median.k."]] < .01*ncol(C))
  if(!length(i)) PRANGE[2] else clampP(ft$Power[i[1]]) }
# reference: WGCNA's scale-free R^2 rule
p_auto <- function(C){ S <- (1+C)/2
  e <- pickSoftThreshold.fromSimilarity(S,powerVector=PRANGE[1]:PRANGE[2],RsquaredCut=.8,verbose=0)$powerEstimate
  if(is.na(e)) PRANGE[2] else as.integer(e) }

## ---- cut (before merging): identical to the existing pipeline --------------
cut0 <- function(C,X,P){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2L,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc()
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k)
    sv <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]; r <- as.numeric(cor(X[,i],sv)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  l0 }

MEs <- function(l,X){ ks <- setdiff(sort(unique(l)),0)
  if(!length(ks)) return(NULL)
  M <- sapply(ks,function(k){ i <- which(l==k); svd(scale(X[,i]),nu=1,nv=0)$u[,1] })
  colnames(M) <- as.character(ks); M }

## ---- M-C : two modules are one module if their union is rank-1 under MP -----
merge_mp <- function(l,X,Z){ n <- nrow(Z); l <- l
  for(pass in 1:20){ ks <- setdiff(sort(unique(l)),0); if(length(ks)<2) break
    M <- MEs(l,X); R <- abs(cor(M)); diag(R) <- 0
    pr <- which(upper.tri(R),arr.ind=TRUE); pr <- pr[order(-R[upper.tri(R)]),,drop=FALSE]
    did <- FALSE
    for(z in seq_len(nrow(pr))){ a <- ks[pr[z,1]]; b <- ks[pr[z,2]]
      idx <- which(l==a|l==b); m <- length(idx)
      ev <- eigen(crossprod(Z[,idx,drop=FALSE])/n,symmetric=TRUE,only.values=TRUE)$values
      if(sum(ev > (1+sqrt(m/n))^2) <= 1){ l[l==b] <- a; did <- TRUE; break } }
    if(!did) break }
  as.integer(l) }

## ---- M-A : largest gap in the eigengene dendrogram -------------------------
merge_gap <- function(l,X){ M <- MEs(l,X); if(is.null(M)||ncol(M)<3) return(list(l=as.integer(l),mch=NA_real_))
  d <- as.dist(1-abs(cor(M))); h <- fastcluster::hclust(d,"average"); hh <- sort(h$height)
  g <- diff(hh); i <- which.max(g); mc <- (hh[i]+hh[i+1])/2
  l2 <- if(nm(l)>1) as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors) else as.integer(l)
  list(l=l2,mch=mc) }

## ---- M-B : cut height maximising the average silhouette --------------------
sil_of <- function(l,X){ M <- MEs(l,X); if(is.null(M)||ncol(M)<2) return(-Inf)
  g <- which(l!=0); if(!length(g)) return(-Inf)
  D <- 1-abs(cor(X[,g,drop=FALSE],M))                      # gene x module distance
  own <- match(as.character(l[g]),colnames(M))
  a <- D[cbind(seq_along(g),own)]
  D2 <- D; D2[cbind(seq_along(g),own)] <- Inf; b <- apply(D2,1,min)
  mean((b-a)/pmax(a,b)) }
merge_sil <- function(l,X){ if(nm(l)<2) return(list(l=as.integer(l),mch=NA_real_))
  cand <- lapply(MCH_GRID,function(mc) tryCatch(as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors),
                                                error=function(z) NULL))
  sc <- sapply(cand,function(z) if(is.null(z)) -Inf else sil_of(z,X))
  i <- which.max(sc); list(l=cand[[i]],mch=MCH_GRID[i]) }

mmerge <- function(l,X,mc){ if(nm(l)>1) as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors) else as.integer(l) }

## ---- one run ----------------------------------------------------------------
one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); s95 <- nullq(Z)
  Cr <- clean(ee,"raw",edge,p,N)$C; Ct <- clean(ee,"trunc",edge,p,N)$C
  out <- list()
  # 1. WGCNA default
  pa_r <- p_auto(Cr); l <- mmerge(cut0(Cr,X,pa_r),X,.25)
  out[[1]] <- cbind(data.table(arm="default",power=pa_r,mch=.25),ev2(l,truth))
  # powers from the candidate rules, on the truncated matrix
  PA <- p_snr(Ct,s95,.05); PB <- p_snr(Ct,s95,1/p); PC <- p_medk(Ct); PAUT <- p_auto(Ct)
  need <- unique(c(12L,PA,PB,PC)); L0 <- lapply(need,function(pw) cut0(Ct,X,pw)); names(L0) <- as.character(need)
  gl <- function(pw) L0[[as.character(pw)]]
  # 2. current prescription
  out[[2]] <- cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(gl(12L),X,.45),truth))
  # 3-5. P rules x M-C
  for(nmv in list(c("auto_AC",PA),c("auto_BC",PB),c("auto_CC",PC))){
    pw <- as.integer(nmv[2]); lm <- merge_mp(gl(pw),X,Z)
    out[[length(out)+1]] <- cbind(data.table(arm=nmv[1],power=pw,mch=NA_real_),ev2(lm,truth)) }
  # 6-7. P-A x M-A, M-B
  ga <- merge_gap(gl(PA),X); out[[length(out)+1]] <- cbind(data.table(arm="auto_AA",power=PA,mch=ga$mch),ev2(ga$l,truth))
  gb <- merge_sil(gl(PA),X); out[[length(out)+1]] <- cbind(data.table(arm="auto_AB",power=PA,mch=gb$mch),ev2(gb$l,truth))
  cbind(rbindlist(out,fill=TRUE),data.table(s95=s95,edge=edge,k=sum(ee$values>edge),p_auto_trunc=PAUT)) }

## ---- grid --------------------------------------------------------------------
G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim5_auto.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])

D <- R[is.na(err)]
S <- D[,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),det=round(mean(detected),3),
          false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),
          power=round(mean(power),2),mch=round(mean(mch,na.rm=TRUE),3)),by=arm][order(-ARI)]
cat("\n== all arms (100 runs, realistic conditions) ==\n"); print(S)
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
cat("\n== power chosen by each rule ==\n")
print(D[,.(mean=round(mean(power),2),min=min(power),max=max(power)),by=arm][order(arm)])
cat("\n== effective rank k and noise floor ==\n")
print(D[arm=="prescription",.(k=round(mean(k),1),s95=round(mean(s95),4),R2_auto_on_trunc=round(mean(p_auto_trunc),2)),by=.(n,rho)])
cat("\n== cut height chosen by M-A / M-B, and module counts after M-C ==\n")
print(D[arm %in% c("auto_AA","auto_AB"),.(mch_mean=round(mean(mch,na.rm=TRUE),3),mch_sd=round(sd(mch,na.rm=TRUE),3)),by=arm])

cat("\n################ pre-registered verdict ################\n")
pr <- D[arm=="prescription"]; df <- D[arm=="default"]
key <- function(x) paste(x$n,x$rho,x$rep,sep="_")
for(a in c("auto_AC","auto_BC","auto_CC","auto_AA","auto_AB")){ z <- D[arm==a]
  m <- merge(z[,.(k=key(.SD),ari_a=ari),.SDcols=c("n","rho","rep")],
             pr[,.(k=key(.SD),ari_p=ari),.SDcols=c("n","rho","rep")],by="k")
  m2 <- merge(z[,.(k=key(.SD),ari_a=ari),.SDcols=c("n","rho","rep")],
              df[,.(k=key(.SD),ari_d=ari),.SDcols=c("n","rho","rep")],by="k")
  w1 <- suppressWarnings(wilcox.test(m$ari_a,m$ari_p,paired=TRUE)$p.value)
  w2 <- suppressWarnings(wilcox.test(m2$ari_a,m2$ari_d,paired=TRUE)$p.value)
  c1 <- mean(z$ari) >= .95*mean(pr$ari)
  c2 <- (mean(m2$ari_a) > mean(m2$ari_d)) && !is.na(w2) && w2 < .05
  cat(sprintf("%-9s ARI %.4f (presc %.4f, ratio %.3f, paired p %.3g) | vs default %.4f (p %.3g) | (i) %s (ii) %s -> %s\n",
    a,mean(z$ari),mean(pr$ari),mean(z$ari)/mean(pr$ari),w1,mean(m2$ari_d),w2,c1,c2,
    if(c1&&c2) "PASS" else "fail")) }
cat("#######################################################\n\ndone 109_auto\n")
