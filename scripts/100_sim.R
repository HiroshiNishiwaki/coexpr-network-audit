# Analysis B: ground-truth simulation. Rules fixed in results/check/判定基準_シグネチャ対決と人工データ_計算前.md
setwd(".")
.libPaths(c("./Rlib",.libPaths()))
suppressMessages({library(data.table); library(parallel); library(WGCNA); library(fastcluster); library(dynamicTreeCut); library(matrixStats)})
options(stringsAsFactors=FALSE)
nc <- max(1,as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","8")))
dir.create("results/sim",showWarnings=FALSE)

## ---- helpers copied verbatim from the existing pipeline ----
nm <- function(l) length(setdiff(unique(l),0))
zs <- function(X){ Z <- scale(X); Z[is.na(Z)] <- 0; Z }
svdv <- function(X){ Z <- zs(X); N <- nrow(Z); G <- tcrossprod(Z)/N; e <- eigen(G,symmetric=TRUE); list(Z=Z,ev=e$values,u=e$vectors,N=N) }
shmax <- function(Z,k=5) max(sapply(1:k,function(i) eigen(tcrossprod(apply(Z,2,sample))/nrow(Z),TRUE,only.values=TRUE)$values[1]))
pwv <- c(1:10,seq(12,30,2))
official <- function(X,P=NULL){ est <- NA; if(is.null(P)){ P <- pickSoftThreshold(X,powerVector=pwv,networkType="signed",RsquaredCut=.8,verbose=0,blockSize=ncol(X))$powerEstimate; est <- !is.na(P); if(!est) P <- 12 }
  b <- blockwiseModules(X,power=P,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=ncol(X)+1,minModuleSize=30,mergeCutHeight=.25,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE); list(l=as.integer(b$colors),P=P,est=est) }
fromcor <- function(C,X,P=NULL){ S <- (1+C)/2; est <- NA; if(is.null(P)){ P <- pickSoftThreshold.fromSimilarity(S,powerVector=pwv,RsquaredCut=.8,verbose=0,blockSize=ncol(C))$powerEstimate; est <- !is.na(P); if(!est) P <- 12 }
  A <- S^P; dimnames(A) <- NULL; T <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-T; h <- fastcluster::hclust(as.dist(d),"average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); if(any(l>0)){
   for(k in setdiff(unique(l),0)){ i <- which(l==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]; r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r; if(sum(r>.5)<10) l[i] <- 0L else { l[i[r<.3]] <- 0L; if(sum(l==k)<30) l[l==k] <- 0L } }
   if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=.25,verbose=0)$colors) }; list(l=l,P=P,est=est) }
rie_vals <- function(lam,q,N){ p <- length(lam); eta <- N^(-.5); z <- complex(real=lam,imaginary=-eta)
  g <- sapply(seq_along(z),function(i) sum(1/(z[i]-lam[-i]))/p); xi <- lam/Mod(1-q+q*z*g)^2; Re(xi) }
lw_vals <- function(lam,N){ p <- length(lam); o <- order(lam); ls <- lam[o]; ip <- min(p,N-1); l <- ls[(p-ip+1):p]; q <- ip/N
  h <- N^(-1/3); H <- outer(l,l,function(a,b) (a-b)/(b*h)); Hs <- outer(l,l,function(a,b) (a+b)/(b*h))
  ft <- rowMeans(sqrt(pmax(4*h^2-H^2,0))/(2*pi*h*outer(rep(1,ip),l)))
  Hft <- rowMeans((sign(H)*sqrt(pmax(H^2-4*h^2,0))-H)/(2*pi*h*outer(rep(1,ip),l))) +
         rowMeans((sign(Hs)*sqrt(pmax(Hs^2-4*h^2,0))-Hs)/(2*pi*h*outer(rep(1,ip),l)))
  dn <- (pi*q*l*ft)^2 + (1-q-pi*q*l*Hft)^2; out <- ls; out[(p-ip+1):p] <- l/dn
  if(p>ip) out[1:(p-ip)] <- 0
  r <- numeric(p); r[o] <- out; r }
clean <- function(e,kind,edge=NULL,p,N){ lam <- e$values; q <- p/N
  v <- switch(kind, rie=rie_vals(lam,q,N), lw=lw_vals(lam,N),
    clip={ k <- sum(lam>edge); l <- lam; if(k<p) l[(k+1):p] <- mean(lam[(k+1):p]); l },
    trunc={ k <- sum(lam>edge); l <- lam; if(k<p) l[(k+1):p] <- 0; l }, raw=lam)
  C <- e$vectors%*%(v*t(e$vectors)); d <- sqrt(pmax(diag(C),1e-12)); C <- C/tcrossprod(d); diag(C) <- 1
  list(C=pmin(pmax(C,-1),1),vals=v) }

## ---- metrics ----
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
ari <- function(a,b){ t <- table(a,b); s <- function(x) sum(choose(x,2))
  i <- s(t); x <- s(rowSums(t)); y <- s(colSums(t)); n <- choose(length(a),2)
  e <- x*y/n; (i-e)/((x+y)/2-e) }
ev <- function(l,truth,K){                                  # truth: 0 = noise gene, 1..K = true module
  Tr <- lapply(seq_len(K),function(k) which(truth==k))
  De <- lapply(setdiff(sort(unique(l)),0),function(k) which(l==k))
  bj <- if(!K) numeric(0) else sapply(Tr,function(x) if(!length(De)) 0 else max(sapply(De,jac1,b=x)))
  fj <- if(!length(De)) numeric(0) else sapply(De,function(x) if(!K) 0 else max(sapply(Tr,jac1,b=x)))
  data.table(modules=length(De),ari=ari(truth,l),mean_jac=if(K) mean(bj) else NA_real_,
    detected=if(K) mean(bj>=.5) else NA_real_, false_modules=sum(fj<.2), genes_assigned=sum(l>0)) }

## ---- data generator ----
gen <- function(n,p,K,m,rho,seed){ set.seed(seed)
  truth <- integer(p); if(K>0&&K*m<=p) truth[1:(K*m)] <- rep(seq_len(K),each=m)
  E <- matrix(rnorm(n*p),n,p)
  if(K>0){ Fm <- matrix(rnorm(n*K),n,K)
    for(k in seq_len(K)){ i <- which(truth==k); E[,i] <- sqrt(rho)*Fm[,k] + sqrt(1-rho)*E[,i] } }
  colnames(E) <- paste0("g",seq_len(p)); list(X=E,truth=truth) }

## ---- one run ----
ARMS <- c("raw","trunc","clip","rie","lw")
one <- function(q){
  g <- gen(q$n,q$p,q$K,q$m,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); Kc <- sum(ee$values>edge)
  r <- rbindlist(lapply(ARMS,function(a){
    cc <- tryCatch(clean(ee,a,edge,p,N),error=function(z) NULL); if(is.null(cc)) return(data.table(arm=a,err="clean"))
    # nothing above the MP edge: truncation/clipping return the identity matrix, i.e. no structure at all
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(cbind(data.table(arm=a,power=NA_real_,power_found=FALSE,degenerate=TRUE),ev(integer(p),truth,q$K)))
    f <- tryCatch(fromcor(cc$C,X),error=function(z) NULL); if(is.null(f)) return(data.table(arm=a,err="wgcna"))
    cbind(data.table(arm=a,power=f$P,power_found=isTRUE(f$est)),ev(f$l,truth,q$K)) }),fill=TRUE)
  of <- tryCatch(official(X),error=function(z) NULL)
  r <- rbind(r, if(is.null(of)) data.table(arm="official",err="wgcna") else
    cbind(data.table(arm="official",power=of$P,power_found=isTRUE(of$est)),ev(of$l,truth,q$K)), fill=TRUE)
  cbind(q[rep(1,nrow(r))],edge=edge,Kc=Kc,r) }

## ---- grid (fixed in the pre-registration) ----
REP <- 10
G <- rbind(
  CJ(n=c(50,100,200,400,800),p=2000,K=c(5L,20L),m=c(30L,100L),rho=c(.1,.2,.4),rep=1:REP),
  CJ(n=c(50,100,200,400,800),p=2000,K=0L,m=0L,rho=0,rep=1:REP))
G[,seed:=20261215L+.I]
G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(one(G[i]),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
if(!"degenerate" %in% names(R)) R[,degenerate:=FALSE]
R[is.na(degenerate),degenerate:=FALSE]
fwrite(R,"results/sim/sim_raw.csv")
cat("errors:\n"); print(R[!is.na(err),.N,by=.(arm,err)])

## ---- summary ----
S <- R[is.na(err)&K>0,.(runs=.N,ari=mean(ari),jac=mean(mean_jac),det=mean(detected),
  false=mean(false_modules),mods=mean(modules),power=mean(power)),by=.(n,K,m,rho,arm)]
fwrite(S,"results/sim/sim_by_condition.csv")
cat("\n== overall (modules present)\n")
print(R[is.na(err)&K>0,.(runs=.N,ARI=round(mean(ari),4),Jaccard=round(mean(mean_jac),4),
  detect=round(mean(detected),4),false_mod=round(mean(false_modules),3),modules=round(mean(modules),2),
  power=round(mean(power),2)),by=arm][order(-ARI)])
cat("\n== pure noise (K=0): false modules\n")
print(R[is.na(err)&K==0,.(runs=.N,false_mod=round(mean(false_modules),3),any=round(mean(false_modules>0),3),
  modules=round(mean(modules),3),power=round(mean(power),2)),by=arm][order(false_mod)])
cat("\n== by sample size\n")
print(dcast(R[is.na(err)&K>0],n~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
cat("\n== by within-module correlation\n")
print(dcast(R[is.na(err)&K>0],rho~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
cat("\n== by module count and size\n")
print(dcast(R[is.na(err)&K>0],K+m~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
## paired tests: truncation vs each other arm, on condition means
W <- dcast(S,n+K+m+rho~arm,value.var="ari")
cat("\n== paired Wilcoxon on condition means (ARI), truncation vs others\n")
for(a in setdiff(ARMS,"trunc")) if(a %in% names(W)) cat(sprintf("trunc vs %-8s diff %+.4f  win/tie/loss %d/%d/%d  p=%.4g\n",a,
  mean(W$trunc-W[[a]]),sum(W$trunc>W[[a]]),sum(W$trunc==W[[a]]),sum(W$trunc<W[[a]]),
  suppressWarnings(wilcox.test(W$trunc,W[[a]],paired=TRUE)$p.value)))
if("official" %in% names(W)) cat(sprintf("trunc vs %-8s diff %+.4f  win/tie/loss %d/%d/%d  p=%.4g\n","official",
  mean(W$trunc-W$official),sum(W$trunc>W$official),sum(W$trunc==W$official),sum(W$trunc<W$official),
  suppressWarnings(wilcox.test(W$trunc,W$official,paired=TRUE)$p.value)))
cat("\n== conditions where truncation LOSES to raw (reported in full)\n")
print(W[trunc<raw][order(trunc-raw)])
fwrite(W,"results/sim/sim_condition_means.csv")

## ---- B-4 power sweep on the fixed sub-grid ----
PW <- c(4:12,14,16,18)
sweep1 <- function(rep){ q <- data.table(n=200L,p=2000L,K=20L,m=30L,rho=.2,rep=rep,seed=20261215L+900000L+rep)
  g <- gen(q$n,q$p,q$K,q$m,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  ee <- eigen(crossprod(zs(X))/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(zs(X),5))
  rbindlist(lapply(ARMS,function(a){ cc <- tryCatch(clean(ee,a,edge,p,N),error=function(z) NULL); if(is.null(cc)) return(NULL)
    rbindlist(lapply(PW,function(pw){ f <- tryCatch(fromcor(cc$C,X,pw),error=function(z) NULL); if(is.null(f)) return(NULL)
      cbind(data.table(rep=rep,arm=a,power=pw),ev(f$l,truth,q$K)) })) })) }
cat("\n== B-4 power sweep (n=200, K=20, m=30, rho=0.2)\n"); flush.console()
SW <- rbindlist(mclapply(1:REP,function(r) tryCatch(sweep1(r),error=function(z) data.table(rep=r,err=conditionMessage(z))),
  mc.cores=min(nc,REP),mc.preschedule=FALSE),fill=TRUE)
fwrite(SW,"results/sim/sim_power_sweep.csv")
if("ari" %in% names(SW)){
  print(dcast(SW[!is.na(ari)],power~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
  cat("\npowers with mean detection rate >= 0.5 (of",length(PW),"):\n")
  print(SW[!is.na(ari),.(det=mean(detected)),by=.(arm,power)][,.(good_powers=sum(det>=.5)),by=arm][order(-good_powers)]) }
## ---- misspecified model (addendum to the pre-registration) ----
gen2 <- function(n,p,K,m,rho,seed){ set.seed(seed)
  truth <- integer(p); truth[1:(K*m)] <- rep(seq_len(K),each=m)
  E <- matrix(rt(n*p,df=3)/sqrt(3),n,p)                    # heavy-tailed noise, unit variance
  Fm <- matrix(rnorm(n*K),n,K); mk <- rnorm(n)             # module factors + one market factor
  rv <- pmin(.9,pmax(.02,runif(p,rho*.5,rho*1.5)))         # per-gene module loading
  for(k in seq_len(K)){ i <- which(truth==k); for(j in i) E[,j] <- sqrt(rv[j])*Fm[,k]+sqrt(1-rv[j])*E[,j] }
  E <- .3*mk + sqrt(1-.3^2)*E
  colnames(E) <- paste0("g",seq_len(p)); list(X=E,truth=truth) }
one2 <- function(q){ g <- gen2(q$n,q$p,q$K,q$m,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); Kc <- sum(ee$values>edge)
  r <- rbindlist(lapply(ARMS,function(a){ cc <- tryCatch(clean(ee,a,edge,p,N),error=function(z) NULL); if(is.null(cc)) return(data.table(arm=a,err="clean"))
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(cbind(data.table(arm=a,power=NA_real_,power_found=FALSE),ev(integer(p),truth,q$K)))
    f <- tryCatch(fromcor(cc$C,X),error=function(z) NULL); if(is.null(f)) return(data.table(arm=a,err="wgcna"))
    cbind(data.table(arm=a,power=f$P,power_found=isTRUE(f$est)),ev(f$l,truth,q$K)) }),fill=TRUE)
  of <- tryCatch(official(X),error=function(z) NULL)
  r <- rbind(r, if(is.null(of)) data.table(arm="official",err="wgcna") else
    cbind(data.table(arm="official",power=of$P,power_found=isTRUE(of$est)),ev(of$l,truth,q$K)), fill=TRUE)
  cbind(q[rep(1,nrow(r))],edge=edge,Kc=Kc,r) }
G2 <- CJ(n=c(100,200,400),p=2000,K=20L,m=30L,rho=c(.2,.4),rep=1:REP); G2[,seed:=20261215L+800000L+.I]
cat("\n== misspecified model: market factor + variable loadings + t3 noise; runs:",nrow(G2),"\n"); flush.console()
R2 <- rbindlist(mclapply(seq_len(nrow(G2)),function(i) tryCatch(one2(G2[i]),
  error=function(z) cbind(G2[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R2)) R2[,err:=NA_character_]
fwrite(R2,"results/sim/sim_misspecified.csv")
print(R2[!is.na(err),.N,by=.(arm,err)])
print(R2[is.na(err),.(runs=.N,ARI=round(mean(ari),4),Jaccard=round(mean(mean_jac),4),detect=round(mean(detected),4),
  false_mod=round(mean(false_modules),3),modules=round(mean(modules),2),power=round(mean(power),2)),by=arm][order(-ARI)])
W2 <- dcast(R2[is.na(err),.(ari=mean(ari)),by=.(n,rho,arm)],n+rho~arm,value.var="ari")
cat("\nper condition (ARI):\n"); print(W2)
if(all(c("trunc","raw") %in% names(W2))) cat(sprintf("\ntrunc vs raw: diff %+.4f  win/loss %d/%d\n",
  mean(W2$trunc-W2$raw),sum(W2$trunc>W2$raw),sum(W2$trunc<W2$raw)))
cat("\ndone 100_sim\n")
