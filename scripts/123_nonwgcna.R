# Idea 4: is the MP-truncation benefit specific to WGCNA's power transform?
# Rules frozen in results/check/判定基準_非WGCNA手法比較_計算前.md before any value was read.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
suppressMessages(library(fastICA))
dir.create("results/method",showWarnings=FALSE)
REP <- 10L; PW <- 12L; MCH <- .45; HQ <- .99   # hard-threshold quantile, identical in both arms

## identical post-processing for every method, so grey handling is the same -------------
ppc <- function(l,X){ l <- as.integer(l)
  for(k in setdiff(unique(l),0)){ i <- which(l==k)
    if(length(i)<2L){ l[i] <- 0L; next }
    s <- svd(scale(X[,i,drop=FALSE]),nu=1,nv=0)$u[,1]
    r <- as.numeric(cor(X[,i,drop=FALSE],s)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l[i] <- 0L else { l[i[r<.3]] <- 0L; if(sum(l==k)<30) l[l==k] <- 0L } }
  l }

m_wgcna <- function(C,X,k) mmerge(cut0(C,X,PW),X,MCH)          # reference arm, does not use k
m_hardthr <- function(C,X,k){ A <- abs(C); thr <- quantile(A[upper.tri(A)],HQ,names=FALSE)
  A[A<thr] <- 0; diag(A) <- 1
  h <- fastcluster::hclust(as.dist(1-A),"average"); ppc(cutree(h,k=k),X) }
m_spectral <- function(C,X,k){ A <- (1+C)/2; dg <- pmax(rowSums(A),1e-12)
  S <- A/tcrossprod(sqrt(dg)); ee <- eigen(S,symmetric=TRUE)
  U <- ee$vectors[,1:k,drop=FALSE]; nr <- sqrt(pmax(rowSums(U^2),1e-12)); U <- U/nr
  ppc(kmeans(U,centers=k,nstart=10,iter.max=100)$cluster,X) }
m_ica <- function(C,X,k){ ee <- eigen(C,symmetric=TRUE)
  V <- ee$vectors[,1:k,drop=FALSE] %*% diag(sqrt(pmax(ee$values[1:k],0)),k,k)
  S <- fastICA(V,n.comp=k,method="C",verbose=FALSE)$S
  ppc(apply(abs(S),1,which.max),X) }
METH <- list(wgcna=m_wgcna,hardthr=m_hardthr,spectral=m_spectral,ica=m_ica)

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  k_edge <- max(2L,sum(ee$values>edge))            # from the RAW spectrum; same value for both arms
  Cs <- list(raw=clean(ee,"raw",edge,p,N)$C, trunc=clean(ee,"trunc",edge,p,N)$C)
  out <- list()
  for(kk in list(c(k_edge,"k_edge"),c(8L,"k8"))) for(mn in names(METH)) for(ar in names(Cs)){
    l <- tryCatch(METH[[mn]](Cs[[ar]],X,as.integer(kk[1])),error=function(z) NULL)
    out[[length(out)+1L]] <- if(is.null(l)) data.table(method=mn,matrix=ar,kset=kk[2],k=as.integer(kk[1]),fail=1L)
      else cbind(data.table(method=mn,matrix=ar,kset=kk[2],k=as.integer(kk[1]),fail=0L),ev2(l,truth)) }
  rbindlist(out,fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"  (development seeds, same as idea A/E)\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],method="ALL",err=conditionMessage(z))),mc.cores=min(nc,12),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/method/nonwgcna.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(method,err)])
D <- R[is.na(err) & fail==0L]
for(KS in c("k_edge","k8")){ cat("\n================ k setting:",KS,"================\n")
  print(D[kset==KS,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),
    det=round(mean(detected),3),false_modules=round(mean(false_modules),2),
    mods=round(mean(modules),2)),by=.(method,matrix)][order(method,matrix)])
  cat("\n-- paired truncated vs raw, within method --\n")
  key <- function(z) paste(z$n,z$rho,z$rep,sep="_")
  for(mn in names(METH)){ a <- D[kset==KS & method==mn & matrix=="trunc"]; b <- D[kset==KS & method==mn & matrix=="raw"]
    m <- merge(data.table(k=key(a),ja=a$jac_small,aa=a$ari),data.table(k=key(b),jb=b$jac_small,ab=b$ari),by="k")
    if(!nrow(m)){ cat(sprintf("%-9s no paired runs\n",mn)); next }
    pj <- wilcox.test(m$ja,m$jb,paired=TRUE)$p.value
    cat(sprintf("%-9s jac_small %.4f vs %.4f  wins %d/%d  p=%.3g | ARI %.4f vs %.4f  p=%.3g\n",
      mn,mean(m$ja),mean(m$jb),sum(m$ja>m$jb),nrow(m),pj,mean(m$aa),mean(m$ab),
      wilcox.test(m$aa,m$ab,paired=TRUE)$p.value)) } }
cat("\nVERDICT: count how many of hardthr / spectral / ica show truncation significantly better on jac_small (p<0.05) under k_edge.\n")
cat("3 = universal preprocessing; 1-2 = method-dependent; 0 = specific to WGCNA's power transform.\n")
