# Idea E: iterative spectral peeling. After detecting modules, regress out their eigengenes,
# recompute the noise edge on what is left, and look again. Two variants:
#   X  "exclude": detected genes are dropped, p shrinks
#   Y  "residual": all genes kept, residualised; exclusive assignment at the end by |kME|
# Stops when no eigenvalue exceeds the edge, or no new module appears, or after MAXR rounds.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/peel",showWarnings=FALSE)
REP <- 10L; MAXR <- 6L; PW <- 12L; MCH <- .45

ME1 <- function(Xs,idx){ sv <- svd(scale(Xs[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
  r <- as.numeric(cor(Xs[,idx,drop=FALSE],sv)); if(mean(r)<0) sv <- -sv; sv }
resid_on <- function(Xs,MEs){ if(!length(MEs)) return(Xs)
  M <- cbind(1,do.call(cbind,MEs)); qrM <- qr(M); Xs - M %*% qr.coef(qrM,Xs) }

detect_once <- function(Xs){ p <- ncol(Xs); n <- nrow(Xs)
  if(p < 60) return(NULL)
  Z <- zs(Xs); ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/n))^2, shmax(Z,5))
  if(sum(ee$values>edge) < 1) return(NULL)
  C <- clean(ee,"trunc",edge,p,n)$C
  if(max(abs(C[upper.tri(C)]))<1e-8) return(NULL)
  l <- mmerge(cut0(C,Xs,PW),Xs,MCH)
  if(nm(l)<1) return(NULL)
  list(l=l,edge=edge,k=sum(ee$values>edge)) }

peel <- function(X,variant){ p0 <- ncol(X); lab <- integer(p0); nxt <- 1L
  keep <- seq_len(p0); Xw <- X; MEs <- list(); rounds <- 0L; trace <- list()
  kme <- rep(-Inf,p0)
  for(rr in 1:MAXR){ d <- detect_once(Xw); if(is.null(d)) break
    ks <- setdiff(sort(unique(d$l)),0); if(!length(ks)) break
    newg <- 0L
    for(k in ks){ i_local <- which(d$l==k); i_glob <- if(variant=="X") keep[i_local] else i_local
      me <- ME1(Xw,i_local); MEs[[length(MEs)+1]] <- me
      r <- abs(as.numeric(cor(Xw[,i_local,drop=FALSE],me)))
      if(variant=="X"){ lab[i_glob] <- nxt; newg <- newg+length(i_glob) }
      else { upd <- i_glob[r>kme[i_glob]]; kme[i_glob] <- pmax(kme[i_glob],r)
             lab[upd] <- nxt; newg <- newg+length(upd) }
      nxt <- nxt+1L }
    rounds <- rr
    trace[[rr]] <- data.table(round=rr,p_in=ncol(Xw),edge=d$edge,k=d$k,modules=length(ks),new_genes=newg)
    if(newg==0L) break
    if(variant=="X"){ drop <- which(d$l>0); keep <- keep[-drop]; Xw <- Xw[,-drop,drop=FALSE]
      if(ncol(Xw)<60) break
    } else { Xw <- resid_on(X[,,drop=FALSE],MEs) } }
  list(l=lab,rounds=rounds,trace=rbindlist(trace)) }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Ct <- clean(ee,"trunc",edge,p,N)$C
  base <- mmerge(cut0(Ct,X,PW),X,MCH)
  px <- peel(X,"X"); py <- peel(X,"Y")
  rbindlist(list(
    cbind(data.table(arm="prescription",rounds=1L),ev2(base,truth)),
    cbind(data.table(arm="peel_exclude",rounds=px$rounds),ev2(px$l,truth)),
    cbind(data.table(arm="peel_residual",rounds=py$rounds),ev2(py$l,truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"  (development seeds)\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=min(nc,20),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/peel/peel_runs.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== iterative peeling vs the fixed prescription (development seeds) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),ARI_se=round(sd(ari)/sqrt(.N),4),
  jac_small=round(mean(jac_small),4),jac_small_se=round(sd(jac_small)/sqrt(.N),4),
  det=round(mean(detected),3),FALSE_MODULES=round(mean(false_modules),3),
  mods=round(mean(modules),2),rounds=round(mean(rounds),2)),by=arm][order(-jac_small)])
cat("\n== by condition: small-module Jaccard ==\n")
print(dcast(D[,.(j=round(mean(jac_small),3)),by=.(arm,n,rho)],arm~n+rho,value.var="j"))
cat("\n== by condition: false modules ==\n")
print(dcast(D[,.(f=round(mean(false_modules),2)),by=.(arm,n,rho)],arm~n+rho,value.var="f"))
kk <- function(x) paste(x$n,x$rho,x$rep,sep="_"); pr <- D[arm=="prescription"]
cat("\n################ first mandatory check ################\n")
for(a in c("peel_exclude","peel_residual")){ z <- D[arm==a]
  m <- merge(z[,.(k=kk(.SD),a=jac_small,fa=false_modules),.SDcols=c("n","rho","rep")],
             pr[,.(k=kk(.SD),b=jac_small,fb=false_modules),.SDcols=c("n","rho","rep")],by="k")
  cat(sprintf("%-14s small-module Jaccard %.4f vs %.4f (paired p %.3g, wins %d/%d) | false modules %.2f vs %.2f (paired p %.3g)\n",
    a,mean(m$a),mean(m$b),suppressWarnings(wilcox.test(m$a,m$b,paired=TRUE)$p.value),sum(m$a>m$b),nrow(m),
    mean(m$fa),mean(m$fb),suppressWarnings(wilcox.test(m$fa,m$fb,paired=TRUE)$p.value))) }
cat("#######################################################\n\ndone 122_peel\n")
