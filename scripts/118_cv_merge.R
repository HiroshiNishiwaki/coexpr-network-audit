# Merge rule candidate M-E: choose mergeCutHeight by held-out explained variance.
# Development seeds only (20261215+900000+i), same as job 9094591. Requested 2026-12-16.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/sim",showWarnings=FALSE)
GRID <- seq(.05,.80,by=.05); B <- 5L

# mean held-out R^2 between each gene and its own module's eigengene,
# averaged over ALL p genes (grey genes score 0, so greying genes out is penalised)
cvscore <- function(l,X,seed){ ks <- setdiff(sort(unique(l)),0); p <- ncol(X); n <- nrow(X)
  if(!length(ks)) return(0)
  set.seed(seed)
  mean(sapply(1:B,function(b){ i <- sample(n); tr <- i[1:floor(n/2)]; te <- i[(floor(n/2)+1):n]
    s <- 0
    for(k in ks){ idx <- which(l==k)
      w <- svd(scale(X[tr,idx,drop=FALSE]),nu=0,nv=1)$v[,1]        # gene loadings learned on the training half
      Zt <- scale(X[te,idx,drop=FALSE]); me <- as.numeric(Zt %*% w)
      if(sd(me)<1e-10) next
      s <- s + sum(as.numeric(cor(Zt,me))^2) }
    s/p })) }

merge_cv <- function(l0,X,seed){ if(nm(l0)<2) return(list(l=as.integer(l0),mch=NA_real_))
  cand <- lapply(GRID,function(mc) tryCatch(mmerge(l0,X,mc),error=function(z) NULL))
  sc <- sapply(seq_along(cand),function(j) if(is.null(cand[[j]])) -Inf else cvscore(cand[[j]],X,seed+j))
  j <- which.max(sc); list(l=cand[[j]],mch=GRID[j],score=sc[j],curve=sc) }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Ct <- clean(ee,"trunc",edge,p,N)$C
  l0 <- cut0(Ct,X,12L)
  ge <- merge_cv(l0,X,q$seed)
  ga <- merge_gap(l0,X)
  rbindlist(list(
    cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(l0,X,.45),truth)),
    cbind(data.table(arm="semi_A",power=12L,mch=ga$mch),ev2(ga$l,truth)),
    cbind(data.table(arm="semi_E",power=12L,mch=ge$mch),ev2(ge$l,truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim8_cvmerge.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== development arms (held-out explained variance as the merge rule) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),det=round(mean(detected),3),
  false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),
  mch=round(mean(mch,na.rm=TRUE),3),mch_sd=round(sd(mch,na.rm=TRUE),3)),by=arm][order(-ARI)])
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
cat("\n== cut height chosen by the rule, by condition ==\n")
print(D[arm=="semi_E",.(mean=round(mean(mch,na.rm=TRUE),3),sd=round(sd(mch,na.rm=TRUE),3),
  min=min(mch,na.rm=TRUE),max=max(mch,na.rm=TRUE)),by=.(n,rho)])
pr <- D[arm=="prescription"]; kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
cat("\n################ pre-registered criterion (i) ################\n")
for(a in c("semi_E","semi_A")){ z <- D[arm==a]
  m <- merge(z[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],pr[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
  cat(sprintf("%s: ARI %.4f vs prescription %.4f, ratio %.3f, paired p %.3g, (i) %s\n",
    a,mean(z$ari),mean(pr$ari),mean(z$ari)/mean(pr$ari),
    suppressWarnings(wilcox.test(m$a,m$b,paired=TRUE)$p.value),mean(z$ari)>=.95*mean(pr$ari))) }
cat("#############################################################\n\ndone 118_cv_merge\n")
