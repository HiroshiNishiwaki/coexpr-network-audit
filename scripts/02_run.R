root <- "."; .libPaths(c(file.path(root,"Rlib"),.libPaths())); setwd(root)
suppressMessages({library(WGCNA);library(survival);library(glmnet);library(parallel);library(data.table)})
Rcpp::sourceCpp("scripts/rmt.cpp", cacheDir=Sys.getenv("TMPDIR","/tmp"))
a <- commandArgs(TRUE); T <- a[1]; NB <- as.integer(a[2]); nc <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","8"))
d <- readRDS(sprintf("data/by_type/%s.rds",T)); X <- d$X; cl <- d$clin; n <- nrow(X); p <- ncol(X)
MINSZ <- 30; KME <- 0.3
ME <- function(X, l){ ks <- setdiff(sort(unique(l)),0); Z <- scale(X); Z[is.na(Z)] <- 0
  W <- sapply(ks, function(k){ s <- svd(Z[,l==k,drop=FALSE],nu=1,nv=1); w <- s$v[,1]; if(sum(w)<0) w <- -w; r <- numeric(ncol(X)); r[l==k] <- w; r })
  W <- matrix(W,ncol=length(ks),dimnames=list(colnames(X),if(length(ks)) paste0("M",ks))); list(W=W, E=Z%*%W, mu=colMeans(X), sd=apply(X,2,sd)) }
clean <- function(X,l){ # same size / kME rule for every method
  for(it in 1:2){ tb <- table(l[l>0]); l[l %in% as.integer(names(tb)[tb<MINSZ])] <- 0L; if(all(l==0)) return(l)
    m <- ME(X,l); kk <- as.integer(sub("M","",colnames(m$W))); R <- cor(X,m$E); kme <- R[cbind(seq_along(l),match(l,kk))]; l[l>0 & (is.na(kme)|kme<KME)] <- 0L }
  tb <- table(l[l>0]); l[l %in% as.integer(names(tb)[tb<MINSZ])] <- 0L
  o <- names(sort(table(l[l>0]),decreasing=TRUE)); r <- match(l,as.integer(o)); r[is.na(r)] <- 0L; r }
rmt <- function(X){ Z <- scale(X); Z[is.na(Z)] <- 0; n <- nrow(X); p <- ncol(X); G <- tcrossprod(Z)/(n-1)
  e <- eigen(G,symmetric=TRUE); edge <- (1+sqrt(p/(n-1)))^2; K <- sum(e$values>edge)
  V <- crossprod(Z, e$vectors[,1:K,drop=FALSE]); V <- sweep(V,2,sqrt(colSums(V^2)),"/")   # gene eigenvectors
  U <- sweep(V,2,sqrt(e$values[1:K]),"*")
  f <- lapply(1:5,function(i) rmt_louvain(t(U))); A <- clean(X, f[[which.max(sapply(f,`[[`,"Q"))]]$memb+1L)
  L <- if(K>1) unclass(varimax(U,normalize=FALSE)$loadings) else U
  j <- max.col(abs(L),"first"); B <- clean(X, 2L*j - as.integer(L[cbind(seq_len(p),j)]>0))
  list(K=K, edge=edge, ev=e$values, A=A, B=B) }
wg <- function(X, kmatch){ n <- nrow(X); pw <- c(1:10,seq(12,30,2))
  s <- pickSoftThreshold(X,powerVector=pw,networkType="signed",RsquaredCut=0.8,verbose=0,blockSize=ncol(X)); P <- s$powerEstimate; est <- !is.na(P)
  if(!est) P <- if(n<20) 18 else if(n<30) 16 else if(n<40) 14 else 12   # WGCNA FAQ table (signed)
  b <- blockwiseModules(X,power=P,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=ncol(X)+1,minModuleSize=MINSZ,
     mergeCutHeight=0.25,minKMEtoStay=KME,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)
  l <- as.integer(b$colors); m <- l; ks <- setdiff(unique(l),0)
  if(length(ks)>kmatch && kmatch>=1){ E <- ME(X,l); h <- hclust(as.dist(1-cor(E$E)),"average"); ct <- cutree(h,kmatch); names(ct) <- sub("M","",colnames(E$E)); i <- l>0; m[i] <- unname(ct[as.character(l[i])]) }
  list(power=P, fit=est, W=l, Wm=m) }
both <- function(X){ r <- rmt(X); w <- wg(X, length(setdiff(unique(r$A),0))); list(lab=list(RMT=r$A,RMT_varimax=r$B,WGCNA=w$W,WGCNA_matched=w$Wm),K=r$K,ev=r$ev,edge=r$edge,power=w$power,fit=w$fit) }
ari <- function(x,y){ t <- table(x,y); c2 <- function(z) sum(z*(z-1)/2); a <- c2(rowSums(t)); b <- c2(colSums(t)); N <- c2(sum(t)); e <- a*b/N; if((a+b)/2==e) return(NA); (c2(t)-e)/((a+b)/2-e) }
jac <- function(x,y){ f <- function(x,y){ k <- setdiff(unique(x),0); u <- setdiff(unique(y),0); if(!length(k)||!length(u)) return(0); mean(sapply(k,function(i) max(sapply(u,function(j) sum(x==i&y==j)/sum(x==i|y==j))))) }; (f(x,y)+f(y,x))/2 }
RNGkind("L'Ecuyer-CMRG"); set.seed(20261215); t0 <- Sys.time()
full <- both(X); cat("full", format(Sys.time()-t0), "K",full$K,"power",full$power,full$fit,"modules",sapply(full$lab,function(l) length(setdiff(unique(l),0))),"\n")
perm <- unlist(mclapply(1:20,function(i){ Z <- scale(apply(X,2,sample)); eigen(tcrossprod(Z)/(n-1),TRUE,only.values=TRUE)$values[1] },mc.cores=nc))
## --- split-half stability
sp <- mclapply(1:NB,function(b) tryCatch({ i <- sample(n,floor(n/2)); r1 <- both(X[i,]); r2 <- both(X[-i,])
  rbindlist(lapply(names(r1$lab),function(m){ x <- r1$lab[[m]]; y <- r2$lab[[m]]; k <- x>0&y>0
    data.table(b=b,method=m,k1=length(setdiff(unique(x),0)),k2=length(setdiff(unique(y),0)),ari_all=ari(x,y),ari_assigned=if(sum(k)>50) ari(x[k],y[k]) else NA_real_,jaccard=jac(x,y),assigned=mean(c(x>0,y>0)),both=mean(k),power1=r1$power,power2=r2$power) })) },
  error=function(e) data.table(b=b,method="ERR",err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE)
sp <- rbindlist(sp,fill=TRUE); fwrite(sp,sprintf("results/%s_stability.csv",T)); cat("split", format(Sys.time()-t0),"\n")
## --- survival association
cov <- data.frame(age=cl$age); ust <- mean(!is.na(cl$stage))>=0.5 && length(unique(na.omit(cl$stage)))>1; if(ust) cov$stage <- cl$stage; if(T=="HNSC") cov$hpv <- as.integer(cl$hpv=="Positive")
su <- list(); ep <- c("OS","PFI")
for(s in c("adj", if(T=="HNSC") c("adj_noHPV","HPVneg"))) for(y in ep) for(m in names(full$lab)){ l <- full$lab[[m]]; if(all(l==0)) next
  E <- ME(X,l)$E; tm <- cl[[paste0(y,".time")]]; ev <- cl[[y]]; D <- cov; if(s=="adj_noHPV") D$hpv <- NULL; i <- complete.cases(D)&!is.na(tm)&!is.na(ev)&tm>0
  if(s=="HPVneg"){ i <- i & D$hpv==0; D$hpv <- NULL }; if(sum(ev[i])<10) next
  for(k in colnames(E)){ z <- as.numeric(scale(E[i,k])); f <- tryCatch(suppressWarnings(coxph(Surv(tm[i],ev[i])~z+.,data=cbind(z=z,D[i,,drop=FALSE]))),error=function(e) NULL); if(is.null(f)) next; c1 <- summary(f)$coef["z",]
    su[[length(su)+1]] <- data.table(set=s,endpoint=y,method=m,module=k,size=sum(l==as.integer(sub("M","",k))),n=sum(i),events=sum(ev[i]),HR=exp(c1[1]),lo=exp(c1[1]-1.96*c1[3]),hi=exp(c1[1]+1.96*c1[3]),p=c1[5]) } }
su <- rbindlist(su); if(nrow(su)) su[,fdr:=p.adjust(p,"BH"),by=.(set,endpoint,method)]; fwrite(su,sprintf("results/%s_survival.csv",T))
## --- nested CV: modules learned in training patients only
cv <- NULL; if(sum(cl$OS,na.rm=TRUE)>=20 || sum(cl$PFI,na.rm=TRUE)>=20){
 fold <- rbindlist(lapply(1:5,function(r) data.table(r=r,f=1:5,id=lapply(split(sample(n),rep(1:5,length.out=n)),identity))))
 cv <- mclapply(seq_len(nrow(fold)),function(q) tryCatch({ te <- fold$id[[q]]; tr <- setdiff(1:n,te); b <- both(X[tr,]); o <- list()
  for(m in c("clinical",names(b$lab))){ if(m!="clinical"){ if(all(b$lab[[m]]==0)) next; M <- ME(X[tr,],b$lab[[m]]); sc <- function(i) sweep(sweep(X[i,],2,M$mu),2,pmax(M$sd,1e-8),"/")%*%M$W; Etr <- sc(tr); Ete <- sc(te); s1 <- pmax(apply(Etr,2,sd),1e-8); Etr <- sweep(Etr,2,s1,"/"); Ete <- sweep(Ete,2,s1,"/") }
   for(y in ep){ tm <- cl[[paste0(y,".time")]]; ev <- cl[[y]]; ok <- complete.cases(cov)&!is.na(tm)&!is.na(ev)&tm>0; a <- ok[tr]; z <- ok[te]; if(sum(ev[ok])<20||sum(ev[te][z])<2) next
    cs <- scale(as.matrix(cov)[tr,,drop=FALSE][a,,drop=FALSE]); ct <- scale(as.matrix(cov)[te,,drop=FALSE][z,,drop=FALSE],attr(cs,"scaled:center"),pmax(attr(cs,"scaled:scale"),1e-8))
    S <- Surv(tm[tr][a],ev[tr][a]); lp <- if(m=="clinical") ct%*%coef(coxph(S~cs)) else { xx <- cbind(cs,Etr[a,,drop=FALSE]); g <- cv.glmnet(xx,S,family="cox",alpha=0,penalty.factor=c(rep(0,ncol(cs)),rep(1,ncol(Etr)))); predict(g,cbind(ct,Ete[z,,drop=FALSE]),s="lambda.min") }
    o[[length(o)+1]] <- data.table(r=fold$r[q],f=fold$f[q],endpoint=y,method=m,cindex=concordance(Surv(tm[te][z],ev[te][z])~as.numeric(lp),reverse=TRUE)$concordance) } }
  rbindlist(o) },error=function(e) data.table(r=fold$r[q],f=fold$f[q],method="ERR",err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE)
 cv <- rbindlist(cv,fill=TRUE); fwrite(cv,sprintf("results/%s_cv.csv",T)) }
saveRDS(list(type=T,n=n,p=p,full=full,genes=colnames(X),perm_max=perm,covars=names(cov)),sprintf("results/%s_full.rds",T))
cat("done", format(Sys.time()-t0),"\n")
