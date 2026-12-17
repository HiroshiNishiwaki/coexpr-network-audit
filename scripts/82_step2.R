# Step 2: light, parameter-free fixes on top of MP truncation.
#  arms (a) rescaling: trunc = D^-1/2 C D^-1/2 (current) | diag1 = diagonal set to 1, no renormalization
#                      hfilt = drop genes whose communality h_j is at noise level, then truncate+renormalize
#        (b) network: signed ((1+C)/2)^beta (current) vs unsigned |C|^beta, both on the truncated matrix
# Judging rules and the 200-permutation null are unchanged from 80_pancan_rw.R.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
PW <- c(4:12,14,16,18); dir.create("results/step2",showWarnings=FALSE); set.seed(20261224); NPERM <- 200
TY <- c("HNSC","CESC","LAML","READ","UCEC","ESCA","COAD","GBM","OV","LUSC","THCA","TGCT","THYM")
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
coxq <- function(l,X,pats){ if(!any(l>0)) return(NULL); cx <- cox(ME(X,l)$E,pats,"adj"); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
permnull <- function(l,X,pats,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- K[match(pats,K$pat)]
  d <- data.frame(age=C$age,st4=C$st4); if(CT=="HNSC") d$hpv <- C$hpv
  ok <- complete.cases(d)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(sum(C$OS[ok])<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); p <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(p,"BH")<.05,na.rm=TRUE) }) }
## unsigned network from a correlation matrix; everything else identical to fromcor()
fromcorU <- function(C,X,P){ S <- abs(C); A <- S^P; dimnames(A) <- NULL; T <- TOMsimilarity(A,TOMType="unsigned",verbose=0)
  d <- 1-T; h <- fastcluster::hclust(as.dist(d),"average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); if(any(l>0)){
   for(k in setdiff(unique(l),0)){ i <- which(l==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]; r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r; if(sum(r>.5)<10) l[i] <- 0L else { l[i[r<.3]] <- 0L; if(sum(l==k)<30) l[l==k] <- 0L } }
   if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=.25,verbose=0)$colors) }; list(l=l,P=P) }
edgeof <- function(e,Z,p,N) max((1+sqrt(p/N))^2, shmax(Z,5))
one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X); CT <<- t
  e <- eig(X); s <- svdv(X); edge <- edgeof(e,s$Z,p,N); Kc <- max(sum(e$values>edge),1)
  V <- e$vectors[,seq_len(Kc),drop=FALSE]; lv <- e$values[seq_len(Kc)]
  hj <- as.numeric((V^2)%*%lv); h0 <- sum(lv)/p                       # noise-level communality
  Craw <- clean(e,"raw")$C; Ctr <- clean(e,"trunc",edge)$C
  Cd1 <- V%*%(lv*t(V)); diag(Cd1) <- 1; Cd1 <- pmin(pmax(Cd1,-1),1)   # diagonal to 1, no renormalization
  keep <- which(hj>=h0); Xh <- X[,keep,drop=FALSE]
  ph <- length(keep); eh <- eig(Xh); sh <- svdv(Xh); edh <- edgeof(eh,sh$Z,ph,N)
  p <<- ph; Chf <- clean(eh,"trunc",edh)$C; p <<- ncol(X)             # clean() reads p/N from the global env
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  arms <- list(raw=list(C=Craw,X=X,g=g,un=FALSE), trunc=list(C=Ctr,X=X,g=g,un=FALSE), diag1=list(C=Cd1,X=X,g=g,un=FALSE),
               hfilt=list(C=Chf,X=Xh,g=colnames(Xh),un=FALSE), unsign=list(C=Ctr,X=X,g=g,un=TRUE))
  getl <- function(a,pw) if(a$un) fromcorU(a$C,a$X,pw)$l else fromcor(a$C,a$X,pw)$l
  sw <- rbindlist(lapply(names(arms),function(m) rbindlist(lapply(PW,function(pw){ a <- arms[[m]]; l <- getl(a,pw); cx <- coxq(l,a$X,pats)
    sz <- sapply(setdiff(sort(unique(l)),0),function(j) sum(l==j))
    data.table(type=t,N=N,method=m,power=pw,auto=pw==pa,genes=ncol(a$X),modules=nm(l),maxfrac=if(length(sz)) max(sz)/ncol(a$X) else 0,
      n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),minq=if(is.null(cx)) NA_real_ else min(cx$q)) }))))
  lab <- lapply(arms,getl,pw=pa)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(names(arms),function(m) coxq(lab[[m]],arms[[m]]$X,pats)); names(CX) <- names(arms)
  cxf <- coxq(fine,X,pats); Sf <- sets(fine,g); qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
  qmatch <- function(gg,m){ if(is.null(CX[[m]])) return(1); gm <- arms[[m]]$g; ov <- sapply(CX[[m]]$k,function(k) jac1(gm[lab[[m]]==k],gg))
    gr <- jac1(gm[lab[[m]]==0],gg); if(gr>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
  cmp <- rbindlist(lapply(setdiff(names(arms),"raw"),function(m){ out <- list(); gm <- arms[[m]]$g
    if(!is.null(CX[[m]])) out$res <- rbindlist(lapply(which(CX[[m]]$q<.05),function(i){ k <- CX[[m]]$k[i]; gg <- gm[lab[[m]]==k]; bf <- bestfine(gg); qr <- qmatch(gg,"raw")
      data.table(type=t,N=N,method=m,dir="rescue",module=CX[[m]]$module[i],size=length(gg),HR=CX[[m]]$HR[i],q=CX[[m]]$q[i],q_rawmatch=qr,jac_fine=bf[1],q_fine=bf[2],
        A=qr>=.05, B=qr>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    if(!is.null(CX$raw)) out$loss <- rbindlist(lapply(which(CX$raw$q<.05),function(i){ k <- CX$raw$k[i]; gg <- g[lab$raw==k]; bf <- bestfine(gg); bm <- qmatch(gg,m)
      data.table(type=t,N=N,method=m,dir="loss",module=CX$raw$module[i],size=length(gg),HR=CX$raw$HR[i],q=CX$raw$q[i],q_rawmatch=bm,jac_fine=bf[1],q_fine=bf[2],
        A=bm>=.05, B=bm>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    rbindlist(out,fill=TRUE) }),fill=TRUE)
  pn <- rbindlist(lapply(names(arms),function(m) data.table(type=t,method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]],arms[[m]]$X,pats))))
  obs <- data.table(type=t,method=names(arms),genes=sapply(arms,function(a) ncol(a$X)),modules=sapply(lab,nm),
    n_sig=sapply(names(arms),function(m) if(is.null(CX[[m]])) 0L else sum(CX[[m]]$q<.05)))
  geo <- data.table(type=t,N=N,edge=edge,K=Kc,h_noise=h0,kept=ph,kept_frac=ph/ncol(X),edge_h=edh,K_h=sum(eh$values>edh),auto_power=pa)
  list(sw=sw,cmp=cmp,pn=pn,obs=obs,geo=geo) }
R <- mclapply(TY,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,method="ERR",err=conditionMessage(e)))),mc.cores=6,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","obs","geo")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/step2/%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
cat("\n== power robustness: of",length(PW),"powers, how many give >=1 prognostic module (q<.05)\n")
rb <- sw[,.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules)),maxfrac_med=round(median(maxfrac),2)),by=.(type,method)]
print(dcast(rb,type~method,value.var="hits")); print(dcast(rb,type~method,value.var="mod_med")); print(dcast(rb,type~method,value.var="maxfrac_med"))
print(rb[,.(cancers=.N,mean_hits=round(mean(hits),2),all=sum(hits==length(PW)),none=sum(hits==0),modules=round(mean(mod_med),1)),by=method])
w <- dcast(rb,type~method,value.var="hits"); for(m in setdiff(names(w),c("type","raw"))) cat(m,"vs raw: better",sum(w[[m]]>w$raw),"worse",sum(w[[m]]<w$raw),"tie",sum(w[[m]]==w$raw),"p",signif(tryCatch(wilcox.test(w[[m]],w$raw,paired=TRUE)$p.value,error=function(e) NA),3),"\n")
for(m in setdiff(names(w),c("type","raw"))) cat(m,"vs trunc: better",sum(w[[m]]>w$trunc),"worse",sum(w[[m]]<w$trunc),"tie",sum(w[[m]]==w$trunc),"\n")
cat("\n== auto power only\n"); print(dcast(sw[auto==TRUE],type~method,value.var="n_prog")); print(sw[auto==TRUE,.(cancers=.N,with_hit=sum(n_prog>0),total=sum(n_prog)),by=method])
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue / loss vs raw (auto power, PRIMARY = B)\n")
if(nrow(cmp)) { print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=.(method,dir)]); print(cmp[dir=="rescue"&B==TRUE][order(q)][,.(type,method,module,size,HR=round(HR,3),q=signif(q,2),jac_fine=round(jac_fine,2))]) }
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); obs <- rbindlist(lapply(R,`[[`,"obs"),fill=TRUE)
cat("\n== permutation null (",NPERM,"per cancer )\n")
print(merge(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method],obs[,.(obs_mean=round(mean(n_sig),2),modules=round(mean(modules),1)),by=method],by="method"))
print(rbindlist(lapply(R,`[[`,"geo"),fill=TRUE)); cat("done step2\n")
