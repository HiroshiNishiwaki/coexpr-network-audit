# 33 cancers. Pre-fixed definitions (no size cap): rescue A/B, loss, label-permutation null.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50); eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
PW <- c(4:12,14,16,18); dir.create("results/pancan_rw",showWarnings=FALSE); ty <- c("HNSC",readLines("data/types.txt")); set.seed(20261223); NPERM <- 200
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])          # grey (0) excluded from the list
coxq <- function(l,X,pats){ if(!any(l>0)) return(NULL); cx <- cox(ME(X,l)$E,pats,"adj"); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
## survival permutation null: modules are fixed, only the survival labels move
permnull <- function(l,X,pats,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- K[match(pats,K$pat)]
  d <- data.frame(age=C$age,st4=C$st4); if(CT=="HNSC") d$hpv <- C$hpv
  ok <- complete.cases(d)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(sum(C$OS[ok])<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); p <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(p,"BH")<.05,na.rm=TRUE) }) }
one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X); CT <<- t
  e <- eig(X); edge <- { s <- svdv(X); max((1+sqrt(p/N))^2, shmax(s$Z,5)) }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C, rie=clean(e,"rie")$C)
  pa <- official(X)$P; if(is.na(pa)) pa <- 12
  ## --- power sweep: no size cap
  sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; cx <- coxq(l,X,pats)
    data.table(type=t,N=N,method=m,power=pw,auto=pw==pa,modules=nm(l),n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),
      prog_size_med=if(is.null(cx)||!sum(cx$q<.05)) NA_real_ else as.numeric(median(cx$size[cx$q<.05])),minq=if(is.null(cx)) NA_real_ else min(cx$q)) }))))
  ## --- at the auto power: rescue / loss, with fixed matching rules
  lab <- lapply(CM,function(C) fromcor(C,X,pa)$l)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,function(.l) coxq(.l,X,pats)); cxf <- coxq(fine,X,pats); Sf <- sets(fine,g); qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
  bestraw <- function(gg){ if(is.null(CX$raw)) return(1); ov <- sapply(CX$raw$k,function(k) jac1(g[lab$raw==k],gg)); gr <- jac1(g[lab$raw==0],gg)
    if(gr>=max(c(0,ov))) return(1) else return(CX$raw$q[which.max(ov)]) }     # grey counts as not significant
  cmp <- rbindlist(lapply(setdiff(names(CM),"raw"),function(m){ out <- list()
    if(!is.null(CX[[m]])) out$res <- rbindlist(lapply(which(CX[[m]]$q<.05),function(i){ k <- CX[[m]]$k[i]; gg <- g[lab[[m]]==k]; bf <- bestfine(gg)
      data.table(type=t,N=N,method=m,dir="rescue",module=CX[[m]]$module[i],size=length(gg),HR=CX[[m]]$HR[i],q=CX[[m]]$q[i],q_rawmatch=bestraw(gg),jac_fine=bf[1],q_fine=bf[2],
        A=bestraw(gg)>=.05, B=bestraw(gg)>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    if(!is.null(CX$raw)) out$loss <- rbindlist(lapply(which(CX$raw$q<.05),function(i){ k <- CX$raw$k[i]; gg <- g[lab$raw==k]; bf <- bestfine(gg)
      bm <- if(is.null(CX[[m]])) 1 else { ov <- sapply(CX[[m]]$k,function(j) jac1(g[lab[[m]]==j],gg)); gr <- jac1(g[lab[[m]]==0],gg); if(gr>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
      data.table(type=t,N=N,method=m,dir="loss",module=CX$raw$module[i],size=length(gg),HR=CX$raw$HR[i],q=CX$raw$q[i],q_rawmatch=bm,jac_fine=bf[1],q_fine=bf[2],
        A=bm>=.05, B=bm>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    rbindlist(out,fill=TRUE) }),fill=TRUE)
  pn <- rbindlist(lapply(names(lab),function(m) data.table(type=t,method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]],X,pats))))
  obs <- data.table(type=t,method=names(lab),modules=sapply(lab,nm),n_sig=sapply(names(lab),function(m) if(is.null(CX[[m]])) 0L else sum(CX[[m]]$q<.05)))
  list(sw=sw,cmp=cmp,pn=pn,obs=obs) }
R <- mclapply(ty,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,method="ERR",err=conditionMessage(e)))),mc.cores=6,mc.preschedule=FALSE)
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); obs <- rbindlist(lapply(R,`[[`,"obs"),fill=TRUE)
for(x in c("sw","cmp","pn","obs")) fwrite(get(x),sprintf("results/pancan_rw/%s.csv",x))
print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
cat("\n== power robustness: of",length(PW),"powers, how many give >=1 prognostic module (q<.05, no size cap)\n")
rb <- sw[,.(hits=sum(n_prog>0),powers=.N,prog_med=as.numeric(median(n_prog)),mod_med=as.numeric(median(modules))),by=.(type,method)]
print(dcast(rb,type~method,value.var="hits")[order(type)]); print(rb[,.(cancers=.N,mean_hits=round(mean(hits),2),all=sum(hits==powers),none=sum(hits==0),modules=round(mean(mod_med),1)),by=method])
w <- dcast(rb,type~method,value.var="hits"); for(m in c("trunc","rie")) cat(m,"vs raw: better",sum(w[[m]]>w$raw),"worse",sum(w[[m]]<w$raw),"tie",sum(w[[m]]==w$raw),"median diff",median(w[[m]]-w$raw),"p",signif(wilcox.test(w[[m]],w$raw,paired=TRUE)$p.value,3),"\n")
cat("\n== auto power only\n"); print(dcast(sw[auto==TRUE],type~method,value.var="n_prog")[order(type)]); print(sw[auto==TRUE,.(cancers=.N,with_hit=sum(n_prog>0),total=sum(n_prog)),by=method])
cat("\n== rescue / loss (auto power, PRIMARY = B)\n"); if(nrow(cmp)) { print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=.(method,dir)])
  print(dcast(cmp[,.(n=sum(B)),by=.(type,method,dir)],type~method+dir,value.var="n",fill=0)[order(type)])
  print(cmp[dir=="rescue"&B==TRUE][order(q)][,.(type,method,module,size,HR=round(HR,3),q=signif(q,2),q_rawmatch=signif(q_rawmatch,2),jac_fine=round(jac_fine,2))]) } else cat("none\n")
cat("\n== permutation null (200 permutations per cancer): significant modules under shuffled survival\n")
print(merge(pn[,.(perm_mean=round(mean(n_sig),3),perm_p95=quantile(n_sig,.95),fpr=round(mean(n_sig>0),3)),by=method],obs[,.(obs_mean=round(mean(n_sig),2),modules=round(mean(modules),1)),by=method],by="method"))
print(merge(pn[,.(perm=round(mean(n_sig),2)),by=.(type,method)],obs[,.(type,method,obs=n_sig)],by=c("type","method"))[order(type)][1:20])
cat("done pancan_rw\n")
