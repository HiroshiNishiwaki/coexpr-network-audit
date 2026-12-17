# Step 2c: for small-n cancers, cap p so that p/n stays fixed (p = min(2000, 8n)); same judging rules.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
PW <- c(4:12,14,16,18); dir.create("results/step2",showWarnings=FALSE); set.seed(20261225); NPERM <- 200; RATIO <- 8
TY <- c("CHOL","DLBC","UCS","KICH","ACC","UVM","MESO","SKCM","THYM","TGCT","LAML","READ","PAAD","PCPG","ESCA")
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
coxq <- function(l,X,pats){ if(!any(l>0)) return(NULL); cx <- cox(ME(X,l)$E,pats,"adj"); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
permnull <- function(l,X,pats,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- K[match(pats,K$pat)]
  d <- data.frame(age=C$age,st4=C$st4); ok <- complete.cases(d)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(sum(C$OS[ok])<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); p <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(p,"BH")<.05,na.rm=TRUE) }) }
one <- function(t){ X0 <- loadT(t,2000); n <- nrow(X0); pc <- min(2000,RATIO*n); X <- loadT(t,pc)
  N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X); CT <<- t
  e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- sum(e$values>edge)
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; cx <- coxq(l,X,pats)
    sz <- sapply(setdiff(sort(unique(l)),0),function(j) sum(l==j))
    data.table(type=t,N=N,genes=p,pn=p/N,method=m,power=pw,auto=pw==pa,modules=nm(l),maxfrac=if(length(sz)) max(sz)/p else 0,
      n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),minq=if(is.null(cx)) NA_real_ else min(cx$q)) }))))
  lab <- lapply(CM,function(C) fromcor(C,X,pa)$l)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,function(.l) coxq(.l,X,pats)); cxf <- coxq(fine,X,pats); Sf <- sets(fine,g)
  qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
  bestraw <- function(gg){ if(is.null(CX$raw)) return(1); ov <- sapply(CX$raw$k,function(k) jac1(g[lab$raw==k],gg)); gr <- jac1(g[lab$raw==0],gg)
    if(gr>=max(c(0,ov))) 1 else CX$raw$q[which.max(ov)] }
  cmp <- if(is.null(CX$trunc)) data.table() else rbindlist(lapply(which(CX$trunc$q<.05),function(i){ k <- CX$trunc$k[i]; gg <- g[lab$trunc==k]; bf <- bestfine(gg); qr <- bestraw(gg)
    data.table(type=t,N=N,genes=p,dir="rescue",module=CX$trunc$module[i],size=length(gg),HR=CX$trunc$HR[i],q=CX$trunc$q[i],q_rawmatch=qr,jac_fine=bf[1],q_fine=bf[2],
      A=qr>=.05, B=qr>=.05 && bf[1]>=.2 && bf[2]<.05) }))
  pn <- rbindlist(lapply(names(lab),function(m) data.table(type=t,method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]],X,pats))))
  geo <- data.table(type=t,N=N,genes=p,pn=p/N,edge=edge,K=Kc,auto_power=pa,
    n_sig_raw=if(is.null(CX$raw)) 0L else sum(CX$raw$q<.05), n_sig_trunc=if(is.null(CX$trunc)) 0L else sum(CX$trunc$q<.05))
  list(sw=sw,cmp=cmp,pn=pn,geo=geo) }
R <- mclapply(TY,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,method="ERR",err=conditionMessage(e)))),mc.cores=6,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","geo")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/step2/pcap_%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
print(rbindlist(lapply(R,`[[`,"geo"),fill=TRUE)[order(N)])
cat("\n== power robustness with p capped at",RATIO,"x n (of",length(PW),"powers)\n")
rb <- sw[,.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules)),maxfrac=round(median(maxfrac),2)),by=.(type,method)]
print(dcast(rb,type~method,value.var="hits")); print(dcast(rb,type~method,value.var="mod_med")); print(dcast(rb,type~method,value.var="maxfrac"))
print(rb[,.(cancers=.N,mean_hits=round(mean(hits),2),none=sum(hits==0),modules=round(mean(mod_med),1)),by=method])
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue vs raw at the capped p (PRIMARY = B)\n")
if(nrow(cmp)) print(cmp[,.(modules=.N,A=sum(A),B=sum(B))]) else cat("none\n"); if(nrow(cmp)) print(cmp[order(q)])
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE)
cat("\n== permutation null\n"); print(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method]); cat("done pcap\n")
