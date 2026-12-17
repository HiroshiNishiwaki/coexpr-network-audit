# RIE-WGCNA: does the soft-power cliff disappear? env PGENES
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
P <- as.integer(Sys.getenv("PGENES")); X <- D[[paste0("STAR_",P)]]; PT <- rownames(X); N <- nrow(X); p <- ncol(X)
LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); gi <- match(LAM,colnames(X)); o <- function(x,n) fwrite(x,sprintf("results/riewgcna/RW%d_%s.csv",P,n)); set.seed(20261222)
E0 <- eig(X); edge <- { s <- svdv(X); max((1+sqrt(p/N))^2, shmax(s$Z)) }; Kc <- sum(E0$values>edge)
CM <- list(raw=clean(E0,"raw")$C, rie=clean(E0,"rie")$C, trunc=clean(E0,"trunc",edge)$C)
cat("p",p,"N",N,"K",Kc,"  top eigenvalue",round(E0$values[1],1),"-> RIE",round(clean(E0,"rie")$vals[1],1),"\n")
for(k in names(CM)){ s <- pickSoftThreshold.fromSimilarity((1+CM[[k]])/2,powerVector=c(1:10,seq(12,30,2)),RsquaredCut=.8,verbose=0,blockSize=p); cat("auto power",k,":",s$powerEstimate,"\n") }
cat("auto power official(expression):",official(X)$P,"\n")
lamM <- function(l){ lm <- l[gi]; tb <- sort(table(lm[lm>0]),decreasing=TRUE); if(!length(tb)) return(list(k=0L,n=0L,sz=NA_integer_)); k <- as.integer(names(tb)[1]); list(k=k,n=sum(lm==k),sz=sum(l==k)) }
## --- 1. power sweep at STANDARD granularity (deepSplit 2, minModuleSize 30, mergeCutHeight 0.25)
PW <- c(4:12,14,16,18,20)
sw <- rbindlist(mclapply(seq_len(length(PW)*(length(CM)+1)),function(z){ i <- (z-1)%%length(PW)+1; j <- (z-1)%/%length(PW)+1; pw <- PW[i]; mth <- c(names(CM),"official")[j]
  l <- if(mth=="official") as.integer(blockwiseModules(X,power=pw,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=2,minModuleSize=30,mergeCutHeight=.25,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors) else fromcor(CM[[mth]],X,pw)$l
  a <- lamM(l); cx <- if(any(l>0)) cox(ME(X,l)$E,PT,"adj") else NULL; cxh <- if(any(l>0)&&a$k>0) cox(ME(X,l)$E,PT,"HPVneg") else NULL
  data.table(method=mth,power=pw,modules=nm(l),assigned=mean(l>0),n_lam=a$n,lam_size=a$sz,
    HR=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),HR] else NA_real_,q=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),q] else NA_real_,
    HR_hpvneg=if(!is.null(cxh)) cxh[module==paste0("M",a$k),HR] else NA_real_,q_hpvneg=if(!is.null(cxh)) cxh[module==paste0("M",a$k),q] else NA_real_,n_sig=if(!is.null(cx)) sum(cx$q<.05) else NA_integer_) },
  mc.cores=if(p>3000) 6 else nc,mc.preschedule=FALSE),fill=TRUE)
o(sw,"1_powersweep"); print(dcast(sw,power~method,value.var="lam_size")); print(dcast(sw,power~method,value.var="q")); print(dcast(sw,power~method,value.var="modules"))
cat("\n== cliff: significant (q<0.05 & HR>1) at how many of",length(PW),"powers\n"); print(sw[,.(sig=sum(q<.05&HR>1,na.rm=TRUE),lam_size_med=as.numeric(median(lam_size,na.rm=TRUE)),lam_size_range=paste(range(lam_size,na.rm=TRUE),collapse="-"),HR_med=round(median(HR,na.rm=TRUE),3),modules_med=as.numeric(median(modules))),by=method])
print(sw[order(method,power),.(method,power,modules,n_lam,lam_size,HR=round(HR,3),q=signif(q,2),q_hpvneg=signif(q_hpvneg,2))])
## --- 2. stability at standard granularity and auto power
PA <- official(X)$P; if(is.na(PA)) PA <- 12
full <- lapply(names(CM),function(k) fromcor(CM[[k]],X,PA)$l); names(full) <- names(CM); full$official <- as.integer(blockwiseModules(X,power=PA,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=2,minModuleSize=30,mergeCutHeight=.25,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
W0 <- lapply(full,function(l) if(any(l>0)) ME(X,l)$W)
st <- rbindlist(mclapply(1:60,function(b) tryCatch({ half <- b<=30
  if(half){ i <- sample(N,N/2); e1 <- eig(X[i,]); e2 <- eig(X[-i,]); g1 <- { s <- svdv(X[i,]); max((1+sqrt(p/nrow(X[i,])))^2,shmax(s$Z,5)) }; g2 <- { s <- svdv(X[-i,]); max((1+sqrt(p/nrow(X[-i,])))^2,shmax(s$Z,5)) }
    rbindlist(lapply(names(CM),function(k){ x <- fromcor(clean(e1,k,g1)$C,X[i,],PA)$l; y <- fromcor(clean(e2,k,g2)$C,X[-i,],PA)$l; a <- lamM(x); bb <- lamM(y)
      data.table(type="half",b=b,method=k,ari=ari(x,y),jaccard=jac(x,y),k=(nm(x)+nm(y))/2,hit=mean(c(a$n>=3&&!is.na(a$sz)&&a$sz<=150, bb$n>=3&&!is.na(bb$sz)&&bb$sz<=150))) }))
  } else { i <- sample(N,.8*N); ei <- eig(X[i,]); gi2 <- { s <- svdv(X[i,]); max((1+sqrt(p/length(i)))^2,shmax(s$Z,5)) }
    rbindlist(lapply(names(CM),function(k){ x <- fromcor(clean(ei,k,gi2)$C,X[i,],PA)$l; a <- lamM(x)
      data.table(type="sub80",b=b,method=k,ari=ari(full[[k]],x),jaccard=jac(full[[k]],x),cos=if(any(x>0)&&!is.null(W0[[k]])) mean(cosm(W0[[k]],ME(X[i,],x)$W)) else 0,k=nm(x),hit=as.numeric(a$n>=3&&!is.na(a$sz)&&a$sz<=150)) })) } },
  error=function(e) data.table(type="ERR",b=b,err=conditionMessage(e))),mc.cores=if(p>3000) 6 else nc,mc.preschedule=FALSE),fill=TRUE)
o(st,"2_stability"); print(st[type=="ERR",.N]); print(st[type!="ERR",.(ari=round(mean(ari),3),jaccard=round(mean(jaccard),3),cos80=round(mean(cos,na.rm=TRUE),3),modules=round(mean(k),1),lam_hit=round(mean(hit),2)),by=.(type,method)])
fwrite(data.table(gene=colnames(X),as.data.table(full)),sprintf("results/riewgcna/RW%d_modules.csv",P)); cat("done RIE-WGCNA",P,"\n")
