# TASK A: fine-WGCNA stability & power sensitivity | B: fine setting across 33 cancers | C: downsampling
setwd("."); s20 <- readLines("scripts/20_improve.R"); Sys.setenv(CT="HNSC",TASK="0"); eval(parse(text=s20[1:grep("^set.seed",s20)]))
TASK <- Sys.getenv("STASK"); LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); o <- function(x,n) fwrite(x,sprintf("results/strategy/%s.csv",n))
pcg <- unique(fread("data/star/HNSC.genes.csv")[gene_type=="protein_coding",gene_name])
loadT <- function(t,np=2000){ g <- fread(sprintf("data/star/%s.genes.csv",t)); sm <- fread(sprintf("data/star/%s.samples.csv",t)); M <- matrix(readBin(sprintf("data/star/%s.f4",t),"numeric",n=nrow(g)*nrow(sm),size=4),nrow=nrow(g))
  k <- g$gene_type=="protein_coding"&!grepl("_PAR_Y",g$gene_id); M <- log2(M[k,]+1); rownames(M) <- make.unique(g$gene_name[k]); colnames(M) <- sm$pat
  M <- M[rowMeans(M)>1,]; t(M[order(-matrixStats::rowVars(M))[1:np],]) }
wg <- function(X,ds,ms,mc,pw) as.integer(blockwiseModules(X,power=pw,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=ncol(X)+1,deepSplit=ds,minModuleSize=ms,mergeCutHeight=mc,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
lamM <- function(l,gi,mx=150){ lm <- l[gi]; tb <- sort(table(lm[lm>0]),decreasing=TRUE); if(!length(tb)) return(list(k=0L,n=0L,sz=NA_integer_,hit=FALSE)); k <- as.integer(names(tb)[1]); n <- sum(lm==k); sz <- sum(l==k); list(k=k,n=n,sz=sz,hit=n>=3&&sz<=mx) }
SET <- data.table(name=c("standard_auto","standard_p9","fine_ds4ms10","fine_ds3ms20","fine_ds4ms10_auto"),ds=c(2,2,4,3,4),ms=c(30,30,10,20,10),mc=c(.25,.25,.05,.05,.05),pw=c(NA,9,10,5,NA))
if(TASK=="A"){ X <- D$STAR_2000; gi <- match(LAM,colnames(X)); N <- nrow(X); PT <- rownames(X); pa <- official(X)$P; cat("auto power",pa,"\n")
  S <- copy(SET); S[is.na(pw),pw:=pa]
  full <- lapply(seq_len(nrow(S)),function(i) wg(X,S$ds[i],S$ms[i],S$mc[i],S$pw[i])); names(full) <- S$name
  W0 <- lapply(full,function(l) if(any(l>0)) ME(X,l)$W)
  inf <- rbindlist(lapply(seq_len(nrow(S)),function(i){ l <- full[[i]]; a <- lamM(l,gi); cx <- if(any(l>0)) cox(ME(X,l)$E,PT,"adj") else NULL
    cbind(S[i],data.table(modules=nm(l),assigned=mean(l>0),n_lam=a$n,lam_size=a$sz,hit=a$hit,HR=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),HR] else NA_real_,q=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),q] else NA_real_,n_sig=if(!is.null(cx)) sum(cx$q<.05) else NA_integer_)) }))
  st <- rbindlist(mclapply(1:60,function(b) tryCatch({ if(b<=30){ i <- sample(N,N/2); rbindlist(lapply(seq_len(nrow(S)),function(j){ x <- wg(X[i,],S$ds[j],S$ms[j],S$mc[j],S$pw[j]); y <- wg(X[-i,],S$ds[j],S$ms[j],S$mc[j],S$pw[j]); a <- lamM(x,gi); bb <- lamM(y,gi)
      data.table(type="half",b=b,name=S$name[j],ari=ari(x,y),jaccard=jac(x,y),k=(nm(x)+nm(y))/2,hit=mean(c(a$hit,bb$hit))) })) } else { i <- sample(N,.8*N); rbindlist(lapply(seq_len(nrow(S)),function(j){ x <- wg(X[i,],S$ds[j],S$ms[j],S$mc[j],S$pw[j]); a <- lamM(x,gi)
      data.table(type="sub80",b=b,name=S$name[j],ari=ari(full[[j]],x),jaccard=jac(full[[j]],x),cos=if(any(x>0)&&!is.null(W0[[j]])) mean(cosm(W0[[j]],ME(X[i,],x)$W)) else 0,k=nm(x),hit=as.numeric(a$hit)) })) } },
    error=function(e) data.table(type="ERR",b=b,err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
  o(inf,"A_settings"); o(st,"A_stability"); print(inf); print(st[type!="ERR",.(ari=round(mean(ari),3),jaccard=round(mean(jaccard),3),cos80=round(mean(cos,na.rm=TRUE),3),modules=round(mean(k),1),hit_rate=round(mean(hit),2)),by=.(type,name)])
  cat("\n== power sensitivity at standard granularity\n"); pr <- rbindlist(mclapply(c(4:12,14,16,18,20),function(pw){ l <- wg(X,2,30,.25,pw); a <- lamM(l,gi); cx <- if(any(l>0)) cox(ME(X,l)$E,PT,"adj") else NULL
    data.table(power=pw,modules=nm(l),n_lam=a$n,lam_size=a$sz,hit=a$hit,HR=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),HR] else NA_real_,q=if(!is.null(cx)&&a$k>0) cx[module==paste0("M",a$k),q] else NA_real_) },mc.cores=nc)); o(pr,"A_power"); print(pr) }
if(TASK=="B"){ ty <- c("HNSC",readLines("data/types.txt")); pa <- NULL
  r <- rbindlist(mclapply(ty,function(t) tryCatch({ X <- loadT(t); gi <- match(LAM,colnames(X)); N <- nrow(X); CT <<- t
    e <- svdv(X); mp <- (1+sqrt(ncol(X)/N))^2; K <- sum(e$ev>max(mp,shmax(e$Z)))
    pw <- official(X)$P; if(is.na(pw)) pw <- 12
    rbindlist(lapply(c("standard_auto","fine_ds4ms10_auto"),function(nmx){ s <- SET[name==nmx]; l <- wg(X,s$ds,s$ms,s$mc,pw); a <- lamM(l,gi)
      tb <- table(l[l>0]); data.table(type=t,N=N,setting=nmx,power=pw,RMT_K=K,modules=nm(l),assigned=mean(l>0),min_size=if(length(tb)) min(tb) else NA_integer_,max_size=if(length(tb)) max(tb) else NA_integer_,med_size=if(length(tb)) as.numeric(median(tb)) else NA_real_,lam_genes=sum(!is.na(gi)),n_lam=a$n,lam_size=a$sz,hit=a$hit) })) },
    error=function(e) data.table(type=t,setting="ERR",err=conditionMessage(e))),mc.cores=8,mc.preschedule=FALSE),fill=TRUE)
  o(r,"B_allcancers"); print(r[setting=="ERR"]); print(dcast(r[setting!="ERR"],type+N+RMT_K~setting,value.var=c("modules","med_size","hit"))[order(-N)])
  print(r[setting!="ERR",.(cancers=.N,modules_med=as.numeric(median(modules)),modules_max=max(modules),med_size=as.numeric(median(med_size,na.rm=TRUE)),hit=sum(hit,na.rm=TRUE)),by=setting]) }
if(TASK=="C"){ X <- D$STAR_2000; gi <- match(LAM,colnames(X)); Nf <- nrow(X); PT <- rownames(X)
  base <- comp(X,nc); v6 <- base$V[,6]; pa <- official(X)$P
  g <- CJ(n=c(50,100,150,250,400),rep=1:30)
  r <- rbindlist(mclapply(seq_len(nrow(g)),function(i) tryCatch({ q <- g[i]; idx <- sample(Nf,q$n); Xi <- X[idx,]
    s <- svdv(Xi); mp <- (1+sqrt(ncol(X)/q$n))^2; sh <- shmax(s$Z,5); eg <- max(mp,sh); K <- sum(s$ev>eg)
    cz <- if(K>0){ V <- vec(s,K); mx <- max(abs(crossprod(v6,V))); mx } else 0
    pw <- official(Xi)$P; pwa <- if(is.na(pw)) 12 else pw
    o1 <- lamM(wg(Xi,2,30,.25,pwa),gi); o2 <- lamM(wg(Xi,4,10,.05,pwa),gi); o3 <- lamM(wg(Xi,4,10,.05,10),gi)
    data.table(n=q$n,rep=q$rep,edge=eg,mp=mp,K=K,rmt_cos=cz,rmt_hit=cz>=.5,power_auto=pw,
      std_mod=NA_integer_,std_hit=o1$hit,std_size=o1$sz,fine_hit=o2$hit,fine_size=o2$sz,fine_n=o2$n,fine10_hit=o3$hit,fine10_size=o3$sz) },
    error=function(e) data.table(n=g$n[i],rep=g$rep[i],err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
  o(r,"C_downsample"); if("err"%in%names(r)) print(r[!is.na(err),.N,by=err]); r <- r[is.na(if("err"%in%names(r)) err else NA)]
  print(r[,.(reps=.N,edge=round(mean(edge),1),K=round(mean(K),1),RMT_cos=round(mean(rmt_cos),3),RMT_detect=mean(rmt_hit),WGCNA_std=mean(std_hit),WGCNA_fine_auto=mean(fine_hit),WGCNA_fine_p10=mean(fine10_hit),power_found=mean(!is.na(power_auto))),by=n][order(n)])
  print(r[,.(rmt_cos_sd=round(sd(rmt_cos),3),fine_size=as.numeric(median(fine_size,na.rm=TRUE)),std_size=as.numeric(median(std_size,na.rm=TRUE))),by=n][order(n)]) }
cat("done",TASK,"\n")
