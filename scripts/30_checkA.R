# Check 1: official WGCNA granularity grid. writes results/check only
setwd("."); s12 <- readLines("scripts/12_comp.R"); Sys.setenv(CT="HNSC"); eval(parse(text=s12[1:grep("^D\\$STAR_2000",s12)]))
X <- D$STAR_2000; PT <- rownames(X); LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); gi <- match(LAM,colnames(X)); stopifnot(!anyNA(gi))
g <- CJ(net=c("signed","signed hybrid"),power=c(5,7,9,10,12),deepSplit=0:4,minModuleSize=c(10,20,30,50),mergeCutHeight=c(.05,.15,.25,.35))
cat("settings",nrow(g),"\n")
r <- mclapply(seq_len(nrow(g)),function(i) tryCatch({ q <- g[i]
  b <- blockwiseModules(X,power=q$power,networkType=q$net,TOMType="signed",corType="pearson",maxBlockSize=ncol(X)+1,
       deepSplit=q$deepSplit,minModuleSize=q$minModuleSize,mergeCutHeight=q$mergeCutHeight,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)
  l <- as.integer(b$colors); lab <- l[gi]; tb <- sort(table(lab[lab>0]),decreasing=TRUE)
  k <- if(length(tb)) as.integer(names(tb)[1]) else 0L; nlam <- if(k>0) sum(lab==k) else 0L; sz <- if(k>0) sum(l==k) else NA_integer_
  cx <- NULL; if(any(l>0)){ cx <- cox(ME(X,l)$E,PT,"adj"); cx <- cx[module==paste0("M",k)] }
  cbind(q,data.table(modules=length(setdiff(unique(l),0)),assigned=mean(l>0),lam_labels=paste(lab,collapse="/"),lam_module=k,n_lam=nlam,lam_size=sz,
    HR=if(!is.null(cx)&&nrow(cx)) cx$HR else NA_real_,lo=if(!is.null(cx)&&nrow(cx)) cx$lo else NA_real_,hi=if(!is.null(cx)&&nrow(cx)) cx$hi else NA_real_,
    p=if(!is.null(cx)&&nrow(cx)) cx$p else NA_real_,q_bh=if(!is.null(cx)&&nrow(cx)) cx$q else NA_real_)) },
  error=function(e) cbind(g[i],err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE)
r <- rbindlist(r,fill=TRUE); fwrite(r,"results/check/A_wgcna_grid.csv"); if("err"%in%names(r)) print(r[!is.na(err),.N,by=err])
r <- r[is.na(if("err"%in%names(r)) err else NA)]
for(mx in c(100,150,200)) for(need in 3:4){ r[[paste0("sep",need,"_",mx)]] <- r$n_lam>=need & !is.na(r$lam_size) & r$lam_size<=mx }
cat("\n== separate-and-small rate (n_lam>=3, size<=150)\n"); print(r[,.(settings=.N,sep=sum(sep3_150),pct=round(100*mean(sep3_150),1),sig=sum(sep3_150&q_bh<.05&HR>1,na.rm=TRUE)),by=net])
print(r[,.(settings=.N,sep3_100=sum(sep3_100),sep3_150=sum(sep3_150),sep3_200=sum(sep3_200),sep4_150=sum(sep4_150),sig=sum(sep3_150&q_bh<.05&HR>1,na.rm=TRUE)),by=.(net)])
cat("\n== by deepSplit / minModuleSize (signed)\n"); print(dcast(r[net=="signed"],deepSplit~minModuleSize,value.var="sep3_150",fun.aggregate=sum))
print(dcast(r[net=="signed"],power~mergeCutHeight,value.var="sep3_150",fun.aggregate=sum))
cat("\n== smallest module holding >=3 laminin genes\n"); print(r[n_lam>=3][order(lam_size)][1:12,.(net,power,deepSplit,minModuleSize,mergeCutHeight,modules,lam_module,n_lam,lam_size,HR=round(HR,3),p=signif(p,2),q_bh=signif(q_bh,2))])
cat("\n== any setting where that module is significant\n"); print(r[n_lam>=3&q_bh<.05&HR>1][order(lam_size)][,.(net,power,deepSplit,minModuleSize,mergeCutHeight,modules,n_lam,lam_size,HR=round(HR,3),q_bh=signif(q_bh,2))])
cat("\n== module count range\n"); print(r[,.(min=min(modules),med=as.numeric(median(modules)),max=max(modules),med_lamsize=as.numeric(median(lam_size,na.rm=TRUE))),by=.(net,deepSplit)])
cat("done A\n")
