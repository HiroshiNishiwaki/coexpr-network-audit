# Step 4a: TCGA 33 cancers re-run under the new prescription (fixed power + mergeCutHeight 0.45)
# versus WGCNA's defaults. Same pre-fixed judging rules and 200-permutation null as before.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
s80 <- readLines("scripts/80_pancan_rw.R")
eval(parse(text=paste(s80[grep("^jac1 <- function",s80):(grep("^one <- function",s80)-1)],collapse="\n")))  # jac1, sets, coxq, permnull
dir.create("results/mch",showWarnings=FALSE); set.seed(20261223); NPERM <- 200
ty <- c("HNSC",readLines("data/types.txt")); MCH <- c(.25,.45); PWF <- c(9,12)

# TOM once per (matrix, power); then cut and merge at several merge heights
fc_multi <- function(C,X,P,mchs){ S <- (1+C)/2; A <- S^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,cutHeight=.995,pamRespectsDendro=TRUE,verbose=0))
  if(any(l0>0)) for(k in setdiff(unique(l0),0)){ i <- which(l0==k); s <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]
    r <- as.numeric(cor(X[,i],s)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l0[i] <- 0L else { l0[i[r<.3]] <- 0L; if(sum(l0==k)<30) l0[l0==k] <- 0L } }
  setNames(lapply(mchs,function(mc){ l <- l0; if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors); l }),
           paste0("mch",mchs)) }

one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X)
  g <- colnames(X); pats <- rownames(X); CT <<- t
  e <- eig(X); edge <- { s <- svdv(X); max((1+sqrt(p/N))^2, shmax(s$Z,5)) }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  pa <- official(X)$P; if(is.na(pa)) pa <- 12
  cfg <- CJ(mat=names(CM),power=c(pa,PWF))[,powlab:=ifelse(power==pa,"auto","fixed")][]
  cfg <- unique(cfg,by=c("mat","power"))
  out <- rbindlist(lapply(seq_len(nrow(cfg)),function(i){ m <- cfg$mat[i]; pw <- cfg$power[i]
    LS <- tryCatch(fc_multi(CM[[m]],X,pw,MCH),error=function(z) NULL); if(is.null(LS)) return(NULL)
    rbindlist(lapply(names(LS),function(nmv){ l <- LS[[nmv]]; cx <- coxq(l,X,pats)
      data.table(type=t,N=N,mat=m,power=pw,auto=pw==pa,mch=as.numeric(sub("mch","",nmv)),
        modules=nm(l),genes=sum(l>0),n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),
        best_q=if(is.null(cx)) NA_real_ else min(cx$q,na.rm=TRUE)) })) }),fill=TRUE)
  # permutation null for the two headline arms only
  pn <- rbindlist(lapply(list(list("raw",pa,.25,"default"),list("trunc",12,.45,"prescription")),function(a){
    LS <- tryCatch(fc_multi(CM[[a[[1]]]],X,a[[2]],a[[3]]),error=function(z) NULL); if(is.null(LS)) return(NULL)
    l <- LS[[1]]; v <- permnull(l,X,pats,NPERM)
    data.table(type=t,arm=a[[4]],mat=a[[1]],power=a[[2]],mch=a[[3]],modules=nm(l),
      perm_mean=mean(v),perm_fpr=mean(v>0)) }),fill=TRUE)
  list(sw=cbind(out,edge=edge,auto_power=pa),pn=pn) }

cat("cancers:",length(ty),"\n"); flush.console()
R <- mclapply(ty,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,mat="ERR",err=conditionMessage(e)))),
  mc.cores=6,mc.preschedule=FALSE)
SW <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); PN <- rbindlist(lapply(R,function(x) x$pn),fill=TRUE)
fwrite(SW,"results/mch/tcga_mch.csv"); fwrite(PN,"results/mch/tcga_mch_perm.csv")
if("err" %in% names(SW)) print(SW[!is.na(err),.(type,err)])
S <- SW[is.na(SW$err %||% NA)|TRUE][!is.na(n_prog)]
cat("\n== prognostic modules summed over 33 cancers, by arm\n")
print(S[,.(cancers_with_hit=sum(n_prog>0),total_prog=sum(n_prog),modules=round(mean(modules),1)),
  by=.(mat,powlab=ifelse(auto,"auto","fixed"),power,mch)][order(-total_prog)])
cat("\n== the two headline arms\n")
a1 <- S[mat=="raw"&auto==TRUE&mch==.25]; a2 <- S[mat=="trunc"&power==12&mch==.45]
cat(sprintf("default      (raw, auto power, mch .25): cancers %d, prognostic modules %d, mean modules %.1f\n",
  sum(a1$n_prog>0),sum(a1$n_prog),mean(a1$modules)))
cat(sprintf("prescription (trunc, power 12, mch .45): cancers %d, prognostic modules %d, mean modules %.1f\n",
  sum(a2$n_prog>0),sum(a2$n_prog),mean(a2$modules)))
if(nrow(PN)) { cat("\n== permutation null (200 label shuffles)\n")
  print(PN[,.(cancers=.N,perm_mean=round(mean(perm_mean),3),fpr=round(mean(perm_fpr),4)),by=arm]) }
cat("\ndone 107_mch_tcga\n")
