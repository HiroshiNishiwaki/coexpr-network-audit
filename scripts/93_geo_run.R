# External expansion: (a) frozen laminin score in every cohort, (b) raw vs MP truncation.
# Rules: results/check/判定基準_外部拡張_計算前.md
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
PW <- c(4:12,14,16,18); dir.create("results/geo",showWarnings=FALSE); set.seed(20261229); NPERM <- 200
HNC <- c("GSE41613","GSE117973")                       # head and neck, for (a)
BCO <- c("GSE39582","GSE84437","GSE68465","GSE37642-GPL96","GSE87211","GSE20685","GSE30219","GSE44001")
ALL <- c(HNC,BCO); FR <- fread("results/cptac/laminin_module_TCGA.csv")
ld <- function(g){ d <- sprintf("data/geo/proc/%s",g); gg <- fread(sprintf("%s/genes.csv",d)); C <- fread(sprintf("%s/clin.csv",d))
  M <- matrix(readBin(sprintf("%s/expr.f4",d),"numeric",n=nrow(gg)*nrow(C),size=4),nrow=nrow(gg))
  rownames(M) <- gg$gene; colnames(M) <- C$gsm; list(M=M,C=C) }
cx1 <- function(S,C,lab="score"){ S <- as.matrix(S); d <- data.frame(row.names=seq_len(nrow(C)))
  if(mean(!is.na(C$age))>.5) d$age <- C$age
  if(mean(!is.na(C$st4))>.5 && length(unique(na.omit(C$st4)))>1) d$st4 <- C$st4
  if(mean(!is.na(C$hpv))>.5 && length(unique(na.omit(C$hpv)))>1) d$hpv <- C$hpv
  cov <- if(!ncol(d)) "none" else paste(names(d),collapse="+")
  ok <- !is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(ncol(d)) ok <- ok & complete.cases(d)
  if(sum(C$OS[ok])<10) return(NULL)
  sv <- Surv(C$tm[ok],C$OS[ok]); D <- if(ncol(d)) d[ok,,drop=FALSE] else NULL
  rbindlist(lapply(seq_len(ncol(S)),function(j){ if(sd(S[ok,j])==0||!is.finite(sd(S[ok,j]))) return(NULL)
    dd <- cbind(z=as.numeric(scale(S[ok,j])), if(is.null(D)) NULL else D)
    f <- tryCatch(summary(coxph(sv~.,data=dd)),error=function(e) NULL); if(is.null(f)) return(NULL)
    data.table(module=colnames(S)[j],covars=cov,n=sum(ok),events=sum(C$OS[ok]),HR=f$coef["z",2],lo=f$conf.int["z",3],hi=f$conf.int["z",4],
      beta=f$coef["z",1],se=f$coef["z",3],p=f$coef["z",5],cindex=as.numeric(f$concordance[1])) }))}
## ---------------- (a) frozen laminin module ----------------
lam <- rbindlist(lapply(ALL,function(g){ L <- ld(g); hit <- intersect(FR$gene,rownames(L$M))
  if(length(hit)/nrow(FR) < .7) return(data.table(cohort=g,genes=length(hit),frac=length(hit)/nrow(FR),note="transplant not possible"))
  Z <- scale(t(L$M[hit,,drop=FALSE])); Z[is.na(Z)] <- 0; s <- svd(Z,nu=1,nv=1)$u[,1]
  if(mean(cor(t(L$M[hit,,drop=FALSE]),s))<0) s <- -s
  r <- cx1(matrix(s,ncol=1,dimnames=list(NULL,"laminin")),L$C)
  if(is.null(r)) return(data.table(cohort=g,genes=length(hit),frac=length(hit)/nrow(FR),note="too few events"))
  cbind(cohort=g,endp=L$C$endp[1],genes=length(hit),frac=round(length(hit)/nrow(FR),3),r) }),fill=TRUE)
fwrite(lam,"results/geo/laminin_all.csv"); cat("== (a) frozen TCGA-HNSC laminin module (232 genes) in each cohort\n")
print(lam[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,4) else x)])
## ---------------- (b) raw vs truncation ----------------
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
one <- function(g){ L <- ld(g); M <- L$M; C <- L$C
  mu <- rowMeans(M); Mx <- M[mu>=median(mu),,drop=FALSE]
  X <- t(Mx[order(-matrixStats::rowVars(Mx))[1:min(2000,nrow(Mx))],,drop=FALSE])
  N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); gn <- colnames(X)
  coxq <- function(l){ if(!any(l>0)) return(NULL); r <- cx1(ME(X,l)$E,C); if(is.null(r)||!nrow(r)) return(NULL)
    r[,q:=p.adjust(p,"BH")][,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
  e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- sum(e$values>edge)
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; q <- coxq(l)
    data.table(cohort=g,method=m,power=pw,auto=pw==pa,modules=nm(l),n_prog=if(is.null(q)) 0L else sum(q$q<.05)) }))))
  lab <- lapply(CM,function(cc) fromcor(cc,X,pa)$l)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,coxq); cxf <- coxq(fine); Sf <- sets(fine,gn)
  qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bf <- function(x){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=x)); c(max(sapply(Sf,jac1,b=x)), if(length(qf)>=j) qf[j] else 1) }
  qm <- function(x,m){ if(is.null(CX[[m]])) return(1); l <- lab[[m]]; ov <- sapply(CX[[m]]$k,function(k) jac1(gn[l==k],x))
    if(jac1(gn[l==0],x)>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
  cmp <- rbindlist(list(
    if(!is.null(CX$trunc)) rbindlist(lapply(which(CX$trunc$q<.05),function(i){ x <- gn[lab$trunc==CX$trunc$k[i]]; b <- bf(x); qr <- qm(x,"raw")
      data.table(cohort=g,dir="rescue",module=CX$trunc$module[i],size=length(x),HR=CX$trunc$HR[i],q=CX$trunc$q[i],q_other=qr,jac_fine=b[1],q_fine=b[2],A=qr>=.05,B=qr>=.05&&b[1]>=.2&&b[2]<.05) })),
    if(!is.null(CX$raw)) rbindlist(lapply(which(CX$raw$q<.05),function(i){ x <- gn[lab$raw==CX$raw$k[i]]; b <- bf(x); qo <- qm(x,"trunc")
      data.table(cohort=g,dir="loss",module=CX$raw$module[i],size=length(x),HR=CX$raw$HR[i],q=CX$raw$q[i],q_other=qo,jac_fine=b[1],q_fine=b[2],A=qo>=.05,B=qo>=.05&&b[1]>=.2&&b[2]<.05) }))),fill=TRUE)
  pnl <- function(l){ if(!any(l>0)) return(rep(0,NPERM)); E <- ME(X,l)$E
    d <- data.frame(row.names=seq_len(nrow(C))); if(mean(!is.na(C$age))>.5) d$age <- C$age
    if(mean(!is.na(C$st4))>.5&&length(unique(na.omit(C$st4)))>1) d$st4 <- C$st4
    if(mean(!is.na(C$hpv))>.5&&length(unique(na.omit(C$hpv)))>1) d$hpv <- C$hpv
    ok <- !is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(ncol(d)) ok <- ok&complete.cases(d)
    if(sum(C$OS[ok])<10) return(rep(0,NPERM))
    S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- if(ncol(d)) d[ok,,drop=FALSE] else NULL
    sapply(seq_len(NPERM),function(b){ i <- sample(nrow(Z))
      pv <- sapply(seq_len(ncol(Z)),function(j){ dd <- data.frame(z=Z[,j]); if(!is.null(D)) dd <- cbind(dd,D); tryCatch(summary(coxph(S[i]~.,data=dd))$coef["z",5],error=function(e) NA) })
      sum(p.adjust(pv,"BH")<.05,na.rm=TRUE) }) }
  pn <- rbindlist(lapply(names(lab),function(m) data.table(cohort=g,method=m,perm=seq_len(NPERM),n_sig=pnl(lab[[m]]))))
  geo <- data.table(cohort=g,N=N,p=p,pn=p/N,edge=edge,K=Kc,auto_power=pa,endp=C$endp[1],
    events=sum(C$OS[!is.na(C$OS)&!is.na(C$tm)&C$tm>0]),
    n_sig_raw=if(is.null(CX$raw)) 0L else sum(CX$raw$q<.05), n_sig_trunc=if(is.null(CX$trunc)) 0L else sum(CX$trunc$q<.05))
  list(sw=sw,cmp=cmp,pn=pn,geo=geo,mod=data.table(cohort=g,gene=gn,raw=lab$raw,trunc=lab$trunc)) }
R <- mclapply(BCO,function(g) tryCatch(one(g),error=function(e) list(sw=data.table(cohort=g,method="ERR",err=conditionMessage(e)))),mc.cores=4,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","geo","mod")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/geo/b_%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
cat("\n== (b) cohorts\n"); print(rbindlist(lapply(R,`[[`,"geo"),fill=TRUE)[order(-N)])
cat("\n== power robustness (of",length(PW),"powers)\n")
rb <- sw[,.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules))),by=.(cohort,method)]
print(dcast(rb,cohort~method,value.var="hits")); print(dcast(rb,cohort~method,value.var="mod_med"))
print(rb[,.(cohorts=.N,mean_hits=round(mean(hits),2),all=sum(hits==length(PW)),none=sum(hits==0)),by=method])
cat("\n== auto power only\n"); print(dcast(sw[auto==TRUE],cohort~method,value.var="n_prog")); print(sw[auto==TRUE,.(cohorts=.N,with_hit=sum(n_prog>0),total=sum(n_prog)),by=method])
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue / loss (PRIMARY = B)\n")
if(nrow(cmp)){ print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=dir]); print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=.(cohort,dir)])
  print(cmp[B==TRUE][order(q)][,.(cohort,dir,module,size,HR=round(HR,3),q=signif(q,2),q_other=signif(q_other,2),jac_fine=round(jac_fine,2))]) } else cat("none\n")
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); cat("\n== permutation null (",NPERM,"per cohort )\n")
print(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method])
print(dcast(pn[,.(fpr=round(mean(n_sig>0),3)),by=.(cohort,method)],cohort~method,value.var="fpr"))
cat("done geo_run\n")
