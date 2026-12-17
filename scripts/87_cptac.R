# CPTAC-3 external validation. Rules fixed in results/check/判定基準_CPTAC検証_計算前.md
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
PW <- c(4:12,14,16,18); dir.create("results/cptac",showWarnings=FALSE); set.seed(20261227); NPERM <- 200
CL <- fread("data/cptac/clin.csv")
TY <- sub("\\.f4$","",basename(Sys.glob("data/cptac/*.f4")))
loadC <- function(t,np=NULL){ g <- fread(sprintf("data/cptac/%s.genes.csv",t)); sm <- fread(sprintf("data/cptac/%s.samples.csv",t))
  M <- matrix(readBin(sprintf("data/cptac/%s.f4",t),"numeric",n=nrow(g)*nrow(sm),size=4),nrow=nrow(g))
  k <- g$gene_type=="protein_coding"&!grepl("_PAR_Y",g$gene_id); M <- log2(M[k,]+1)
  rownames(M) <- make.unique(g$gene_name[k]); colnames(M) <- sm$pat; M <- M[rowMeans(M)>1,]
  if(is.null(np)) t(M) else t(M[order(-matrixStats::rowVars(M))[1:min(np,nrow(M))],]) }
## Cox on CPTAC: age + stage IV, no HPV (not available).  tv = "tm" (pre-registered) or "tm2" (sensitivity)
coxc <- function(S,pats,tv="tm"){ C <- CL[match(pats,CL$pat)]; S <- as.matrix(S)
  d <- data.frame(age=C$age); if(sum(C$st4,na.rm=TRUE)>=5) d$st4 <- C$st4
  tt <- C[[tv]]; ok <- complete.cases(d)&!is.na(C$OS)&!is.na(tt)&tt>0
  if(sum(C$OS[ok],na.rm=TRUE)<10) return(NULL)
  sv <- Surv(tt[ok],C$OS[ok]); D <- d[ok,,drop=FALSE]
  r <- rbindlist(lapply(seq_len(ncol(S)),function(j){ z <- scale(S[ok,j]); if(!is.finite(sd(S[ok,j]))||sd(S[ok,j])==0) return(NULL)
    f <- tryCatch(summary(coxph(sv~.,data=cbind(z=as.numeric(z),D))),error=function(e) NULL); if(is.null(f)) return(NULL)
    data.table(module=colnames(S)[j],n=sum(ok),events=sum(C$OS[ok]),HR=f$coef["z",2],lo=f$conf.int["z",3],hi=f$conf.int["z",4],p=f$coef["z",5],
      cindex=as.numeric(f$concordance[1])) }))
  if(!nrow(r)) return(NULL); r[,q:=p.adjust(p,"BH")][] }
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
coxq <- function(l,X,pats){ if(!any(l>0)) return(NULL); cx <- coxc(ME(X,l)$E,pats); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
permnull <- function(l,X,pats,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- CL[match(pats,CL$pat)]
  d <- data.frame(age=C$age); if(sum(C$st4,na.rm=TRUE)>=5) d$st4 <- C$st4
  ok <- complete.cases(d)&!is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(sum(C$OS[ok],na.rm=TRUE)<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); pv <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(pv,"BH")<.05,na.rm=TRUE) }) }
## ---------------- (a) transplant the frozen TCGA-HNSC laminin module ----------------
FR <- fread("results/cptac/laminin_module_TCGA.csv")
lamres <- rbindlist(lapply(TY,function(t){ M <- loadC(t); hit <- intersect(FR$gene,colnames(M))
  if(length(hit)/nrow(FR) < .7) return(data.table(type=t,genes=length(hit),frac=length(hit)/nrow(FR),note="too few genes"))
  Z <- scale(M[,hit,drop=FALSE]); Z[is.na(Z)] <- 0; pc <- svd(Z,nu=1,nv=1)
  s <- pc$u[,1]; if(mean(cor(M[,hit],s))<0) s <- -s
  o <- rbindlist(lapply(c("tm","tm2"),function(tv){ r <- coxc(matrix(s,ncol=1,dimnames=list(NULL,"laminin")),rownames(M),tv)
    if(is.null(r)) NULL else cbind(type=t,time=tv,genes=length(hit),frac=round(length(hit)/nrow(FR),3),r) }),fill=TRUE)
  o }),fill=TRUE)
fwrite(lamres,"results/cptac/laminin_validation.csv"); cat("== (a) frozen TCGA-HNSC laminin module in CPTAC (age + stage IV adjusted, no HPV)\n")
print(lamres[,lapply(.SD,function(x) if(is.numeric(x)) round(x,4) else x)])
## ---------------- (b) raw vs MP truncation, same rules as TCGA ----------------
one <- function(t){ X <- loadC(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X)
  e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- sum(e$values>edge)
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; cx <- coxq(l,X,pats)
    data.table(type=t,N=N,method=m,power=pw,auto=pw==pa,modules=nm(l),n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),minq=if(is.null(cx)) NA_real_ else min(cx$q)) }))))
  lab <- lapply(CM,function(C) fromcor(C,X,pa)$l)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,function(.l) coxq(.l,X,pats)); cxf <- coxq(fine,X,pats); Sf <- sets(fine,g)
  qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
  qmatch <- function(gg,m){ if(is.null(CX[[m]])) return(1); l <- lab[[m]]; ov <- sapply(CX[[m]]$k,function(k) jac1(g[l==k],gg))
    if(jac1(g[l==0],gg)>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
  cmp <- rbindlist(list(
    if(!is.null(CX$trunc)) rbindlist(lapply(which(CX$trunc$q<.05),function(i){ gg <- g[lab$trunc==CX$trunc$k[i]]; bf <- bestfine(gg); qr <- qmatch(gg,"raw")
      data.table(type=t,N=N,dir="rescue",module=CX$trunc$module[i],size=length(gg),HR=CX$trunc$HR[i],q=CX$trunc$q[i],q_other=qr,jac_fine=bf[1],q_fine=bf[2],A=qr>=.05,B=qr>=.05&&bf[1]>=.2&&bf[2]<.05) })),
    if(!is.null(CX$raw)) rbindlist(lapply(which(CX$raw$q<.05),function(i){ gg <- g[lab$raw==CX$raw$k[i]]; bf <- bestfine(gg); qm <- qmatch(gg,"trunc")
      data.table(type=t,N=N,dir="loss",module=CX$raw$module[i],size=length(gg),HR=CX$raw$HR[i],q=CX$raw$q[i],q_other=qm,jac_fine=bf[1],q_fine=bf[2],A=qm>=.05,B=qm>=.05&&bf[1]>=.2&&bf[2]<.05) }))),fill=TRUE)
  pn <- rbindlist(lapply(names(lab),function(m) data.table(type=t,method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]],X,pats))))
  geo <- data.table(type=t,N=N,pn=p/N,edge=edge,K=Kc,auto_power=pa,
    events=CL[match(pats,CL$pat),sum(OS,na.rm=TRUE)],
    n_sig_raw=if(is.null(CX$raw)) 0L else sum(CX$raw$q<.05), n_sig_trunc=if(is.null(CX$trunc)) 0L else sum(CX$trunc$q<.05))
  list(sw=sw,cmp=cmp,pn=pn,geo=geo) }
R <- mclapply(TY,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,method="ERR",err=conditionMessage(e)))),mc.cores=5,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","geo")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/cptac/%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
cat("\n== (b) cohort geometry\n"); print(rbindlist(lapply(R,`[[`,"geo"),fill=TRUE)[order(-N)])
cat("\n== power robustness (of",length(PW),"powers, >=1 prognostic module q<.05)\n")
rb <- sw[,.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules))),by=.(type,method)]
print(dcast(rb,type~method,value.var="hits")); print(dcast(rb,type~method,value.var="mod_med"))
print(rb[,.(cancers=.N,mean_hits=round(mean(hits),2),all=sum(hits==length(PW)),none=sum(hits==0)),by=method])
cat("\n== auto power only\n"); print(dcast(sw[auto==TRUE],type~method,value.var="n_prog")); print(sw[auto==TRUE,.(cancers=.N,with_hit=sum(n_prog>0),total=sum(n_prog)),by=method])
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue / loss (PRIMARY = B)\n")
if(nrow(cmp)){ print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=dir]); print(cmp[order(q)][,.(type,dir,module,size,HR=round(HR,3),q=signif(q,2),q_other=signif(q_other,2),jac_fine=round(jac_fine,2),A,B)]) } else cat("none\n")
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); cat("\n== permutation null (",NPERM,"per cancer )\n")
print(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method]); cat("done cptac\n")
