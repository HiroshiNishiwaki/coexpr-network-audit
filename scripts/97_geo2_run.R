# Batch 2: (a') PC score + fixed-weight score in every cohort; (b) raw vs truncation in the 4 new cohorts.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
PW <- c(4:12,14,16,18); dir.create("results/geo2",showWarnings=FALSE); set.seed(20261230); NPERM <- 200
NEW <- c("GSE2658","GSE10846","GSE32894","GSE21653")
OLD <- c("GSE41613","GSE117973","GSE39582","GSE84437","GSE68465","GSE37642-GPL96","GSE87211","GSE20685","GSE30219","GSE44001")
FR <- fread("results/cptac/laminin_module_TCGA.csv")
ldg <- function(g){ d <- sprintf("data/geo/proc/%s",g); gg <- fread(sprintf("%s/genes.csv",d)); C <- fread(sprintf("%s/clin.csv",d))
  M <- matrix(readBin(sprintf("%s/expr.f4",d),"numeric",n=nrow(gg)*nrow(C),size=4),nrow=nrow(gg))
  rownames(M) <- gg$gene; colnames(M) <- C$gsm; list(M=M,C=C,cohort=g) }
ldgse <- function(){ G <- fread("data/gse65858/genes.csv"); SM <- fread("data/gse65858/samples.csv")
  M <- matrix(readBin("data/gse65858/expr.f4","numeric",n=nrow(G)*nrow(SM),size=4),nrow=nrow(G))
  rownames(M) <- G$gene; colnames(M) <- SM$gsm
  C <- data.table(gsm=SM$gsm,age=suppressWarnings(as.numeric(SM$age)),st4=as.integer(grepl("^IV",SM$uicc_stage)),
    hpv=ifelse(SM$hpv_dna %in% c("HPV16","Other HPV"),1L,ifelse(SM$hpv_dna=="Negative",0L,NA_integer_)),
    tm=suppressWarnings(as.numeric(SM$os)),OS=as.integer(toupper(SM$os_event)=="TRUE"),endp="OS")
  k <- SM$tumor_type=="Primary"; list(M=M[,k,drop=FALSE],C=C[k],cohort="GSE65858") }
ldcp <- function(t){ g <- fread(sprintf("data/cptac/%s.genes.csv",t)); sm <- fread(sprintf("data/cptac/%s.samples.csv",t))
  M <- matrix(readBin(sprintf("data/cptac/%s.f4",t),"numeric",n=nrow(g)*nrow(sm),size=4),nrow=nrow(g))
  k <- g$gene_type=="protein_coding"&!grepl("_PAR_Y",g$gene_id); M <- log2(M[k,]+1)
  rownames(M) <- make.unique(g$gene_name[k]); colnames(M) <- sm$pat; M <- M[rowMeans(M)>1,]
  CL <- fread("data/cptac/clin.csv"); C <- CL[match(sm$pat,CL$pat)]
  list(M=M,C=data.table(gsm=sm$pat,age=C$age,st4=C$st4,hpv=NA_real_,tm=C$tm,OS=C$OS,endp="OS"),cohort=paste0("CPTAC-",t)) }
cx1 <- function(S,C){ S <- as.matrix(S); d <- data.frame(row.names=seq_len(nrow(C)))
  if(mean(!is.na(C$age))>.5) d$age <- C$age
  if(mean(!is.na(C$st4))>.5 && length(unique(na.omit(C$st4)))>1) d$st4 <- C$st4
  if(mean(!is.na(C$hpv))>.5 && length(unique(na.omit(C$hpv)))>1) d$hpv <- C$hpv
  cov <- if(!ncol(d)) "none" else paste(names(d),collapse="+")
  ok <- !is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(ncol(d)) ok <- ok & complete.cases(d)
  if(sum(C$OS[ok])<10) return(NULL)
  sv <- Surv(C$tm[ok],C$OS[ok]); D <- if(ncol(d)) d[ok,,drop=FALSE] else NULL
  rbindlist(lapply(seq_len(ncol(S)),function(j){ if(sd(S[ok,j])==0||!is.finite(sd(S[ok,j]))) return(NULL)
    dd <- data.frame(z=as.numeric(scale(S[ok,j]))); if(!is.null(D)) dd <- cbind(dd,D)
    f <- tryCatch(summary(coxph(sv~.,data=dd)),error=function(e) NULL)
    if(is.null(f)) return(NULL)
    data.table(score=colnames(S)[j],covars=cov,n=sum(ok),events=sum(C$OS[ok]),HR=f$coef["z",2],lo=f$conf.int["z",3],hi=f$conf.int["z",4],
      beta=f$coef["z",1],se=f$coef["z",3],p=f$coef["z",5],cindex=as.numeric(f$concordance[1])) }))}
scores <- function(L){ hit <- intersect(FR$gene,rownames(L$M))
  if(length(hit)/nrow(FR) < .7) return(data.table(cohort=L$cohort,genes=length(hit),frac=length(hit)/nrow(FR),note="transplant not possible"))
  Mh <- t(L$M[hit,,drop=FALSE]); Z <- scale(Mh); Z[is.na(Z)] <- 0
  pc <- svd(Z,nu=1,nv=1)$u[,1]; if(mean(cor(Mh,pc))<0) pc <- -pc              # primary: first principal component
  w <- FR$kME[match(hit,FR$gene)]; fx <- as.numeric(Z %*% (w/sqrt(sum(w^2)))) # secondary: frozen kME weights
  r <- cx1(cbind(PC=pc,fixed=fx),L$C)
  if(is.null(r)) return(data.table(cohort=L$cohort,genes=length(hit),frac=length(hit)/nrow(FR),note="too few events"))
  cbind(cohort=L$cohort,endp=L$C$endp[1],genes=length(hit),frac=round(length(hit)/nrow(FR),3),r) }
CPT <- sub("\\.f4$","",basename(Sys.glob("data/cptac/*.f4")))
LL <- c(lapply(c(NEW,OLD),ldg), list(ldgse()), lapply(CPT,ldcp))
A <- rbindlist(lapply(LL,function(L) tryCatch(scores(L),error=function(e) data.table(cohort=L$cohort,note=conditionMessage(e)))),fill=TRUE)
fwrite(A,"results/geo2/scores_all.csv"); cat("== laminin score in every external cohort: PC (primary) and frozen-weight (secondary)\n")
print(dcast(A[!is.na(HR)],cohort+endp+n+events~score,value.var=c("HR","p"))[order(-HR_PC)],nrows=60)
cat("\ncohorts that could not be scored:\n"); print(A[is.na(HR)])
## ---------------- (b) for the 4 new cohorts ----------------
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
one <- function(g){ L <- ldg(g); M <- L$M; C <- L$C
  mu <- rowMeans(M); Mx <- M[mu>=median(mu),,drop=FALSE]
  X <- t(Mx[order(-matrixStats::rowVars(Mx))[1:min(2000,nrow(Mx))],,drop=FALSE])
  N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); gn <- colnames(X)
  coxq <- function(l){ if(!any(l>0)) return(NULL); r <- cx1(ME(X,l)$E,C); if(is.null(r)||!nrow(r)) return(NULL)
    r[,q:=p.adjust(p,"BH")][,k:=as.integer(sub("M","",score))][,size:=sapply(k,function(j) sum(l==j))][] }
  e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- sum(e$values>edge)
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; q <- coxq(l)
    data.table(cohort=g,method=m,power=pw,auto=pw==pa,modules=nm(l),n_prog=if(is.null(q)) 0L else sum(q$q<.05)) }))))
  lab <- lapply(CM,function(cc) fromcor(cc,X,pa)$l)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,coxq); cxf <- coxq(fine); Sf <- sets(fine,gn)
  qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bfn <- function(x){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=x)); c(max(sapply(Sf,jac1,b=x)), if(length(qf)>=j) qf[j] else 1) }
  qmt <- function(x,m){ if(is.null(CX[[m]])) return(1); l <- lab[[m]]; ov <- sapply(CX[[m]]$k,function(k) jac1(gn[l==k],x))
    if(jac1(gn[l==0],x)>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
  cmp <- rbindlist(list(
    if(!is.null(CX$trunc)) rbindlist(lapply(which(CX$trunc$q<.05),function(i){ x <- gn[lab$trunc==CX$trunc$k[i]]; b <- bfn(x); qr <- qmt(x,"raw")
      data.table(cohort=g,dir="rescue",module=CX$trunc$score[i],size=length(x),HR=CX$trunc$HR[i],q=CX$trunc$q[i],q_other=qr,jac_fine=b[1],q_fine=b[2],A=qr>=.05,B=qr>=.05&&b[1]>=.2&&b[2]<.05) })),
    if(!is.null(CX$raw)) rbindlist(lapply(which(CX$raw$q<.05),function(i){ x <- gn[lab$raw==CX$raw$k[i]]; b <- bfn(x); qo <- qmt(x,"trunc")
      data.table(cohort=g,dir="loss",module=CX$raw$score[i],size=length(x),HR=CX$raw$HR[i],q=CX$raw$q[i],q_other=qo,jac_fine=b[1],q_fine=b[2],A=qo>=.05,B=qo>=.05&&b[1]>=.2&&b[2]<.05) }))),fill=TRUE)
  pnl <- function(l){ if(!any(l>0)) return(rep(0,NPERM)); E <- ME(X,l)$E
    d <- data.frame(row.names=seq_len(nrow(C))); if(mean(!is.na(C$age))>.5) d$age <- C$age
    if(mean(!is.na(C$st4))>.5&&length(unique(na.omit(C$st4)))>1) d$st4 <- C$st4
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
  list(sw=sw,cmp=cmp,pn=pn,geo=geo) }
R <- mclapply(NEW,function(g) tryCatch(one(g),error=function(e) list(sw=data.table(cohort=g,method="ERR",err=conditionMessage(e)))),mc.cores=4,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","geo")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/geo2/b_%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"]); sw <- sw[method!="ERR"]
cat("\n== (b) batch-2 cohorts\n"); print(rbindlist(lapply(R,`[[`,"geo"),fill=TRUE)[order(-N)])
rb <- sw[,.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules))),by=.(cohort,method)]
cat("\n== power robustness (of",length(PW),"powers)\n"); print(dcast(rb,cohort~method,value.var="hits")); print(dcast(rb,cohort~method,value.var="mod_med"))
print(rb[,.(cohorts=.N,mean_hits=round(mean(hits),2),none=sum(hits==0)),by=method])
cat("\n== auto power only\n"); print(dcast(sw[auto==TRUE],cohort~method,value.var="n_prog"))
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue / loss (PRIMARY = B)\n")
if(nrow(cmp)){ print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=dir]); print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=.(cohort,dir)]); print(cmp[B==TRUE][order(q)]) } else cat("none\n")
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); cat("\n== permutation null\n")
print(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method])
print(dcast(pn[,.(fpr=round(mean(n_sig>0),3)),by=.(cohort,method)],cohort~method,value.var="fpr")); cat("done geo2\n")
