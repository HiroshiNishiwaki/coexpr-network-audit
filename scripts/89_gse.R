# GSE65858 external validation. Rules fixed in results/check/判定基準_GSE65858検証_計算前.md
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
PW <- c(4:12,14,16,18); dir.create("results/gse",showWarnings=FALSE); set.seed(20261228); NPERM <- 200
G <- fread("data/gse65858/genes.csv"); SM <- fread("data/gse65858/samples.csv")
M <- matrix(readBin("data/gse65858/expr.f4","numeric",n=nrow(G)*nrow(SM),size=4),nrow=nrow(G))
rownames(M) <- G$gene; colnames(M) <- SM$gsm
cat("matrix",nrow(M),"genes x",ncol(M),"samples | tumor_type:",paste(names(table(SM$tumor_type)),table(SM$tumor_type),collapse=" "),"\n")
## clinical: age + stage IV + HPV
CLI <- data.table(pat=SM$gsm, age=suppressWarnings(as.numeric(SM$age)),
  st4=as.integer(grepl("^IV",SM$uicc_stage)),
  hpv=ifelse(SM$hpv_dna %in% c("HPV16","Other HPV"),1L, ifelse(SM$hpv_dna=="Negative",0L,NA_integer_)),
  tm=suppressWarnings(as.numeric(SM$os)), OS=as.integer(toupper(SM$os_event)=="TRUE"))
keep <- SM$tumor_type=="Primary" & !is.na(CLI$tm) & CLI$tm>0 & !is.na(CLI$OS)
CLI <- CLI[keep]; M <- M[,keep,drop=FALSE]
cat("usable",nrow(CLI),"| events",sum(CLI$OS),"| HPV+",sum(CLI$hpv==1,na.rm=TRUE),"HPV-",sum(CLI$hpv==0,na.rm=TRUE),"NA",sum(is.na(CLI$hpv)),
    "| stage IV",sum(CLI$st4),"| age NA",sum(is.na(CLI$age)),"\n")
HPVOK <- sum(CLI$hpv==1,na.rm=TRUE)>=5
coxg <- function(S,pats,set="adj"){ C <- CLI[match(pats,CLI$pat)]; S <- as.matrix(S)
  d <- data.frame(age=C$age,st4=C$st4); if(HPVOK && set=="adj") d$hpv <- C$hpv
  ok <- complete.cases(d)&!is.na(C$tm)&C$tm>0; if(set=="HPVneg") ok <- ok & !is.na(C$hpv) & C$hpv==0
  if(sum(C$OS[ok])<10) return(NULL)
  sv <- Surv(C$tm[ok],C$OS[ok]); D <- d[ok,,drop=FALSE]
  r <- rbindlist(lapply(seq_len(ncol(S)),function(j){ if(sd(S[ok,j])==0||!is.finite(sd(S[ok,j]))) return(NULL)
    f <- tryCatch(summary(coxph(sv~.,data=cbind(z=as.numeric(scale(S[ok,j])),D))),error=function(e) NULL); if(is.null(f)) return(NULL)
    data.table(set=set,module=colnames(S)[j],n=sum(ok),events=sum(C$OS[ok]),HR=f$coef["z",2],lo=f$conf.int["z",3],hi=f$conf.int["z",4],
      p=f$coef["z",5],cindex=as.numeric(f$concordance[1])) }))
  if(!nrow(r)) return(NULL); r[,q:=p.adjust(p,"BH")][] }
## ---------------- (a) frozen TCGA-HNSC laminin module ----------------
FR <- fread("results/cptac/laminin_module_TCGA.csv"); hit <- intersect(FR$gene,rownames(M))
cat("\n== (a) frozen laminin module: genes present",length(hit),"of",nrow(FR),"=",round(length(hit)/nrow(FR),3),"\n")
if(length(hit)/nrow(FR)>=.7){ Z <- scale(t(M[hit,,drop=FALSE])); Z[is.na(Z)] <- 0
  s <- svd(Z,nu=1,nv=1)$u[,1]; if(mean(cor(t(M[hit,,drop=FALSE]),s))<0) s <- -s
  S1 <- matrix(s,ncol=1,dimnames=list(NULL,"laminin"))
  lam <- rbindlist(lapply(c("adj","HPVneg"),function(st) coxg(S1,colnames(M),st)),fill=TRUE)
  fwrite(lam,"results/gse/laminin_validation.csv"); print(lam[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,4) else x)])
} else cat("TRANSPLANT NOT POSSIBLE (<70% of genes)\n")
## ---------------- (b) raw vs MP truncation ----------------
mu <- rowMeans(M); Mx <- M[mu>=median(mu),,drop=FALSE]                       # top 50% expressed
X <- t(Mx[order(-matrixStats::rowVars(Mx))[1:2000],,drop=FALSE])
N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X)
cat("\n== (b) X:",N,"samples x",p,"genes | p/n",round(p/N,2),"\n")
e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- sum(e$values>edge)
pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }; cat("edge",round(edge,3),"K",Kc,"auto power",pa,"\n")
CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,gg) lapply(setdiff(sort(unique(l)),0),function(k) gg[l==k])
coxq <- function(l){ if(!any(l>0)) return(NULL); cx <- coxg(ME(X,l)$E,pats,"adj"); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
sw <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PW,function(pw){ l <- fromcor(CM[[m]],X,pw)$l; cx <- coxq(l)
  data.table(method=m,power=pw,auto=pw==pa,modules=nm(l),n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),minq=if(is.null(cx)) NA_real_ else min(cx$q)) }))))
fwrite(sw,"results/gse/sw.csv"); cat("\n== power sweep\n"); print(sw)
cat("\n== power robustness (of",length(PW),"powers)\n"); print(sw[,.(hits=sum(n_prog>0),modules_med=as.numeric(median(modules))),by=method])
lab <- lapply(CM,function(C) fromcor(C,X,pa)$l)
fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
CX <- lapply(lab,coxq); cxf <- coxq(fine); Sf <- sets(fine,g)
qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
qmatch <- function(gg,m){ if(is.null(CX[[m]])) return(1); l <- lab[[m]]; ov <- sapply(CX[[m]]$k,function(k) jac1(g[l==k],gg))
  if(jac1(g[l==0],gg)>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
cmp <- rbindlist(list(
  if(!is.null(CX$trunc)) rbindlist(lapply(which(CX$trunc$q<.05),function(i){ gg <- g[lab$trunc==CX$trunc$k[i]]; bf <- bestfine(gg); qr <- qmatch(gg,"raw")
    data.table(dir="rescue",module=CX$trunc$module[i],size=length(gg),HR=CX$trunc$HR[i],q=CX$trunc$q[i],q_other=qr,jac_fine=bf[1],q_fine=bf[2],A=qr>=.05,B=qr>=.05&&bf[1]>=.2&&bf[2]<.05) })),
  if(!is.null(CX$raw)) rbindlist(lapply(which(CX$raw$q<.05),function(i){ gg <- g[lab$raw==CX$raw$k[i]]; bf <- bestfine(gg); qm <- qmatch(gg,"trunc")
    data.table(dir="loss",module=CX$raw$module[i],size=length(gg),HR=CX$raw$HR[i],q=CX$raw$q[i],q_other=qm,jac_fine=bf[1],q_fine=bf[2],A=qm>=.05,B=qm>=.05&&bf[1]>=.2&&bf[2]<.05) }))),fill=TRUE)
fwrite(cmp,"results/gse/cmp.csv"); cat("\n== rescue / loss at the auto power (PRIMARY = B)\n")
if(nrow(cmp)){ print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=dir]); print(cmp[order(q)][,lapply(.SD,function(x) if(is.numeric(x)) signif(x,3) else x)]) } else cat("no significant module in either arm\n")
permnull <- function(l,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- CLI[match(pats,CLI$pat)]
  d <- data.frame(age=C$age,st4=C$st4); if(HPVOK) d$hpv <- C$hpv
  ok <- complete.cases(d)&!is.na(C$tm)&C$tm>0; if(sum(C$OS[ok])<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); pv <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(pv,"BH")<.05,na.rm=TRUE) }) }
pn <- rbindlist(lapply(names(lab),function(m) data.table(method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]]))))
fwrite(pn,"results/gse/pn.csv"); cat("\n== permutation null (",NPERM,")\n")
print(merge(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method],
  data.table(method=names(lab),modules=sapply(lab,nm),obs=sapply(names(lab),function(m) if(is.null(CX[[m]])) 0L else sum(CX[[m]]$q<.05))),by="method"))
fwrite(data.table(gene=g,raw=lab$raw,trunc=lab$trunc),"results/gse/modules.csv")
fwrite(data.table(N=N,p=p,edge=edge,K=Kc,auto_power=pa,events=sum(CLI$OS),hpv_pos=sum(CLI$hpv==1,na.rm=TRUE)),"results/gse/geo.csv")
cat("done gse65858\n")
