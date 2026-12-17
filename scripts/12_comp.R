# component version: arguments TYPE
root <- "."; setwd(root); src <- readLines("scripts/02_run.R"); i0 <- grep("^RNGkind",src)-1
commandArgs <- function(...) c(Sys.getenv("CT"),"50"); eval(parse(text=src[1:i0])); pat0 <- rownames(X); Xmad <- X; clm <- cl
RNGkind("L'Ecuyer-CMRG"); set.seed(20261216); B <- 50
pc <- unique(fread("data/star/HNSC.genes.csv")[gene_type=="protein_coding",gene_name])
zs <- function(X){ Z <- scale(X); Z[is.na(Z)] <- 0; Z }
svdv <- function(X){ Z <- zs(X); N <- nrow(Z); G <- tcrossprod(Z)/N; e <- eigen(G,symmetric=TRUE); list(Z=Z,ev=e$values,u=e$vectors,N=N) }
vec <- function(s,k){ V <- crossprod(s$Z,s$u[,seq_len(k),drop=FALSE]); V <- sweep(V,2,sqrt(colSums(V^2)),"/"); sweep(V,2,ifelse(apply(V,2,function(v) sum(v[order(-abs(v))[1:50]]))<0,-1,1),"*") }
comp <- function(X,cores=1,edge=NULL){ s <- svdv(X); mp <- (1+sqrt(ncol(X)/nrow(X)))^2; sh <- max(unlist(mclapply(1:20,function(i) eigen(tcrossprod(apply(s$Z,2,sample))/nrow(X),TRUE,only.values=TRUE)$values[1],mc.cores=cores)))
  K <- sum(s$ev>max(mp,sh)); V <- vec(s,K); colnames(V) <- paste0("C",seq_len(K)); list(K=K,mp=mp,sh=sh,ev=s$ev[1:min(60,length(s$ev))],V=V,S=s$Z%*%V) }
cosm <- function(W,V) apply(abs(crossprod(W,V)),1,max)
## clinical covariates as specified: age + stage IV (+HPV)
cdr <- as.data.table(readxl::read_excel("data/TCGA-CDR.xlsx",sheet="TCGA-CDR",guess_max=20000))
num <- function(x) suppressWarnings(as.numeric(x)); s4 <- function(x){ r <- as.integer(grepl("^Stage IV",x)); r[!grepl("^Stage (IV|III|II|I)",x)] <- NA; r }
K <- cdr[,.(pat=bcr_patient_barcode,age=num(age_at_initial_pathologic_diagnosis),path4=s4(ajcc_pathologic_tumor_stage),clin4=s4(clinical_stage),OS=num(OS),tm=num(OS.time))]; K[,st4:=fifelse(is.na(path4),clin4,path4)]
ax <- fread("data/hnsc_auxiliary.txt"); K[,hpv:=c(Positive=1,Negative=0)[ax$hpv_status[match(pat,ax$bcr_patient_barcode)]]]
cox <- function(S,pats,set="adj"){ C <- K[match(pats,K$pat)]; D <- data.frame(age=C$age); if(mean(!is.na(C$st4))>=.5 && length(unique(na.omit(C$st4)))>1) D$st4 <- C$st4
  if(CT=="HNSC" && set!="noHPV") D$hpv <- C$hpv; i <- complete.cases(D)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(set=="HPVneg"){ i <- i&D$hpv==0; D$hpv <- NULL }
  if(sum(C$OS[i])<10||ncol(S)==0) return(NULL)
  r <- rbindlist(lapply(colnames(S),function(k){ z <- as.numeric(scale(S[i,k])); f <- suppressWarnings(coxph(Surv(C$tm[i],C$OS[i])~.,data=data.frame(z=z,D[i,,drop=FALSE]))); c1 <- summary(f)$coef["z",]
    data.table(set=set,module=k,n=sum(i),events=sum(C$OS[i]),covars=paste(names(D),collapse="+"),HR=exp(c1[1]),lo=exp(c1[1]-1.96*c1[3]),hi=exp(c1[1]+1.96*c1[3]),p=c1[5]) })); r[,q:=p.adjust(p,"BH")]; r }
CT <- Sys.getenv("CT"); sets <- if(CT=="HNSC") c("adj","noHPV","HPVneg") else "adj"
## inputs
D <- list(); g <- fread(sprintf("data/star/%s.genes.csv",CT)); sm <- fread(sprintf("data/star/%s.samples.csv",CT)); M <- matrix(readBin(sprintf("data/star/%s.f4",CT),"numeric",n=nrow(g)*nrow(sm),size=4),nrow=nrow(g)); k <- g$gene_type=="protein_coding"&!grepl("_PAR_Y",g$gene_id); M <- log2(M[k,]+1); rownames(M) <- make.unique(g$gene_name[k]); colnames(M) <- sm$pat
pick <- function(M,p){ M <- M[rowMeans(M)>1,]; t(M[order(-matrixStats::rowVars(M))[1:p],]) }
D$STAR_2000 <- pick(M,2000); D$STAR_5000 <- pick(M,5000); rm(M)
h <- names(fread("data/pancan_geneExp.tsv",nrows=0)); al <- h[substr(h,1,12)%in%pat0]; ty <- substr(al,14,15); al <- al[ty==c(LAML="03")[CT] | (is.na(c(LAML="03")[CT]) & ty=="01")]
q <- fread("data/merged_sample_quality_annotations.tsv"); al <- sort(setdiff(al,q[tolower(as.character(Do_not_use))=="true",aliquot_barcode])); al <- al[!duplicated(substr(al,1,12))]
E <- fread("data/pancan_geneExp.tsv",select=c("gene_id",al)); sy <- sub("\\|.*","",E$gene_id); E <- as.matrix(E[,-1]); ok <- sy%in%pc&!duplicated(sy)&rowSums(is.na(E))==0; E <- E[ok,]; rownames(E) <- sy[ok]; colnames(E) <- substr(al,1,12); E[E<0] <- 0; E <- log2(E+1)
D$PanCan_2000 <- pick(E,2000); D$PanCan_5000 <- pick(E,5000); rm(E); D$MAD5000 <- Xmad
LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); inf <- su <- gl <- list(); R <- list()
for(nm in names(D)){ X <- D[[nm]]; r <- comp(X,nc); R[[nm]] <- r; N <- nrow(X); if(r$K<1){ inf[[nm]] <- data.table(type=CT,input=nm,N=N,p=ncol(X),mp=r$mp,shuffle=r$sh,K=0L); next }
  st <- do.call(rbind,mclapply(1:B,function(b){ s <- svdv(X[sample(N,floor(.8*N)),]); mp <- (1+sqrt(ncol(X)/s$N))^2; cbind(cosm(r$V,vec(s,max(1,sum(s$ev>mp)))),cosm(r$V,vec(s,min(s$N-1,2*r$K+10)))) |> t() |> c() },mc.cores=nc)); cs <- matrix(colMeans(st),nrow=2)
  inf[[nm]] <- data.table(type=CT,input=nm,N=N,p=ncol(X),mp=r$mp,shuffle=r$sh,K=r$K)
  rk <- apply(abs(r$V),2,rank)/ncol(X); hit <- intersect(LAM,rownames(r$V)); lam <- if(length(hit)) colMeans(r$V[hit,,drop=FALSE])*sqrt(ncol(X)) else rep(NA,r$K)
  gl[[nm]] <- data.table(type=CT,input=nm,module=colnames(r$V),ev=r$ev[1:r$K],cos80=cs[1,],cos80_wide=cs[2,],lam_weight=lam,lam_genes=length(hit),top=apply(r$V,2,function(v) paste(rownames(r$V)[order(-abs(v))[1:15]],ifelse(v[order(-abs(v))[1:15]]>0,"+","-"),sep="",collapse=" ")))
  for(s in sets){ x <- cox(r$S,rownames(X),s); if(!is.null(x)) su[[paste(nm,s)]] <- cbind(type=CT,input=nm,method="RMT_component",x) } }
## same samples/genes (MAD5000): all methods, one yardstick
full <- readRDS(sprintf("results/%s_full.rds",CT))$full$lab; X <- Xmad; N <- nrow(X); W0 <- lapply(full,function(l) if(any(l>0)) ME(X,l)$W)
for(m in names(full)) if(!is.null(W0[[m]])) for(s in sets){ x <- cox(ME(X,full[[m]])$E,pat0,s); if(!is.null(x)) su[[paste(m,s)]] <- cbind(type=CT,input="MAD5000",method=m,x) }
yd <- rbindlist(mclapply(1:B,function(b) tryCatch({ i <- sample(N,floor(.8*N)); L <- both(X[i,])$lab; s <- svdv(X[i,]); o <- lapply(names(W0),function(m) if(!is.null(W0[[m]])) data.table(b=b,method=m,cos=mean(if(any(L[[m]]>0)) cosm(W0[[m]],ME(X[i,],L[[m]])$W) else 0)))
  o <- c(o,if(R$MAD5000$K>0) list(data.table(b=b,method="RMT_component",cos=mean(cosm(R$MAD5000$V,vec(s,max(1,sum(s$ev>(1+sqrt(ncol(X)/s$N))^2)))))))); cbind(type=CT,rbindlist(o)) },error=function(e) data.table(b=b,method="ERR",err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
w <- function(x,n) fwrite(rbindlist(x),sprintf("results/comp/%s_%s.csv",CT,n)); w(inf,"info"); w(gl,"components"); w(su,"cox"); fwrite(yd,sprintf("results/comp/%s_cos80.csv",CT)); saveRDS(R,sprintf("results/comp/%s_comp.rds",CT)); cat("done",CT,"\n")
