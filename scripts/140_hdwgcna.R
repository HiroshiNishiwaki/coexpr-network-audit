# Card 1: prospective, out-of-sample test of the bulk prediction formula on single-cell
# hdWGCNA metacell networks.
# Rules frozen in results/check/判定基準_NC本気3枚_計算前.md (card 1 + 追記5) before any single-cell
# matrix was read. The formula below was frozen from the 51 bulk cohorts, see 1-1.
# Run with the conda R: ~/envs/hdw3/bin/Rscript
setwd(".")
suppressMessages({library(Seurat); library(hdWGCNA); library(WGCNA); library(data.table)
                  library(Matrix); library(matrixStats)})
options(stringsAsFactors=FALSE)
# single-threaded: WGCNA refuses nThreads=1, so leave its threading at default and rely on OMP_NUM_THREADS=1
source("scripts/hung_core.R")
dir.create("results/sc",showWarnings=FALSE)
SC <- "data/sc"; NTOP <- 2000L; MAXCELL <- 3000L; KS <- c(10L,25L,50L); PWG <- c(4:12,14,16,18)

## ---- frozen prediction formula (fitted on the 51 bulk cohorts, never refitted) ----
B0 <- 0.271470; B1 <- 0.875265; B2 <- -0.005894          # intercept, lam1_frac, near_edge
B0s <- NA_real_; B1s <- NA_real_                          # filled below from the 1-variable fit
sb <- fread("results/multiverse51/summary51.csv")[is.na(err)]
m1 <- lm(j_type_wt ~ lam1_frac, data=sb); B0s <- coef(m1)[1]; B1s <- coef(m1)[2]
cat("frozen 2-var formula: Jhat =",B0,"+",B1,"* lam1_frac",B2,"* near_edge\n")
cat("frozen 1-var formula: Jhat =",round(B0s,6),"+",round(B1s,6),"* lam1_frac\n")

## ---- loaders (author cell-type labels only; no clustering, no manual annotation) ----
pick_types <- function(lab){ tb <- sort(table(lab),decreasing=TRUE); tb <- tb[tb>=500]
  names(tb)[seq_len(min(3L,length(tb)))] }

load_115978 <- function(){
  an <- fread(cmd=sprintf("zcat %s/GSE115978/GSE115978_cell.annotations.csv.gz",SC))
  cn <- names(an); cc <- cn[1]; ct <- grep("cell.types|cell_type|cell type",cn,value=TRUE)[1]
  lab <- setNames(as.character(an[[ct]]), as.character(an[[cc]]))
  keep <- pick_types(lab)
  M <- as.matrix(fread(cmd=sprintf("zcat %s/GSE115978/GSE115978_counts.csv.gz",SC),header=TRUE),rownames=1)
  cells <- intersect(colnames(M), names(lab)[lab %in% keep])
  list(M=M[,cells,drop=FALSE], lab=lab[cells], types=keep) }

load_txt10x <- function(dir, mfile, afile, idcol, ctcol){
  an <- fread(cmd=sprintf("zcat %s/%s/%s",SC,dir,afile))
  lab <- setNames(as.character(an[[ctcol]]), as.character(an[[idcol]]))
  keep <- pick_types(lab)
  set.seed(20261216L)
  sel <- unlist(lapply(keep,function(k){ v <- names(lab)[lab==k]
    if(length(v) > MAXCELL) sample(v,MAXCELL) else v }))
  hdr <- names(fread(cmd=sprintf("zcat %s/%s/%s | head -1",SC,dir,mfile)))
  sel <- intersect(sel,hdr)
  M <- as.matrix(fread(cmd=sprintf("zcat %s/%s/%s",SC,dir,mfile),header=TRUE,
        select=c(hdr[1],sel)),rownames=1)
  list(M=M, lab=lab[colnames(M)], types=keep) }

load_174367 <- function(){
  M <- Read10X_h5(sprintf("%s/GSE174367/GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5",SC))
  an <- fread(cmd=sprintf("zcat %s/GSE174367/GSE174367_snRNA-seq_cell_meta.csv.gz",SC))
  cn <- names(an); cc <- grep("Barcode|barcode|cell",cn,value=TRUE)[1]
  ct <- grep("Cell.Type|Cell_Type|celltype|cluster",cn,value=TRUE)[1]
  lab <- setNames(as.character(an[[ct]]), as.character(an[[cc]]))
  keep <- pick_types(lab)
  set.seed(20261216L)
  sel <- unlist(lapply(keep,function(k){ v <- intersect(names(lab)[lab==k],colnames(M))
    if(length(v) > MAXCELL) sample(v,MAXCELL) else v }))
  list(M=M[,sel,drop=FALSE], lab=lab[sel], types=keep) }

DS <- list(
  GSE115978 = load_115978,
  GSE132465 = function() load_txt10x("GSE132465","GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz",
                                     "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz","Index","Cell_type"),
  GSE144735 = function() load_txt10x("GSE144735","GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz",
                                     "GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz","Index","Cell_type"),
  GSE174367 = load_174367)

## ---- metacells via hdWGCNA, then the frozen bulk pipeline ------------------
prep <- function(M){ storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(max(M,na.rm=TRUE) > 100){ lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }
zs <- function(X) scale(X)
shmax <- function(Z,B=5L){ n <- nrow(Z)
  max(sapply(1:B,function(b){ Zs <- apply(Z,2,sample); max(eigen(crossprod(Zs)/n,symmetric=TRUE,only.values=TRUE)$values) })) }
adjm <- function(C,P,type) switch(type, signed=((1+C)/2)^P, unsigned=abs(C)^P)
cutx <- function(C,P,type){ A <- adjm(C,P,type); dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType=if(type=="signed") "signed" else "unsigned",verbose=0)
  d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2L,minClusterSize=30L,
        cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc(); l }
mmerge <- function(l,X,mc) if(length(setdiff(unique(l),0))>1)
  as.integer(mergeCloseModules(X,l,cutHeight=mc,verbose=0)$colors) else as.integer(l)
jnet <- function(la,lb){ ka <- setdiff(sort(unique(la)),0); kb <- setdiff(sort(unique(lb)),0)
  if(!length(ka)||!length(kb)) return(c(plain=NA_real_,wt=NA_real_))
  J <- outer(ka,kb,Vectorize(function(a,b){ ia <- la==a; ib <- lb==b; sum(ia&ib)/sum(ia|ib) }))
  sa <- sapply(ka,function(a) sum(la==a)); sb2 <- sapply(kb,function(b) sum(lb==b))
  K <- max(nrow(J),ncol(J)); Jp <- matrix(0,K,K); Jp[1:nrow(J),1:ncol(J)] <- J
  a <- hung_max(Jp); mj <- Jp[cbind(1:K,a)]
  ja <- mj[1:nrow(J)]; jb <- numeric(ncol(J))
  for(i in 1:K) if(i<=nrow(J) && a[i]<=ncol(J)) jb[a[i]] <- Jp[i,a[i]]
  c(plain=mean(mj), wt=(sum(ja*sa)/sum(sa) + sum(jb*sb2)/sum(sb2))/2) }

metacells <- function(M,lab,k){
  so <- CreateSeuratObject(counts=as(M,"dgCMatrix"), min.cells=3, min.features=100)
  so$celltype <- lab[colnames(so)]
  so <- NormalizeData(so, verbose=FALSE)
  so <- FindVariableFeatures(so, nfeatures=3000, verbose=FALSE)
  so <- ScaleData(so, features=VariableFeatures(so), verbose=FALSE)
  so <- RunPCA(so, features=VariableFeatures(so), npcs=30, verbose=FALSE)
  so <- SetupForWGCNA(so, gene_select="fraction", fraction=0.05, wgcna_name="x")
  so <- MetacellsByGroups(so, group.by="celltype", k=k, max_shared=10, min_cells=100,
                          ident.group="celltype", reduction="pca", verbose=FALSE)
  so <- NormalizeMetacells(so)
  mo <- GetMetacellObject(so)
  list(mat=GetAssayData(mo, layer="counts"), grp=mo$celltype) }

## ---------------- stage 1 : descriptors and PREDICTIONS (saved first) ------
UN <- list()
for(ds in names(DS)){
  z <- tryCatch(DS[[ds]](),error=function(e){ cat("LOAD FAIL",ds,":",conditionMessage(e),"\n"); NULL })
  if(is.null(z)) next
  cat("==",ds,"cells",ncol(z$M),"types",paste(z$types,collapse="/"),"\n"); flush.console()
  for(k in KS){
    mc <- tryCatch(metacells(z$M,z$lab,k),error=function(e){ cat(" metacell FAIL",ds,"k",k,":",conditionMessage(e),"\n"); NULL })
    if(is.null(mc)) next
    for(ct in z$types){
      cells <- names(mc$grp)[mc$grp==ct]
      if(length(cells) < 40){ cat(" skip",ds,ct,"k",k,"metacells",length(cells),"\n"); next }
      Mi <- as.matrix(mc$mat[,cells,drop=FALSE])
      X <- tryCatch(prep(Mi),error=function(e) NULL); if(is.null(X)||ncol(X)<200) next
      N <- nrow(X); p <- ncol(X)
      Z <- zs(X); ev <- eigen(crossprod(Z)/N,symmetric=TRUE); ev$values <- pmax(ev$values,0)
      edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
      lam <- ev$values; l1 <- lam[1]/sum(lam); ne <- sum(lam>=edge & lam<=1.5*edge)
      kk <- sum(lam>edge); gp <- if(kk<1||kk>=length(lam)) NA_real_ else lam[kk]/lam[kk+1]
      UN[[length(UN)+1L]] <- list(ds=ds,ct=ct,k=k,N=N,p=p,n_meta=length(cells),
        lam1_frac=l1,near_edge=ne,gap_ratio=gp,edge=edge,
        Jhat2=B0+B1*l1+B2*ne, Jhat1=as.numeric(B0s+B1s*l1), X=X, ev=ev)
      cat("  unit",ds,ct,"k",k,"metacells",length(cells),"lam1",round(l1,3),"ne",ne,
          "-> Jhat",round(B0+B1*l1+B2*ne,3),"\n"); flush.console() } } }
PRED <- rbindlist(lapply(UN,function(u) as.data.table(u[c("ds","ct","k","N","p","n_meta",
          "lam1_frac","near_edge","gap_ratio","Jhat2","Jhat1")])))
PRED[,predicted_collapse := Jhat2 < 0.5]
fwrite(PRED,"results/sc/predictions.csv")
cat("\n### PREDICTIONS WRITTEN BEFORE ANY J_net WAS COMPUTED ###\n")
print(PRED[,.(ds,ct,k,n_meta,lam1_frac=round(lam1_frac,3),near_edge,Jhat2=round(Jhat2,3),predicted_collapse)])
flush.console()

## ---------------- stage 2 : measure J_net ----------------------------------
OUT <- list()
for(i in seq_along(UN)){ u <- UN[[i]]; X <- u$X; N <- nrow(X); p <- ncol(X)
  C <- { ev <- u$ev; V <- ev$vectors; lam <- ev$values
         Cc <- V %*% (lam * t(V)); d <- sqrt(pmax(diag(Cc),1e-12)); Cc <- Cc/tcrossprod(d)
         diag(Cc) <- 1; pmin(pmax(Cc,-1),1) }
  f <- pickSoftThreshold.fromSimilarity((1+C)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  p0 <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L),sorted=FALSE)[,power:=pmax(1L,p0+dp)]
  setorder(G,type,mch,dp)
  L <- lapply(seq_len(nrow(G)),function(j) tryCatch(mmerge(cutx(C,G$power[j],G$type[j]),X,G$mch[j]),
        error=function(e) integer(p)))
  jt <- c(); jm <- c(); jp <- c()
  for(a in 1:nrow(G)) for(b in 1:nrow(G)) if(a<b){
    if(G$type[a]!=G$type[b] && G$mch[a]==G$mch[b] && G$dp[a]==G$dp[b]) jt <- c(jt, jnet(L[[a]],L[[b]])["wt"])
    if(G$mch[a]!=G$mch[b] && G$type[a]==G$type[b] && G$dp[a]==G$dp[b]) jm <- c(jm, jnet(L[[a]],L[[b]])["wt"])
    if(G$type[a]==G$type[b] && G$mch[a]==G$mch[b] && abs(G$dp[a]-G$dp[b])==4) jp <- c(jp, jnet(L[[a]],L[[b]])["wt"]) }
  OUT[[length(OUT)+1L]] <- data.table(ds=u$ds,ct=u$ct,k=u$k,p0=p0,
    J_type=median(jt,na.rm=TRUE), J_mch=median(jm,na.rm=TRUE), J_pow=median(jp,na.rm=TRUE),
    modules_med=as.numeric(median(sapply(L,function(l) length(setdiff(unique(l),0))))))
  cat("  measured",u$ds,u$ct,"k",u$k," J_type",round(median(jt,na.rm=TRUE),3),"\n"); flush.console() }
MES <- rbindlist(OUT)
R <- merge(PRED,MES,by=c("ds","ct","k"))
fwrite(R,"results/sc/sc_results.csv")

cat("\n===== CARD 1 : out-of-sample test of the frozen bulk formula =====\n")
print(R[,.(ds,ct,k,n_meta,lam1_frac=round(lam1_frac,3),near_edge,Jhat2=round(Jhat2,3),
           J_type=round(J_type,3),pred=predicted_collapse,actual=J_type<0.5)])
k25 <- R[k==25L & is.finite(J_type)]
use <- if(nrow(k25)>=10) k25 else R[is.finite(J_type)]
cat("\nunits used for the PRIMARY test:",nrow(use),if(nrow(k25)>=10) "(k=25 only)" else "(all k, fewer than 10 at k=25)","\n")
if(nrow(use)>=5){
  s2 <- suppressWarnings(cor.test(use$Jhat2,use$J_type,method="spearman"))
  s1 <- suppressWarnings(cor.test(use$Jhat1,use$J_type,method="spearman"))
  cat("PRIMARY   Spearman(Jhat 2-var, J_type) rho =",round(unname(s2$estimate),3)," p =",signif(s2$p.value,3),"\n")
  cat("secondary Spearman(Jhat 1-var, J_type) rho =",round(unname(s1$estimate),3)," p =",signif(s1$p.value,3),"\n")
  cat("  rho>=0.5 & p<0.05 -> the bulk formula transfers ; 0.3-0.5 or ns -> suggestive ; <0.3 -> FAILED\n")
  cat("binary agreement (declared collapse vs actual <0.5) :",
      round(mean(use$predicted_collapse == (use$J_type<0.5)),3)," (>=0.70 supports)\n")
  cat("mean absolute error |Jhat2 - J_type| :",round(mean(abs(use$Jhat2-use$J_type)),3),"\n")
} else cat("fewer than 5 usable units: the primary test cannot be run; reporting the table only\n")
cat("\nmetacell size k sweep (medians over units):\n")
print(R[,.(units=.N,lam1_frac=round(median(lam1_frac),3),near_edge=as.numeric(median(near_edge)),
           J_type=round(median(J_type,na.rm=TRUE),3),J_mch=round(median(J_mch,na.rm=TRUE),3),
           J_pow=round(median(J_pow,na.rm=TRUE),3)),by=k][order(k)])
cat("\ndone\n")
