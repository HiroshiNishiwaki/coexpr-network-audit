# Rules: 判定基準_トップ誌再解析_計算前.md ; arg = A/B/C/D
setwd("."); .libPaths(c("./Rlib",.libPaths()))
suppressMessages({library(data.table);library(WGCNA);library(fastcluster);library(dynamicTreeCut)}); options(stringsAsFactors=FALSE)
source("scripts/hung_core.R"); s <- readLines("scripts/136_multiverse51.R"); eval(parse(text=s[grep("^jmat <- ",s):(grep("^## ---- descriptors",s)-1)]))
s9 <- readLines("scripts/100_sim.R"); nm <- function(l) length(setdiff(unique(l),0)); id <- commandArgs(TRUE)[1]; dir.create("results/topjournal",showWarnings=FALSE); D <- "data/topjournal/"
log2n <- function(M){ g <- exp(rowMeans(log(M))); k <- is.finite(g)&g>0; sf <- apply(M[k,],2,function(x) median(x/g[k])); log2(t(t(M)/sf)+1) }
if(id=="A"){ z <- fread(cmd=paste0("zcat ",D,"[study A data].csv.gz")); M <- as.matrix(z[,-(1:2)]); sy <- z[[2]]; k <- rowSums(M>=5)>=3; M <- log2n(M[k,]); sy <- sy[k]; a <- list("hybrid",8,20,.15) }
if(id=="B"){ z <- fread(cmd=paste0("zcat ",D,"[study B data].tsv.gz")); M <- as.matrix(z[,-1]); g <- fread("data/star/ACC.genes.csv"); ec <- names(g)[sapply(g,function(x) any(grepl("^ENSG",x)))][1]; nc2 <- setdiff(grep("name|symbol",names(g),value=TRUE,ignore.case=TRUE),ec)[1]
  sy <- g[[nc2]][match(sub("\\..*","",z[[1]]),sub("\\..*","",g[[ec]]))]; k <- rowSums(M)>=100; M <- log2(M[k,]+1); sy <- sy[k]; a <- list("signed",18,100,.18) }
if(id=="C"){ z <- fread(cmd=paste0("zcat ",D,"[study C data].txt.gz")); M <- as.matrix(z[,-1]); sy <- z[[1]]; lib <- colSums(M); cpm <- t(t(M)/lib)*1e6; n0 <- 9; n1 <- if(n0>10) 10+(n0-10)*.7 else n0
  k <- rowSums(cpm>=10/median(lib)*1e6)>=n1 & rowSums(M)>=15; M <- M[k,]; sy <- sy[k]; M <- log2(t((t(M)+.5)/(colSums(M)+1))*1e6); a <- list("signed",18,30,.35) }
if(id=="D"){ z <- fread(paste0(D,"D_matrix.csv")); num <- sapply(z,is.numeric); M <- as.matrix(z[,..num]); sy <- as.character(z[[which(!num)[1]]]); cat("text columns:",names(z)[!num],"\n"); a <- list("hybrid",5,30,.25) }
storage.mode(M) <- "double"; k <- apply(M,1,sd)>0 & is.finite(rowSums(M)); X <- t(M[k,]); sy <- sy[k]; colnames(X) <- paste0("g",seq_len(ncol(X))); p <- ncol(X)
cat(id,"samples",nrow(X),"genes",p,"symbols",sum(!is.na(sy)&sy!=""),"\n"); flush.console()
C <- WGCNA::cor(X); dimnames(C) <- NULL; l1 <- sum(scale(X)%*%(v <- svd(scale(X),nu=0,nv=1)$v)^2)/(nrow(X)-1)/p; cat("lam1_frac",sum((scale(X)%*%v)^2)/(nrow(X)-1)/p,"w",abs(sum(v))/sum(abs(v)),"\n")
net <- function(ty,P){ t0 <- Sys.time(); A <- switch(ty,signed=((1+C)/2)^P,unsigned=abs(C)^P,hybrid=pmax(C,0)^P); T1 <- TOMsimilarity(A,TOMType="unsigned",verbose=0); rm(A); gc(); T1 <- 1-T1; h <- fastcluster::hclust(as.dist(T1),"average")
  l <- as.integer(cutreeDynamic(h,distM=T1,deepSplit=2L,minClusterSize=a[[3]],cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(T1); gc()
  if(nm(l)>1) l <- as.integer(mergeCloseModules(X,l,cutHeight=a[[4]],verbose=0)$colors); cat(ty,P,"modules",nm(l),"grey",round(mean(l==0),3),format(Sys.time()-t0),"\n"); flush.console(); l }
ty <- a[[1]]; P <- a[[2]]; S <- list(c(ty,P))
S <- c(S,if(ty=="signed") list(main=c("unsigned",P/2),same=c("unsigned",P)) else list(main=c("signed",2*P),same=c("signed",P),hyb_uns=c("unsigned",P)),list(pow_m2=c(ty,P-2),pow_p2=c(ty,P+2))); names(S)[1] <- "author"
L <- lapply(S,function(q) net(q[1],as.numeric(q[2]))); saveRDS(list(L=L,sy=sy,S=S),sprintf("results/topjournal/%s.rds",id))
g <- strsplit(readLines("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"),"\t"); bg <- unique(sy[!is.na(sy)&sy!=""]); H <- lapply(g,function(x) intersect(x[-(1:2)],bg)); names(H) <- sapply(g,`[`,1); n <- lengths(H); H <- H[n>=5&n<=500]; n <- lengths(H)
enr <- function(l){ ks <- setdiff(sort(unique(l)),0); o <- lapply(ks,function(k){ m <- intersect(unique(sy[l==k]),bg); x <- vapply(H,function(h) sum(h %in% m),0); q <- p.adjust(phyper(x-1,n,length(bg)-n,length(m),lower.tail=FALSE),"BH"); sort(q[q<.05]) }); names(o) <- ks; o }
E <- lapply(L,enr); top <- unlist(lapply(E$author,function(q) if(length(q)) names(q)[1]))
if(id=="D"){ d <- fread(paste0(D,"D_modules.csv")); m <- d[[1]][match(sy,d[[2]])]; k <- !is.na(m); ar <- WGCNA::randIndex(table(L$author[k],m[k]),adjust=TRUE); cat("authors' own modules",uniqueN(m[k]),"matched",sum(k),"ARI",ar,"\n") }
R <- rbindlist(lapply(names(S)[-1],function(x) data.table(id=id,cmp=x,set=paste(S[[x]],collapse=" "),J=unname(jnet(L$author,L[[x]])["wt"]),mod_author=nm(L$author),mod=nm(L[[x]]),grey_author=mean(L$author==0),grey=mean(L[[x]]==0),annotated=length(top),kept=sum(top %in% unlist(lapply(E[[x]],names))))))
fwrite(R,sprintf("results/topjournal/%s.csv",id)); print(R); cat("done\n")
