# Methods and truth scoring. Rules: 判定基準_実験正解と別手法_計算前.md
suppressMessages({library(WGCNA);library(data.table);library(parallel);library(Matrix);library(igraph);library(leidenbase);library(ica)})
src <- readLines("./scripts/140_hdwgcna.R"); ff <- function(a,b) eval(parse(text=src[grep(a,src)[1]:(grep(b,src)[1]-1L)]),envir=globalenv()); setwd("."); source("scripts/hung_core.R"); ff("^zs <- ","^metacells <- ")
relab <- function(l,m) { t <- table(l[l>0]); l[l%in%as.integer(names(t)[t<m])] <- 0L; l }
tolist <- function(l) lapply(setdiff(sort(unique(l)),0),function(k) which(l==k))
kmeS <- function(X,ix){ f <- svd(scale(X[,ix,drop=FALSE]),nu=1,nv=0)$u[,1]; f <- f*sign(mean(cor(X[,ix,drop=FALSE],f))); as.numeric(cor(X,f)) }
hard <- function(X,l) { M <- tolist(l); list(mods=M,score=if(length(M)) sapply(M,function(i) kmeS(X,i)) else matrix(0,ncol(X),0)) }
m_wgcna <- function(X,C,P,t) hard(X,mmerge(cutx(C,P,t),X,.25))
m_ica <- function(X,k,seed){ set.seed(seed); s <- icafast(t(scale(X)),nc=k,maxit=300,Rmat=qr.Q(qr(matrix(rnorm(k*k),k))))$S; s <- scale(s); M <- c(lapply(1:k,function(j) which(s[,j]>3)),lapply(1:k,function(j) which(s[,j]< -3))); list(mods=M[lengths(M)>=10],score=cbind(s,-s)) }
m_nmf <- function(X,k,seed,it=200){ set.seed(seed); A <- t(X); A <- (A-apply(A,1,min))/apply(A,1,sd); p <- nrow(A); n <- ncol(A); sc <- sqrt(mean(A)/k); W <- matrix(runif(p*k),p)*2*sc; H <- matrix(runif(n*k),n)*2*sc
 for(z in 1:it){ G <- crossprod(H); B <- A%*%H; for(j in 1:k) W[,j] <- pmax(1e-12,W[,j]+(B[,j]-W%*%G[,j])/max(G[j,j],1e-12)); G <- crossprod(W); B <- crossprod(A,W); for(j in 1:k) H[,j] <- pmax(1e-12,H[,j]+(B[,j]-H%*%G[,j])/max(G[j,j],1e-12)) }
 W <- sweep(W,2,sqrt(colSums(H^2)),"*"); l <- relab(max.col(W,"first"),30); list(mods=tolist(l),score=W/rowSums(W)) }
knn <- function(C,K=20L){ p <- ncol(C); D <- C; diag(D) <- -2; e <- rbindlist(lapply(1:p,function(i){ o <- order(-D[i,])[1:K]; data.table(a=pmin(i,o),b=pmax(i,o),w=D[i,o]) })); e <- unique(e[w>0],by=c("a","b")); g <- make_empty_graph(p,directed=FALSE); g <- add_edges(g,rbind(e$a,e$b)); list(g=g,w=e$w) }
m_leiden <- function(X,g,r,seed) hard(X,relab(leiden_find_partition(g$g,partition_type="RBConfigurationVertexPartition",edge_weights=g$w,resolution_parameter=r,seed=seed,num_iter=10)$membership,30))
## ---- truth ----
rl <- function(f){ g <- strsplit(readLines(f),"\t"); n <- sapply(g,`[`,1); g <- lapply(g,function(x) unique(toupper(sub(",.*","",x[-(1:2)])))); names(g) <- n; g }
T_chip <- rl("data/tftruth/chip.txt"); T_per <- rl("data/tftruth/perturb.txt"); T_per <- T_per[grepl(" HUMAN ",names(T_per))]
tmat <- function(G,gn){ gn <- toupper(gn); M <- sapply(G,function(s) gn%in%s); M <- M[,colSums(M)>=10&colSums(M)<=1000,drop=FALSE]; M*1 }
curve <- function(M,tr=5L){ L <- lapply(1:ncol(M),function(j) which(M[,j]>0)); n <- length(L); for(z in seq_len(tr*n)){ q <- sample.int(n,2); a <- L[[q[1]]]; b <- L[[q[2]]]; co <- a%in%b; u <- c(a[!co],b[!(b%in%a)]); na <- sum(!co); if(na==0||length(u)==na) next; u <- u[sample.int(length(u))]; L[[q[1]]] <- c(a[co],u[seq_len(na)]); L[[q[2]]] <- c(b[b%in%a],u[-seq_len(na)]) }; R <- M*0; for(j in 1:n) R[L[[j]],j] <- 1; R }
hyp <- function(mods,M){ if(!length(mods)) return(matrix(1,ncol(M),0)); B <- matrix(0,nrow(M),length(mods)); for(j in seq_along(mods)) B[mods[[j]],j] <- 1; q <- crossprod(M,B); n <- colSums(M); m <- colSums(B); P <- phyper(q-1,n,nrow(M)-n,matrix(m,nrow(q),ncol(q),byrow=TRUE),lower.tail=FALSE); P }
rks <- function(S,M){ if(!ncol(S)) return(matrix(1,ncol(M),0)); R <- apply(S,2,rank); p <- nrow(M); n <- colSums(M); W <- crossprod(M,R)-n*(n+1)/2; pnorm((W-n*(p-n)/2-.5)/sqrt(n*(p-n)*(p+1)/12),lower.tail=FALSE) }
sigset <- function(P){ if(!ncol(P)) return(integer(0)); q <- matrix(p.adjust(P,"BH"),nrow(P)); which(rowSums(q<.05)>0) }
best <- function(P) if(ncol(P)) -log10(pmax(apply(P,1,min),1e-300)) else rep(0,nrow(P))
runall <- function(X,seed=1L){ C <- cor(X); dimnames(C) <- NULL; N <- nrow(X); p <- ncol(X); Z <- scale(X); lam <- pmax(eigen(crossprod(Z)/N,symmetric=TRUE,only.values=TRUE)$values,0); set.seed(20261216); edge <- max((1+sqrt(p/N))^2,shmax(Z,5)); k0 <- min(50,max(2,sum(lam>edge))); ks <- pmin(pmax(2,round(k0*c(.5,.75,1,1.25,1.5,2))),floor(N/2),100); g <- knn(C); sd <- 20261216L
 F <- list(wgcna=c(lapply(c(10,12,14),function(P) function() m_wgcna(X,C,P,"signed")),lapply(5:7,function(P) function() m_wgcna(X,C,P,"unsigned"))),
  ica=lapply(ks,function(k) function(s=sd) m_ica(X,k,s)),nmf=lapply(ks,function(k) function(s=sd) m_nmf(X,k,s)),leiden=lapply(c(.5,.75,1,1.5,2,3),function(r) function(s=sd) m_leiden(X,g,r,s)))
 O <- lapply(F,function(f) lapply(f,function(h) h())); for(m in c("ica","nmf","leiden")) O[[m]][[7]] <- F[[m]][[3]](sd+1L); attr(O,"k") <- c(k0=k0,ks); O }
score <- function(O,X){ rbindlist(lapply(c("chip","perturb"),function(tn){ M <- tmat(if(tn=="chip") T_chip else T_per,colnames(X)); if(ncol(M)<(if(tn=="chip") 50 else 20)) return(NULL); set.seed(20261216); N0 <- lapply(1:20,function(i) curve(M))
 rbindlist(lapply(c("set","cont"),function(ms){ f <- if(ms=="set") function(o,m) hyp(o$mods,m) else function(o,m) rks(o$score,m)
  rbindlist(lapply(names(O),function(me){ P <- lapply(O[[me]],f,M); s <- lapply(P,sigset); b <- sapply(P,best); nm <- sapply(O[[me]],function(o) length(o$mods)); nul <- sapply(O[[me]],function(o) mean(sapply(N0,function(m) length(sigset(f(o,m)))))); r6 <- 1:6
   prs <- t(combn(6,2)); if(length(s)>6) prs <- rbind(prs,c(3,7)); d <- rbindlist(lapply(1:nrow(prs),function(i){ a <- prs[i,1]; c2 <- prs[i,2]; u <- length(union(s[[a]],s[[c2]])); data.table(a=a,b=c2,u=u,turn=if(u<5) NA_real_ else 1-length(intersect(s[[a]],s[[c2]]))/u,rho=suppressWarnings(cor(b[,a],b[,c2],method="spearman")),na=nm[a],nb=nm[c2]) }))
   data.table(truth=tn,mode=ms,method=me,ntf=ncol(M),d,hit_a=lengths(s)[d$a],hit_b=lengths(s)[d$b],net_a=(lengths(s)-nul)[d$a],net_b=(lengths(s)-nul)[d$b]) })) })) })) }
