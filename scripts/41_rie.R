# Rotationally invariant estimator vs eigenvalue clipping ; arg PGENES
setwd("."); s20 <- readLines("scripts/20_improve.R"); Sys.setenv(CT="HNSC",TASK="0"); eval(parse(text=s20[1:grep("^set.seed",s20)]))
P <- as.integer(Sys.getenv("PGENES")); X <- D[[paste0("STAR_",P)]]; PT <- rownames(X); N <- nrow(X); p <- ncol(X); LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); gi <- match(LAM,colnames(X))
o <- function(x,n) fwrite(x,sprintf("results/check/RIE2_%d_%s.csv",P,n)); set.seed(20261220)
eig <- function(X){ Z <- zs(X); C <- crossprod(Z)/nrow(Z); e <- eigen(C,symmetric=TRUE); e$values <- pmax(e$values,0); e }
# Bun-Bouchaud-Potters RIE: xi_i = lam_i / |1 - q + q*lam_i*g(lam_i - i*eta)|^2 , eta = N^-1/2
# leave-one-out Stieltjes transform: the self term 1/(lam_i-lam_i) destroys the estimate for outliers
rie_vals <- function(lam,q,N){ p <- length(lam); eta <- N^(-.5); z <- complex(real=lam,imaginary=-eta)
  g <- sapply(seq_along(z),function(i) sum(1/(z[i]-lam[-i]))/p); xi <- lam/Mod(1-q+q*z*g)^2; Re(xi) }
# Ledoit-Wolf analytical nonlinear shrinkage (kernel estimator), for cross-check
lw_vals <- function(lam,N){ p <- length(lam); lam <- sort(lam); ip <- min(p,N-1); l <- lam[(p-ip+1):p]; q <- ip/N
  h <- N^(-1/3); H <- outer(l,l,function(a,b) (a-b)/(b*h)); Hs <- outer(l,l,function(a,b) (a+b)/(b*h))
  ft <- rowMeans(sqrt(pmax(4-H^2,0))/(2*pi*outer(l,l,function(a,b) b*h)))
  Hft <- rowMeans((sign(H)*sqrt(pmax(H^2-4,0))-H)/(2*pi*outer(l,l,function(a,b) b*h)))
  den <- (pi*q*l*ft)^2+(1-q-pi*q*l*Hft)^2; xi <- l/den; r <- rep(mean(xi),p); r[(p-ip+1):p] <- xi; r }
clean <- function(e,kind,edge=NULL){ lam <- e$values; q <- p/N
  v <- switch(kind, rie=rie_vals(lam,q,N), clip={ k <- sum(lam>edge); l <- lam; if(k<p) l[(k+1):p] <- mean(lam[(k+1):p]); l }, trunc={ k <- sum(lam>edge); l <- lam; if(k<p) l[(k+1):p] <- 0; l }, raw=lam)
  C <- e$vectors%*%(v*t(e$vectors)); d <- sqrt(pmax(diag(C),1e-12)); C <- C/tcrossprod(d); diag(C) <- 1; list(C=pmin(pmax(C,-1),1),vals=v) }
E0 <- eig(X); edge <- { s <- svdv(X); max((1+sqrt(p/N))^2, shmax(s$Z)) }; Kc <- sum(E0$values>edge); cat("p",p,"N",N,"edge",round(edge,2),"K",Kc,"\n")
CL <- lapply(c("raw","trunc","clip","rie"),function(k) clean(E0,k,edge)); names(CL) <- c("raw","trunc","clip","rie")
vt <- data.table(i=1:p,lambda=E0$values,rie=CL$rie$vals,clip=CL$clip$vals,trunc=CL$trunc$vals); o(vt,"eigenvalues")
print(vt[c(1:8,Kc,Kc+1,round(p/2),p)][,lapply(.SD,function(x) round(x,3))])
cat("RIE shrinks top eigenvalue",round(E0$values[1],1),"->",round(CL$rie$vals[1],1),"; bulk mean",round(mean(E0$values[(Kc+1):p]),3),"->",round(mean(CL$rie$vals[(Kc+1):p]),3),"\n")
## (a) components: eigenvectors are identical under RIE; only weights change
S_tr <- zs(X)%*%vec(svdv(X),Kc); S_rie <- sweep(S_tr,2,sqrt(pmax(CL$rie$vals[1:Kc],0)/E0$values[1:Kc]),"*")
cat("cor of RIE-weighted and truncated component scores:",round(range(diag(cor(S_tr,S_rie))),4),"\n")
## (b) WGCNA from each matrix
mm <- function(CC,Xi,pw=NULL) fromcor(CC,Xi,pw)
F <- lapply(names(CL),function(k) mm(CL[[k]]$C,X)); names(F) <- names(CL); of <- official(X)
F$official <- list(l=of$l,P=of$P); lab <- lapply(F,`[[`,"l")
info <- rbindlist(lapply(names(lab),function(k){ l <- lab[[k]]; lm <- l[gi]; tb <- sort(table(lm[lm>0]),decreasing=TRUE); kk <- if(length(tb)) as.integer(names(tb)[1]) else 0L
  data.table(method=k,power=F[[k]]$P,modules=nm(l),assigned=mean(l>0),lam_module=kk,n_lam=if(kk>0) sum(lm==kk) else 0L,lam_size=if(kk>0) sum(l==kk) else NA_integer_) })); print(info)
su <- rbindlist(lapply(names(lab),function(k) if(any(lab[[k]]>0)) rbindlist(lapply(c("adj","HPVneg"),function(s) cbind(method=k,cox(ME(X,lab[[k]])$E,PT,s)))))); o(su,"cox")
print(su[,.(tested=.N,sig=sum(q<.05),minq=signif(min(q),2)),by=.(method,set)])
print(merge(info[,.(method,module=paste0("M",lam_module),n_lam,lam_size)],su,by=c("method","module"))[,.(method,module,n_lam,lam_size,set,HR=round(HR,3),lo=round(lo,3),hi=round(hi,3),p=signif(p,2),q=signif(q,2))])
fwrite(data.table(gene=colnames(X),as.data.table(lab)),sprintf("results/check/RIE2_%d_modules.csv",P))
W0 <- lapply(lab,function(l) if(any(l>0)) ME(X,l)$W)
st <- rbindlist(mclapply(1:40,function(b) tryCatch({ i <- sample(N,floor(.8*N)); Xi <- X[i,]; ei <- eig(Xi); eg <- { s <- svdv(Xi); max((1+sqrt(p/nrow(Xi)))^2, shmax(s$Z)) }
  L <- lapply(names(CL),function(k) mm(clean(ei,k,eg)$C,Xi,F[[k]]$P)$l); names(L) <- names(CL); L$official <- official(Xi,of$P)$l
  rbindlist(lapply(names(L),function(k) data.table(b=b,method=k,ari=ari(lab[[k]],L[[k]]),jaccard=jac(lab[[k]],L[[k]]),cos=if(any(L[[k]]>0)&&!is.null(W0[[k]])) mean(cosm(W0[[k]],ME(Xi,L[[k]])$W)) else 0,k=nm(L[[k]])))) },
  error=function(e) data.table(b=b,method="ERR",err=conditionMessage(e))),mc.cores=if(p>3000) 6 else nc,mc.preschedule=FALSE),fill=TRUE)
o(st,"stability"); print(st[method=="ERR",.N]); print(st[method!="ERR",.(ari=round(mean(ari),3),jaccard=round(mean(jaccard),3),cos80=round(mean(cos),3),k=round(mean(k),1)),by=method])
cat("done RIE",P,"\n")
