# ATASK 1: rotation (varimax / ICA) of the RMT subspace | 2: median sigma + biwhitening | 3: NNSD power selection
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]))
A <- Sys.getenv("ATASK"); P <- as.integer(Sys.getenv("PGENES")); X <- D[[paste0("STAR_",P)]]; PT <- rownames(X); N <- nrow(X); p <- ncol(X)
LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); gi <- match(LAM,colnames(X)); o <- function(x,n) fwrite(x,sprintf("results/adv/A%s_%d_%s.csv",A,P,n)); set.seed(20261224)
ipr <- function(v) sum(v^4)/ (3/p)       # ratio to the Porter-Thomas noise expectation
ev2 <- function(X){ Z <- zs(X); e <- eigen(crossprod(Z)/nrow(Z),symmetric=TRUE); list(Z=Z,ev=pmax(e$values,0),V=e$vectors,N=nrow(X)) }
edgeOf <- function(s,p) max((1+sqrt(p/s$N))^2, shmax(s$Z,5))
if(A=="1"){ s <- ev2(X); eg <- edgeOf(s,p); Kc <- sum(s$ev>eg); V <- s$V[,1:Kc,drop=FALSE]; rownames(V) <- colnames(X); U <- sweep(V,2,sqrt(s$ev[1:Kc]),"*")
  cat("K",Kc,"\n"); rot <- list(none=V, varimax=unclass(varimax(U,normalize=FALSE)$loadings), promax=unclass(promax(U)$loadings))
  if(requireNamespace("fastICA",quietly=TRUE)){ set.seed(1); ic <- fastICA::fastICA(s$Z,n.comp=Kc,method="C",maxit=300,tol=1e-6); W <- ic$K%*%ic$W; rownames(W) <- colnames(X); rot$ICA <- W } else cat("fastICA not installed\n")
  res <- rbindlist(lapply(names(rot),function(r){ L <- rot[[r]]; L <- sweep(L,2,sqrt(colSums(L^2)),"/"); S <- s$Z%*%L; colnames(S) <- colnames(L) <- paste0("C",seq_len(ncol(L)))
    cx <- cox(S,PT,"adj"); cxh <- cox(S,PT,"HPVneg"); cs <- abs(cor(S)[,1]*0)
    lam <- colMeans(abs(L[gi,,drop=FALSE])); k6 <- which.max(lam)
    # soft membership: genes whose |loading|*sqrt(p) exceeds the PT 99% point
    mem <- apply(L,2,function(v) sum(abs(v)*sqrt(p)>2.576)); hard <- max.col(abs(L),"first")
    data.table(transform=r,comp=colnames(L),ipr_ratio=apply(L,2,ipr),neff=1/apply(L,2,function(v) sum(v^4)),n_PT99=mem,n_hard=as.integer(table(factor(hard,levels=seq_len(ncol(L))))),
      lam_absw=lam*sqrt(p),n_lam_hard=sapply(seq_len(ncol(L)),function(k) sum(hard[gi]==k)),is_lam=seq_len(ncol(L))==k6,
      HR=cx$HR[match(colnames(L),cx$module)],q=cx$q[match(colnames(L),cx$module)],q_hpvneg=cxh$q[match(colnames(L),cxh$module)],
      top12=apply(L,2,function(v) paste(rownames(L)[order(-abs(v))[1:12]],collapse=" "))) }))
  o(res,"rotation"); print(res[,.(comps=.N,ipr_med=round(median(ipr_ratio),2),ipr_max=round(max(ipr_ratio),2),neff_med=round(median(neff)),nPT99_med=as.numeric(median(n_PT99)),sig=sum(q<.05,na.rm=TRUE),sig_hpvneg=sum(q_hpvneg<.05,na.rm=TRUE)),by=transform])
  cat("\n== the laminin component under each rotation\n"); print(res[is_lam==TRUE,.(transform,comp,ipr_ratio=round(ipr_ratio,2),neff=round(neff),n_PT99,n_hard,n_lam_hard,lam_absw=round(lam_absw,2),HR=round(HR,3),q=signif(q,2),q_hpvneg=signif(q_hpvneg,2))]); print(res[is_lam==TRUE,.(transform,top12)])
  cat("\n== components with q<0.05\n"); print(res[q<.05,.(transform,comp,ipr_ratio=round(ipr_ratio,2),neff=round(neff),n_PT99,HR=round(HR,3),q=signif(q,2),top12)]) }
if(A=="2"){ ## median-based sigma (no iteration) + biwhitening
  mpmed <- function(n,p,B=10) median(unlist(lapply(1:B,function(i){ e <- eigen(crossprod(zs(matrix(rnorm(n*p),n)))/n,symmetric=TRUE,only.values=TRUE)$values; e[e>1e-8] })))
  biwhiten <- function(X,iter=60){ Z <- zs(X); W <- Z^2; u <- rep(1,nrow(Z)); v <- rep(1,ncol(Z))
    for(i in 1:iter){ u <- ncol(Z)/pmax(as.numeric(W%*%v),1e-9); v <- nrow(Z)/pmax(as.numeric(crossprod(W,u)),1e-9) }
    sweep(sweep(Z,1,sqrt(u/mean(u)),"*"),2,sqrt(v/mean(v)),"*") }
  NS <- c(520,250,150,100,50); r <- rbindlist(mclapply(seq_along(NS),function(j){ ni <- NS[j]; rbindlist(lapply(1:(if(ni==N) 1 else 10),function(rp){ Xi <- X[sample(N,ni),]
    base <- readRDS("results/check/PT2000_full.rds"); v6 <- base$V[,6]
    out <- list(); for(tr in c("raw","biwhiten")){ Z <- if(tr=="biwhiten") biwhiten(Xi) else zs(Xi); e <- eigen(crossprod(Z)/ni,symmetric=TRUE); ev <- pmax(e$values,0); nz <- ev[ev>1e-8]
      mm <- mpmed(ni,p); s2 <- median(nz)/mm; e_plain <- (1+sqrt(p/ni))^2; e_med <- s2*e_plain
      sh <- max(sapply(1:5,function(i) eigen(crossprod(zs(apply(Xi,2,sample)))/ni,symmetric=TRUE,only.values=TRUE)$values[1]))
      Kp <- sum(ev>max(e_plain,sh)); Km <- sum(ev>e_med)
      dv <- function(k) if(k<1) 0 else { Vv <- e$vectors[,1:k,drop=FALSE]; rownames(Vv) <- colnames(Xi); max(abs(crossprod(v6[rownames(Vv)],Vv))) }
      out[[tr]] <- data.table(n=ni,rep=rp,transform=tr,sigma2_med=s2,edge_plain=e_plain,edge_median=e_med,shuffle_max=sh,K_plain=Kp,K_median=Km,cos_plain=dv(Kp),cos_median=dv(Km)) }
    rbindlist(out) })) },mc.cores=min(nc,10)),fill=TRUE)
  o(r,"median_biwhiten"); print(r[,.(reps=.N,sigma2=round(mean(sigma2_med),3),edge_pl=round(mean(edge_plain),1),edge_med=round(mean(edge_median),1),K_plain=round(mean(K_plain),1),K_median=round(mean(K_median),1),det_plain=mean(cos_plain>=.5),det_median=mean(cos_median>=.5),cos_pl=round(mean(cos_plain),3),cos_md=round(mean(cos_median),3)),by=.(transform,n)][order(transform,-n)])
  cat("\nnoise control\n"); rn <- rbindlist(mclapply(NS,function(ni) rbindlist(lapply(1:10,function(rp){ Xi <- apply(X[sample(N,ni),],2,sample); Z <- zs(Xi); ev <- pmax(eigen(crossprod(Z)/ni,symmetric=TRUE,only.values=TRUE)$values,0)
    s2 <- median(ev[ev>1e-8])/mpmed(ni,p); data.table(n=ni,rep=rp,sigma2=s2,K_median=sum(ev>s2*(1+sqrt(p/ni))^2)) })),mc.cores=min(nc,10)),fill=TRUE); print(rn[,.(sigma2=round(mean(sigma2),3),K_median=round(mean(K_median),2),any=mean(K_median>0)),by=n][order(-n)]) }
if(A=="3"){ ## NNSD: Brody parameter of |R|^beta vs soft power
  R <- cor(X); brody <- function(s){ s <- s[s>0]; f <- function(b){ a <- gamma((b+2)/(b+1))^(b+1); -sum(log((b+1)*a*s^b)-a*s^(b+1)) }; optimize(f,c(0,1))$minimum }
  unf <- function(ev){ ev <- sort(ev); n <- length(ev); sp <- smooth.spline(ev,seq_len(n),df=12); d <- diff(predict(sp,ev)$y); d[d>0&is.finite(d)] }
  r <- rbindlist(mclapply(c(1:12,14,16,18,20),function(b){ Ab <- abs(R)^b; e <- eigen(Ab,symmetric=TRUE,only.values=TRUE)$values; s <- unf(e[e>1e-10]); s <- s/mean(s)
    ks_goe <- { x <- sort(s); max(abs(seq_along(x)/length(x) - (1-exp(-pi*x^2/4)))) }; ks_poi <- { x <- sort(s); max(abs(seq_along(x)/length(x) - (1-exp(-x)))) }
    data.table(power=b,brody=brody(s),ks_GOE=ks_goe,ks_Poisson=ks_poi,n_spacings=length(s)) },mc.cores=min(nc,8)),fill=TRUE)
  o(r,"nnsd"); print(r[,lapply(.SD,function(x) if(is.numeric(x)) round(x,4) else x)])
  cat("\nWGCNA auto power:",official(X)$P,"\n"); st <- pickSoftThreshold(X,powerVector=c(1:12,14,16,18,20),networkType="signed",RsquaredCut=.8,verbose=0,blockSize=p)
  print(data.table(power=st$fitIndices$Power,R2=round(st$fitIndices$SFT.R.sq,3))[,.(power,R2)])
  cat("\nNNSD transition (first power where Brody <= 0.5, i.e. closer to Poisson):",r[brody<=.5,min(power)],"\n")
  cat("Brody at the cliff: power 9 =",round(r[power==9,brody],3)," power 10 =",round(r[power==10,brody],3),"\n") }
cat("done ATASK",A,P,"\n")
