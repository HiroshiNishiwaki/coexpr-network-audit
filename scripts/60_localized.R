# Localized / Deflated RMT. env PGENES
setwd("."); s20 <- readLines("scripts/20_improve.R"); Sys.setenv(CT="HNSC",TASK="0"); eval(parse(text=s20[1:grep("^set.seed",s20)]))
P <- as.integer(Sys.getenv("PGENES")); Xf <- D[[paste0("STAR_",P)]]; p <- ncol(Xf); Nf <- nrow(Xf); LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3")
o <- function(x,n) fwrite(x,sprintf("results/localized/L%d_%s.csv",P,n)); set.seed(20261221)
int <- function(X) apply(X,2,function(x) qnorm((rank(x)-.5)/length(x)))      # rank-based inverse normal
ev_of <- function(X){ Z <- zs(X); e <- eigen(tcrossprod(Z)/nrow(Z),symmetric=TRUE); list(Z=Z,ev=pmax(e$values,0),u=e$vectors,N=nrow(X)) }
gvec <- function(s,k){ V <- crossprod(s$Z,s$u[,seq_len(k),drop=FALSE]); sweep(V,2,sqrt(colSums(V^2)),"/") }
## --- deflated MP: iterate sigma^2 = (p - sum top lambda)/(p-k)
dmp <- function(ev,n,p,iter=50){ s2 <- 1; k <- 0L; for(it in 1:iter){ e <- s2*(1+sqrt(p/n))^2; k2 <- sum(ev>e); if(k2==k) break; k <- k2; s2 <- max((p-sum(ev[seq_len(k)]))/(p-k),1e-6) }
  list(K=k,edge=s2*(1+sqrt(p/n))^2,sigma2=s2,iters=it) }
dmp_step <- function(ev,n,p,steps=1){ s2 <- 1; k <- 0L; for(it in seq_len(steps)){ k <- sum(ev>s2*(1+sqrt(p/n))^2); if(k<1) break; s2 <- max((p-sum(ev[seq_len(k)]))/(p-k),1e-6) }
  e <- s2*(1+sqrt(p/n))^2; list(K=sum(ev>e),edge=e,sigma2=s2) }
plain <- function(ev,n,p) list(K=sum(ev>(1+sqrt(p/n))^2),edge=(1+sqrt(p/n))^2,sigma2=1)
IPR <- function(v) sum(v^4); PTexp <- 3/p
base <- ev_of(Xf); Kb <- sum(base$ev>max((1+sqrt(p/Nf))^2, shmax(base$Z))); Vb <- gvec(base,Kb); v6 <- if(P==2000) Vb[,6] else { r <- readRDS("results/check/PT2000_full.rds"); w <- r$V[,6]; g <- intersect(names(w),colnames(Xf)); u <- rep(0,p); names(u) <- colnames(Xf); u[g] <- w[g]; u/sqrt(sum(u^2)) }
cat("p",p,"N",Nf,"K(shuffle edge)",Kb,"\n")
detect <- function(V) if(is.null(V)||!ncol(V)) 0 else max(abs(crossprod(v6,V)))
## ---------- 1. deflated MP across sample sizes, with a noise control
NS <- c(520,250,150,100,50); REP <- 20
r1 <- rbindlist(mclapply(seq_len(length(NS)*REP*2),function(z){ q <- ((z-1)%%(length(NS)*REP)); kind <- if(z<=length(NS)*REP) "real" else "noise"; ni <- NS[(q%/%REP)+1]; rp <- (q%%REP)+1
  if(kind=="real"&&ni==Nf&&rp>1) return(NULL)
  Xi <- Xf[sample(Nf,ni),]; if(kind=="noise") Xi[] <- apply(Xi,2,sample)
  for(tr in c("raw","INT")){ Y <- if(tr=="INT") int(Xi) else Xi; s <- ev_of(Y); pl <- plain(s$ev,ni,p); df <- dmp(s$ev,ni,p); d1 <- dmp_step(s$ev,ni,p,1); d2 <- dmp_step(s$ev,ni,p,2); sh <- shmax(s$Z,5)
    Vp <- if(pl$K>0) gvec(s,pl$K); Vd <- if(df$K>0) gvec(s,min(df$K,ni-1)); V1 <- if(d1$K>0) gvec(s,min(d1$K,ni-1)); V2 <- if(d2$K>0) gvec(s,min(d2$K,ni-1))
    out <- data.table(kind=kind,n=ni,rep=rp,transform=tr,K_plain=pl$K,edge_plain=pl$edge,K_shuffle=sum(s$ev>max(pl$edge,sh)),K_deflated=df$K,edge_deflated=df$edge,sigma2=df$sigma2,K_defl1=d1$K,edge_defl1=d1$edge,sigma2_1=d1$sigma2,K_defl2=d2$K,edge_defl2=d2$edge,cos_defl1=detect(V1),cos_defl2=detect(V2),
      cos_plain=detect(Vp),cos_deflated=detect(Vd),ipr_max=if(df$K>0) max(apply(Vd,2,IPR))/PTexp else NA_real_)
    if(tr=="raw") A <- out else A <- rbind(A,out) }; A },mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
o(r1,"1_deflatedMP"); print(r1[,.(reps=.N,K_plain=round(mean(K_plain),1),K_shuffle=round(mean(K_shuffle),1),K_deflated=round(mean(K_deflated),1),edge_pl=round(mean(edge_plain),1),edge_df=round(mean(edge_deflated),1),sigma2=round(mean(sigma2),3),cos_plain=round(mean(cos_plain),3),cos_defl=round(mean(cos_deflated),3),det_plain=mean(cos_plain>=.5),det_defl=mean(cos_deflated>=.5),K_d1=round(mean(K_defl1),1),edge_d1=round(mean(edge_defl1),1),det_d1=mean(cos_defl1>=.5),K_d2=round(mean(K_defl2),1),det_d2=mean(cos_defl2>=.5)),by=.(kind,transform,n)][order(kind,transform,-n)])
cat("\n*** false positives on noise (K>0):\n"); print(r1[kind=="noise",.(any_plain=mean(K_plain>0),any_shuffle=mean(K_shuffle>0),any_deflated=mean(K_deflated>0),max_K_deflated=max(K_deflated),any_d1=mean(K_defl1>0),any_d2=mean(K_defl2>0)),by=.(transform,n)][order(transform,-n)])
## ---------- 2/3. IPR spectrum, null from shuffles, classification, rescue below edge
nullipr <- unlist(mclapply(1:20,function(i){ s <- ev_of(apply(Xf,2,sample)); apply(gvec(s,min(30,s$N-1)),2,IPR) },mc.cores=nc)); qn <- quantile(nullipr,c(.01,.5,.99))
cat("\nnull IPR / (3/p): median",round(qn[2]/PTexp,3)," 1%",round(qn[1]/PTexp,3)," 99%",round(qn[3]/PTexp,3),"\n")
for(tr in c("raw","INT")){ Y <- if(tr=="INT") int(Xf) else Xf; s <- ev_of(Y); edge <- max((1+sqrt(p/Nf))^2, shmax(s$Z)); Kn <- sum(s$ev>edge); M <- 25
  V <- gvec(s,Kn+M); colnames(V) <- paste0("C",seq_len(ncol(V))); ip <- apply(V,2,IPR); S <- s$Z%*%V; cs <- abs(as.numeric(crossprod(v6,V)))
  cls <- ifelse(ip<qn[1],"global",ifelse(ip>qn[3],"localized","noise-like"))
  tb <- data.table(transform=tr,comp=seq_len(Kn+M),above_edge=seq_len(Kn+M)<=Kn,ev=s$ev[seq_len(Kn+M)],ipr_ratio=ip/PTexp,neff=1/ip,class=cls,cos_v6=cs,
    top10=apply(V,2,function(v) paste(rownames(V)[order(-abs(v))[1:10]],collapse=" ")))
  cx <- cox(S,rownames(Y),"adj"); tb <- cbind(tb,cx[,.(HR,p_cox=p)]); tb[,q_all:=p.adjust(p_cox,"BH")]
  sel <- tb$above_edge & tb$class=="localized"; tb[,q_filtered:=NA_real_]; if(any(sel)) tb[sel,q_filtered:=p.adjust(p_cox,"BH")]
  if(tr=="raw") T1 <- tb else T1 <- rbind(T1,tb) }
o(T1,"2_ipr"); for(tr in c("raw","INT")){ cat("\n==",tr,"\n"); t <- T1[transform==tr]
  print(t[above_edge==TRUE][,.(comp,ev=round(ev,1),ipr_ratio=round(ipr_ratio,2),neff=round(neff),class,cos_v6=round(cos_v6,2),HR=round(HR,3),q_all=signif(q_all,2),q_filtered=signif(q_filtered,2))])
  print(t[,.(.N,sig_all=sum(q_all<.05,na.rm=TRUE)),by=.(above_edge,class)])
  cat("laminin-matching comp:\n"); print(t[which.max(cos_v6),.(comp,above_edge,ev=round(ev,1),ipr_ratio=round(ipr_ratio,2),neff=round(neff),class,cos_v6=round(cos_v6,3),HR=round(HR,3),q_all=signif(q_all,2),q_filtered=signif(q_filtered,2),top10)])
  cat("below-edge localized comps:\n"); print(t[above_edge==FALSE&class=="localized",.(comp,ev=round(ev,1),ipr_ratio=round(ipr_ratio,2),neff=round(neff),cos_v6=round(cos_v6,2),HR=round(HR,3),p_cox=signif(p_cox,2),top10)]) }
## ---------- 4. theoretical sparsification of the laminin component
k6 <- T1[transform=="raw"][which.max(cos_v6),comp]; s <- ev_of(Xf); V <- gvec(s,max(k6,1)); v <- V[,k6]
sp <- rbindlist(lapply(c(1,2,2.576,3,3.5),function(th){ i <- which(abs(v)*sqrt(p)>th); if(length(i)<5) return(NULL); w <- v; w[-i] <- 0; w <- w/sqrt(sum(w^2)); sc <- matrix(zs(Xf)%*%w,ncol=1,dimnames=list(rownames(Xf),"M1"))
  c1 <- cox(sc,rownames(Xf),"adj"); c2 <- cox(sc,rownames(Xf),"HPVneg"); data.table(threshold=th,genes=length(i),cor_full=cor(sc[,1],zs(Xf)%*%v),HR_adj=c1$HR,p_adj=c1$p,HR_hpvneg=c2$HR,p_hpvneg=c2$p) }))
o(sp,"4_sparsify"); cat("\n== sparsification of laminin component\n"); print(sp[,lapply(.SD,function(x) if(is.numeric(x)) round(x,4) else x)])
cat("done localized",P,"\n")
