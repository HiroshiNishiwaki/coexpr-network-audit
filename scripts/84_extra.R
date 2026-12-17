# 33 cancers, three extra ideas on top of MP truncation. Same judging rules + 200-permutation null.
#  (1) NNSD power: soft power = first power with Brody <= 0.5, on the truncated signed similarity
#  (2) market mode removed: drop the top eigenvector before truncation
#  (3) consensus over powers: keep modules recurring (Jaccard >= .5) in >= 75% of powers 4-18
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
PW <- c(4:12,14,16,18); dir.create("results/extra",showWarnings=FALSE); set.seed(20261226); NPERM <- 200
ty <- c("HNSC",readLines("data/types.txt"))
jac1 <- function(a,b) if(!length(a)||!length(b)) 0 else length(intersect(a,b))/length(union(a,b))
sets <- function(l,g) lapply(setdiff(sort(unique(l)),0),function(k) g[l==k])
coxq <- function(l,X,pats){ if(!any(l>0)) return(NULL); cx <- cox(ME(X,l)$E,pats,"adj"); if(is.null(cx)||!nrow(cx)) return(NULL)
  cx[,k:=as.integer(sub("M","",module))][,size:=sapply(k,function(j) sum(l==j))][] }
permnull <- function(l,X,pats,B=NPERM){ if(!any(l>0)) return(rep(0,B)); E <- ME(X,l)$E; C <- K[match(pats,K$pat)]
  d <- data.frame(age=C$age,st4=C$st4); if(CT=="HNSC") d$hpv <- C$hpv
  ok <- complete.cases(d)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(sum(C$OS[ok])<10) return(rep(0,B))
  S <- Surv(C$tm[ok],C$OS[ok]); Z <- scale(E[ok,,drop=FALSE]); D <- d[ok,,drop=FALSE]
  sapply(seq_len(B),function(b){ i <- sample(nrow(Z)); p <- sapply(seq_len(ncol(Z)),function(j) tryCatch(summary(coxph(S[i]~.,data=cbind(z=Z[,j],D)))$coef["z",5],error=function(e) NA))
    sum(p.adjust(p,"BH")<.05,na.rm=TRUE) }) }
brody <- function(s){ s <- s[s>0]; f <- function(b){ a <- gamma((b+2)/(b+1))^(b+1); -sum(log((b+1)*a*s^b)-a*s^(b+1)) }; optimize(f,c(0,1))$minimum }
unf <- function(ev){ ev <- sort(ev); n <- length(ev); sp <- smooth.spline(ev,seq_len(n),df=12); d <- diff(predict(sp,ev)$y); d[d>0&is.finite(d)] }
brody_pw <- function(C,pw){ S <- ((1+C)/2)^pw; e <- eigen(S,symmetric=TRUE,only.values=TRUE)$values
  s <- unf(e[e>1e-10]); if(length(s)<50) return(NA_real_); brody(s/mean(s)) }
## consensus modules over powers
consensus <- function(L,g,minj=.5,minfrac=.75){ M <- list()
  for(i in seq_along(L)){ l <- L[[i]]; for(k in setdiff(sort(unique(l)),0)) M[[length(M)+1]] <- list(i=i,genes=g[l==k]) }
  if(!length(M)) return(integer(length(g)))
  rec <- sapply(seq_along(M),function(a){ oth <- setdiff(seq_along(L),M[[a]]$i)
    mean(sapply(oth,function(i){ l <- L[[i]]; ks <- setdiff(sort(unique(l)),0); if(!length(ks)) return(0)
      max(sapply(ks,function(k) jac1(g[l==k],M[[a]]$genes))) >= minj })) })
  cand <- which(rec>=minfrac); if(!length(cand)) return(integer(length(g)))
  ord <- cand[order(-rec[cand],-sapply(cand,function(a) length(M[[a]]$genes)))]; keep <- integer(0)
  for(a in ord) if(!length(keep) || max(sapply(keep,function(b) jac1(M[[a]]$genes,M[[b]]$genes)))<minj) keep <- c(keep,a)
  out <- integer(length(g)); for(j in seq_along(keep)){ gi <- match(M[[keep[j]]]$genes,g); out[gi[out[gi]==0]] <- j }; out }
one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); pats <- rownames(X); CT <<- t
  e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); Kc <- max(sum(e$values>edge),1)
  Craw <- clean(e,"raw")$C; Ctr <- clean(e,"trunc",edge)$C
  ## market mode removed: eigenvectors 2..K only
  if(Kc>=2){ V <- e$vectors[,2:Kc,drop=FALSE]; lv <- e$values[2:Kc]; Cm <- V%*%(lv*t(V))
    d <- sqrt(pmax(diag(Cm),1e-12)); Cm <- Cm/tcrossprod(d); diag(Cm) <- 1; Cm <- pmin(pmax(Cm,-1),1) } else Cm <- Ctr
  pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
  br <- data.table(type=t,power=PW,brody_trunc=sapply(PW,function(pw) brody_pw(Ctr,pw)),brody_raw=sapply(PW,function(pw) brody_pw(Craw,pw)))
  pn_sel <- { ok <- br[!is.na(brody_trunc)&brody_trunc<=.5,power]; if(length(ok)) min(ok) else max(PW) }
  Ltr <- lapply(PW,function(pw) fromcor(Ctr,X,pw)$l); names(Ltr) <- as.character(PW)
  Lm  <- lapply(PW,function(pw) fromcor(Cm ,X,pw)$l); names(Lm)  <- as.character(PW)
  lcon <- consensus(Ltr,g)
  sw <- rbindlist(lapply(c("trunc","market"),function(m){ LL <- if(m=="trunc") Ltr else Lm
    rbindlist(lapply(seq_along(PW),function(i){ l <- LL[[i]]; cx <- coxq(l,X,pats)
      data.table(type=t,N=N,method=m,power=PW[i],modules=nm(l),n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),minq=if(is.null(cx)) NA_real_ else min(cx$q)) })) }))
  lab <- list(raw=fromcor(Craw,X,pa)$l, trunc_auto=Ltr[[as.character(pa)]], trunc_nnsd=Ltr[[as.character(pn_sel)]],
              market=Lm[[as.character(pa)]], consensus=lcon)
  fine <- as.integer(blockwiseModules(X,power=pa,networkType="signed",TOMType="signed",corType="pearson",maxBlockSize=p+1,deepSplit=4,minModuleSize=10,mergeCutHeight=.05,minKMEtoStay=.3,numericLabels=TRUE,nThreads=1,verbose=0,saveTOMs=FALSE)$colors)
  CX <- lapply(lab,function(.l) coxq(.l,X,pats)); cxf <- coxq(fine,X,pats); Sf <- sets(fine,g)
  qf <- if(is.null(cxf)) numeric(0) else cxf$q[match(setdiff(sort(unique(fine)),0),cxf$k)]
  bestfine <- function(gg){ if(!length(Sf)) return(c(0,1)); j <- which.max(sapply(Sf,jac1,b=gg)); c(max(sapply(Sf,jac1,b=gg)), if(length(qf)>=j) qf[j] else 1) }
  qmatch <- function(gg,m){ if(is.null(CX[[m]])) return(1); l <- lab[[m]]; ov <- sapply(CX[[m]]$k,function(k) jac1(g[l==k],gg))
    gr <- jac1(g[l==0],gg); if(gr>=max(c(0,ov))) 1 else CX[[m]]$q[which.max(ov)] }
  cmp <- rbindlist(lapply(setdiff(names(lab),"raw"),function(m){ out <- list()
    if(!is.null(CX[[m]])) out$res <- rbindlist(lapply(which(CX[[m]]$q<.05),function(i){ k <- CX[[m]]$k[i]; gg <- g[lab[[m]]==k]; bf <- bestfine(gg); qr <- qmatch(gg,"raw")
      data.table(type=t,N=N,method=m,dir="rescue",module=CX[[m]]$module[i],size=length(gg),HR=CX[[m]]$HR[i],q=CX[[m]]$q[i],q_rawmatch=qr,jac_fine=bf[1],q_fine=bf[2],
        A=qr>=.05, B=qr>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    if(!is.null(CX$raw)) out$loss <- rbindlist(lapply(which(CX$raw$q<.05),function(i){ k <- CX$raw$k[i]; gg <- g[lab$raw==k]; bf <- bestfine(gg); bm <- qmatch(gg,m)
      data.table(type=t,N=N,method=m,dir="loss",module=CX$raw$module[i],size=length(gg),HR=CX$raw$HR[i],q=CX$raw$q[i],q_rawmatch=bm,jac_fine=bf[1],q_fine=bf[2],
        A=bm>=.05, B=bm>=.05 && bf[1]>=.2 && bf[2]<.05) }))
    rbindlist(out,fill=TRUE) }),fill=TRUE)
  pn <- rbindlist(lapply(names(lab),function(m) data.table(type=t,method=m,perm=seq_len(NPERM),n_sig=permnull(lab[[m]],X,pats))))
  obs <- data.table(type=t,N=N,method=names(lab),modules=sapply(lab,nm),n_sig=sapply(names(lab),function(m) if(is.null(CX[[m]])) 0L else sum(CX[[m]]$q<.05)),
    power=c(pa,pa,pn_sel,pa,NA_integer_))
  geo <- data.table(type=t,N=N,edge=edge,K=Kc,auto_power=pa,nnsd_power=pn_sel,con_modules=nm(lcon),con_assigned=mean(lcon>0))
  list(sw=sw,cmp=cmp,pn=pn,obs=obs,geo=geo,br=br) }
R <- mclapply(ty,function(t) tryCatch(one(t),error=function(e) list(sw=data.table(type=t,method="ERR",err=conditionMessage(e)))),mc.cores=6,mc.preschedule=FALSE)
for(x in c("sw","cmp","pn","obs","geo","br")) fwrite(rbindlist(lapply(R,`[[`,x),fill=TRUE),sprintf("results/extra/%s.csv",x))
sw <- rbindlist(lapply(R,`[[`,"sw"),fill=TRUE); print(sw[method=="ERR"])
geo <- rbindlist(lapply(R,`[[`,"geo"),fill=TRUE); obs <- rbindlist(lapply(R,`[[`,"obs"),fill=TRUE)
cat("\n== chosen powers and consensus size\n"); print(geo[order(N)],nrows=40)
cat("\n== significant modules per arm (per cancer)\n"); print(dcast(obs,type+N~method,value.var="n_sig")[order(N)],nrows=40)
print(obs[,.(cancers=.N,with_hit=sum(n_sig>0),total=sum(n_sig),modules=round(mean(modules),1)),by=method])
cat("\n== market mode: power robustness (of",length(PW),"powers)\n")
rb <- sw[method!="ERR",.(hits=sum(n_prog>0),mod_med=as.numeric(median(modules))),by=.(type,method)]
print(dcast(rb,type~method,value.var="hits")); print(rb[,.(cancers=.N,mean_hits=round(mean(hits),2),all=sum(hits==length(PW)),none=sum(hits==0)),by=method])
cmp <- rbindlist(lapply(R,`[[`,"cmp"),fill=TRUE); cat("\n== rescue / loss vs raw WGCNA at its auto power (PRIMARY = B)\n")
if(nrow(cmp)){ print(cmp[,.(modules=.N,A=sum(A),B=sum(B)),by=.(method,dir)])
  print(cmp[dir=="rescue"&B==TRUE][order(q)][,.(type,method,module,size,HR=round(HR,3),q=signif(q,2),jac_fine=round(jac_fine,2))]) }
pn <- rbindlist(lapply(R,`[[`,"pn"),fill=TRUE); cat("\n== permutation null (",NPERM,"per cancer )\n")
print(merge(pn[,.(perm_mean=round(mean(n_sig),3),fpr=round(mean(n_sig>0),3)),by=method],obs[,.(obs_mean=round(mean(n_sig),2)),by=method],by="method"))
br <- rbindlist(lapply(R,`[[`,"br"),fill=TRUE); cat("\n== Brody vs power (median over cancers)\n")
print(br[,.(brody_trunc=round(median(brody_trunc,na.rm=TRUE),3),brody_raw=round(median(brody_raw,na.rm=TRUE),3)),by=power])
cat("done extra\n")
