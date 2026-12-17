# Porter-Thomas gene selection vs top-|v| ; arg P = 2000 or 5000
setwd("."); s12 <- readLines("scripts/12_comp.R"); Sys.setenv(CT="HNSC"); eval(parse(text=s12[1:grep("^D\\$STAR_2000",s12)]))
P <- as.integer(Sys.getenv("PGENES")); X <- D[[paste0("STAR_",P)]]; PT <- rownames(X); N <- nrow(X); p <- ncol(X)
LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); gi <- match(LAM,colnames(X)); o <- function(x,n) fwrite(x,sprintf("results/check/PT%d_%s.csv",P,n))
sel_pt <- function(v,fdr=.05){ q <- p.adjust(2*pnorm(-abs(v)*sqrt(length(v))),"BH"); which(q<fdr) }
ipr <- function(v) sum(v^4)
base <- comp(X,nc); Kc <- base$K; V <- base$V; Z <- zs(X); cat("K",Kc,"edge",max(base$mp,base$sh),"\n")
## null check: distribution of sqrt(p)*v on shuffled data
nl <- unlist(mclapply(1:20,function(i){ s <- svdv(apply(X,2,sample)); as.numeric(vec(s,min(20,s$N-1)))*sqrt(p) },mc.cores=nc))
emp <- quantile(abs(nl),c(.95,.99,.999)); cat("shuffled sqrt(p)*v: sd",round(sd(nl),3),"kurtosis",round(mean(nl^4)/mean(nl^2)^2,2),"\n"); print(round(rbind(empirical=emp,normal=qnorm(c(.975,.995,.9995))),3))
nsel <- mean(sapply(split(nl,rep(1:(length(nl)/p),each=p)),function(v) length(sel_pt(v/sqrt(p))))); cat("genes selected per shuffled component (FDR5%):",round(nsel,2),"\n")
cat("empirical-threshold selection on real comps vs normal-theory:\n")
SEL <- lapply(1:Kc,function(k) sel_pt(V[,k])); SELe <- lapply(1:Kc,function(k) which(abs(V[,k])*sqrt(p)>emp[2]))
tab <- data.table(comp=paste0("C",1:Kc),ev=base$ev[1:Kc],n_PT=sapply(SEL,length),n_emp99=sapply(SELe,length),ipr=sapply(1:Kc,function(k) ipr(V[,k])),neff=sapply(1:Kc,function(k) 1/ipr(V[,k])),n_lam=sapply(SEL,function(s) sum(gi%in%s)))
scorePT <- sapply(1:Kc,function(k){ s <- SEL[[k]]; if(length(s)<3) return(rep(NA_real_,N)); as.numeric(Z[,s,drop=FALSE]%*%(V[s,k]/sqrt(sum(V[s,k]^2)))) }); colnames(scorePT) <- paste0("C",1:Kc)
tab[,cor_full:=sapply(1:Kc,function(k) if(all(is.na(scorePT[,k]))) NA_real_ else cor(scorePT[,k],base$S[,k]))]
keep <- apply(scorePT,2,function(x) !all(is.na(x))&&sd(x)>0); cat("components with >=3 PT genes:",sum(keep),"of",Kc,"\n"); scoreK <- scorePT[,keep,drop=FALSE]
## stability: |cos| of loadings, Jaccard of selected sets
st <- mclapply(1:50,function(b){ i <- sample(N,floor(.8*N)); s <- svdv(X[i,]); k2 <- max(1,sum(s$ev>(1+sqrt(p/s$N))^2)); W <- vec(s,k2); M <- abs(crossprod(V,W)); j <- apply(M,1,which.max)
  data.table(b=b,comp=1:Kc,cos=M[cbind(1:Kc,j)],jac=sapply(1:Kc,function(k){ a <- SEL[[k]]; bb <- sel_pt(W[,j[k]]); if(!length(a)&&!length(bb)) return(NA_real_); length(intersect(a,bb))/length(union(a,bb)) })) },mc.cores=nc)
st <- rbindlist(st); sm <- st[,.(cos80=mean(cos),jac80=mean(jac,na.rm=TRUE)),by=comp]; tab <- cbind(tab,sm[,-"comp"])
cx1 <- cbind(method="top_all_genes",cox(base$S,PT,"adj")); cx2 <- cbind(method="PT_selected",cox(scoreK,PT,"adj")); cx3 <- cbind(method="PT_selected",cox(scoreK,PT,"HPVneg")); cx4 <- cbind(method="top_all_genes",cox(base$S,PT,"HPVneg"))
cx <- rbindlist(list(cx1,cx2,cx3,cx4)); o(cx,"cox"); tab[,top15:=sapply(1:Kc,function(k) paste(rownames(V)[order(-abs(V[,k]))[1:15]],collapse=" "))]
tab[,sel_genes:=sapply(SEL,function(s) paste(head(rownames(V)[s][order(-abs(V[s,1]))],0),collapse=""))]; o(tab,"components")
print(tab[,.(comp,ev=round(ev,1),n_PT,n_emp99,neff=round(neff),n_lam,cor_full=round(cor_full,3),cos80=round(cos80,3),jac80=round(jac80,3))])
cat("\n== laminin\n"); lk <- tab[n_lam>=3,comp]; if(!length(lk)) lk <- tab[n_lam>=2,comp]; print(tab[comp%in%lk,.(comp,n_PT,n_lam,neff=round(neff),cos80=round(cos80,3),jac80=round(jac80,3),top15)])
print(cx[module%in%lk,.(method,set,module,n,events,HR=round(HR,3),lo=round(lo,3),hi=round(hi,3),p=signif(p,2),q=signif(q,2))])
cat("\n== survival summary\n"); print(cx[,.(tested=.N,sig=sum(q<.05),which=paste(module[q<.05],collapse=" ")),by=.(method,set)])
cat("mean cos80",round(mean(tab$cos80),3)," n cos>=0.9",sum(tab$cos80>=.9)," mean jac80",round(mean(tab$jac80,na.rm=TRUE),3),"\n")
saveRDS(list(SEL=SEL,V=V,tab=tab,emp=emp),sprintf("results/check/PT%d_full.rds",P)); cat("done PT",P,"\n")
