# Rules: 判定基準_MP_RIE_合体_計算前.md
src <- readLines("./scripts/136_multiverse51.R")
eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
dir.create("results/denoise/rds",recursive=TRUE,showWarnings=FALSE)
FAM <- list(HNSC=c("GSE117973","GSE41613","GSE65858","HNSC"),BRCA=c("GSE20685","GSE21653","BRCA"),
  LUNG=c("GSE30219","GSE68465","LUAD","LUSC"),CRC=c("GSE39582","GSE87211","COAD","READ"))
G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L),sorted=FALSE); setorder(G,type,mch,dp)
pwr <- function(C){ e <- pickSoftThreshold.fromSimilarity((1+C)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)$powerEstimate; if(is.na(e)) 18L else as.integer(e) }
stab <- function(C,X,z,p0){ p <- ncol(X); gn <- colnames(X); cnt <- integer(p); K <- matrix(NA_real_,p,nrow(G)); base <- NULL; ns <- 0L; memo <- list()
  for(i in seq_len(nrow(G))){ g <- G[i]; P <- max(1L,p0+g$dp); key <- paste(g$type,P)
    l <- tryCatch({ if(is.null(memo[[key]])) memo[[key]] <- cutx(C,P,g$type); mmerge(memo[[key]],X,g$mch) },error=function(e) integer(p))
    dt <- dtest(z,l,X); if(is.null(dt)||!nrow(dt)) next
    dt[,q:=p.adjust(p,"BH")]; sig <- dt[!is.na(q)&q<.05,k]
    km <- function(idx) abs(as.numeric(cor(X[,idx,drop=FALSE],svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1])))
    if(g$type=="signed"&&g$mch==.45&&g$dp==0L){ ix <- which(l==dt$k[which.min(dt$p)]); base <- data.table(gene=gn[ix],kme=km(ix))[order(-kme)] }
    ix <- which(l %in% sig); if(!length(ix)) next
    ns <- ns+1L; cnt[ix] <- cnt[ix]+1L; K[ix,i] <- km(ix) }
  med <- apply(K,1,function(v) if(all(is.na(v))) 0 else median(v,na.rm=TRUE))
  list(gn=gn,p0=p0,nsig=ns,base=base,stab=data.table(gene=gn,cnt=cnt,score=cnt/nrow(G)*med)) }
samef <- function(l,a,b) outer(l[a],l[b],function(x,y) x==y & x!=0)
splitu <- function(l,s){ o <- integer(length(l)); n <- 0L
  for(k in setdiff(unique(l),0)) for(v in unique(s[l==k])){ n <- n+1L; o[l==k & s==v] <- n }; o }
one <- function(cn){ set.seed(20261216); z <- getco(cn); X <- z$X; N <- nrow(X); p <- ncol(X); if(z$src=="TCGA") assign("CT",cn,envir=e13)
  Z <- zs5(X); ev <- eigen(crossprod(Z)/N,symmetric=TRUE); ev$values <- pmax(ev$values,0); edge <- max((1+sqrt(p/N))^2,shmax5(Z,5))
  F <- list(); B <- NULL; S <- list()
  for(a in c("raw","trunc","rie")){ C <- clean5(ev,a,edge,p,N)$C; dimnames(C) <- NULL; stopifnot(all(is.finite(C)))
    cs <- cutx(C,12L,"signed"); cu <- cutx(C,6L,"unsigned")
    for(mc in c(.25,.45)){ ls <- mmerge(cs,X,mc); lu <- mmerge(cu,X,mc)
      F[[length(F)+1L]] <- data.table(cohort=cn,arm=a,mch=mc,J=unname(jnet(ls,lu)["wt"]),ms=length(setdiff(unique(ls),0)),mu=length(setdiff(unique(lu),0)),grey_s=mean(ls==0),grey_u=mean(lu==0),K=sum(ev$values>edge))
      if(a=="raw"){ u <- ev$vectors[,1]; po <- which(u>0); ne <- which(u<0); po <- head(po[order(-abs(u[po]))],200); ne <- head(ne[order(-abs(u[ne]))],200)
        mo <- mm <- so <- NA_real_
        if(min(length(po),length(ne))>=30){ f <- function(x,y){ s <- samef(ls,x,y); w <- samef(lu,x,y); if(identical(x,y)){ t <- upper.tri(s); s <- s[t]; w <- w[t] }; c(mean(!s&w),mean(s&!w)) }
          q <- f(po,ne); mo <- q[1]; so <- q[2]; mm <- mean(c(f(po,po)[1],f(ne,ne)[1])) }
        sg <- integer(p); for(k in setdiff(unique(lu),0)){ ix <- which(lu==k); sg[ix] <- ifelse(cor(X[,ix,drop=FALSE],svd(scale(X[,ix,drop=FALSE]),nu=1,nv=0)$u[,1])>0,1L,2L) }
        rnd <- mean(replicate(20,{ s2 <- sg; for(k in setdiff(unique(lu),0)){ ix <- which(lu==k); s2[ix] <- sample(sg[ix]) }; unname(jnet(ls,splitu(lu,s2))["wt"]) }))
        mn <- sapply(setdiff(unique(lu),0),function(k) min(mean(sg[lu==k]==1),mean(sg[lu==k]==2)))
        B <- rbind(B,data.table(cohort=cn,mch=mc,merge_opp=mo,split_opp=so,merge_same=mm,J=unname(jnet(ls,lu)["wt"]),J_split=unname(jnet(ls,splitu(lu,sg))["wt"]),J_rand=rnd,mixed_mod=if(length(mn)) mean(mn>=.1) else NA_real_)) } }
    if(cn %in% unlist(FAM)) S[[a]] <- stab(C,X,z,pwr(C)) }
  if(length(S)) saveRDS(S,sprintf("results/denoise/rds/%s.rds",cn)); list(F=rbindlist(F),B=B) }
CO <- c(TY,GEOC,NCC); if(nzchar(Sys.getenv("CO_ONLY"))) CO <- strsplit(Sys.getenv("CO_ONLY"),",")[[1]]
R <- mclapply(CO,function(cc) tryCatch(one(cc),error=function(e) paste(cc,conditionMessage(e))),mc.cores=12,mc.preschedule=FALSE)
bad <- !sapply(R,is.list); cat("failed:",sum(bad),"\n"); if(any(bad)) print(R[bad]); R <- R[!bad]
F <- rbindlist(lapply(R,`[[`,"F")); B <- rbindlist(lapply(R,`[[`,"B")); fwrite(F,"results/denoise/faq51.csv"); fwrite(B,"results/denoise/merge51.csv")
w <- function(a,b){ k <- is.finite(a)&is.finite(b); a<-a[k]; b<-b[k]; sprintf("n=%d mean %.3f vs %.3f  median %.3f vs %.3f  W/T/L %d/%d/%d  p=%.3g",length(a),mean(a),mean(b),median(a),median(b),sum(a>b),sum(a==b),sum(a<b),suppressWarnings(wilcox.test(a,b,paired=TRUE)$p.value)) }
cat("\n== A secondary: J_faq ==\n"); m <- F[,.(J=if(all(is.na(J))) NA_real_ else median(J,na.rm=TRUE),ms=mean(ms),mu=mean(mu),gs=mean(grey_s),gu=mean(grey_u)),by=.(cohort,arm)]
print(m[,.(n=sum(is.finite(J)),J=median(J,na.rm=TRUE),ms=median(ms),mu=median(mu),grey_s=median(gs),grey_u=median(gu),le1=sum(ms<=1|mu<=1)),by=arm])
D <- dcast(m,cohort~arm,value.var="J"); k <- merge(D,fread("results/estimators/real51.csv")[est=="pearson",.(cohort,J_faq)],by="cohort"); cat("control max|J_faq diff|",max(abs(k$raw-k$J_faq),na.rm=TRUE),"\n")
cat("trunc vs raw:",w(D$trunc,D$raw),"\nrie vs raw:",w(D$rie,D$raw),"\n")
cat("\n== B ==\n"); b <- B[,lapply(.SD,mean,na.rm=TRUE),by=cohort,.SDcols=setdiff(names(B),c("cohort","mch"))]; b <- merge(b,fread("results/u1/u1_51.csv")[,.(cohort,w,lam1)],by="cohort")
print(summary(b[,-1])); cat("two-pole cohorts:",sum(is.finite(b$merge_opp)),"\nmerge_opp vs merge_same:",w(b$merge_opp,b$merge_same),"\nB2 split vs J:",w(b$J_split,b$J),"\nB2 split vs rand:",w(b$J_split,b$J_rand),"\n")
for(v in c("merge_opp","mixed_mod")) print(cor.test(b[[v]],b$J,method="spearman",exact=FALSE)[c("estimate","p.value")])
print(cor.test(b$J_split-b$J,b$w,method="spearman",exact=FALSE)[c("estimate","p.value")]); print(b[,.(n=.N,J=median(J,na.rm=TRUE),split=median(J_split,na.rm=TRUE),rand=median(J_rand,na.rm=TRUE),merge=median(merge_opp,na.rm=TRUE)),by=.(bipolar=w<.5)])
if(!nzchar(Sys.getenv("CO_ONLY"))){ cat("\n== A primary ==\n"); Q <- lapply(setNames(unlist(FAM),unlist(FAM)),function(cc) readRDS(sprintf("results/denoise/rds/%s.rds",cc)))
 for(cc in names(Q)) cat(cc,"p0",sapply(Q[[cc]],`[[`,"p0"),"nsig",sapply(Q[[cc]],`[[`,"nsig"),"\n")
 top <- function(S,keep) head(S$stab[gene%in%keep&score>0][order(-score)]$gene,20); sg <- function(S,keep,n) if(is.null(S$base)) character(0) else head(S$base[gene%in%keep][order(-kme)]$gene,n)
 O <- rbindlist(lapply(names(FAM),function(f) rbindlist(lapply(FAM[[f]],function(a) rbindlist(lapply(setdiff(FAM[[f]],a),function(bb){ keep <- intersect(Q[[a]]$raw$gn,Q[[bb]]$raw$gn); ref <- sg(Q[[bb]]$raw,keep,50); if(!length(ref)) return(NULL)
  h <- function(g) length(intersect(g,ref)); data.table(fam=f,a=a,b=bb,single=h(sg(Q[[a]]$raw,keep,20)),cont_raw=h(top(Q[[a]]$raw,keep)),cont_trunc=h(top(Q[[a]]$trunc,keep)),cont_rie=h(top(Q[[a]]$rie,keep))) }))))))
 fwrite(O,"results/denoise/overlap.csv"); o <- merge(O,fread("results/multiverse51/stability_overlap.csv")[,.(a,b,s0=single,c0=cont)],by=c("a","b")); cat("control mismatches: single",sum(o$single!=o$s0),"cont",sum(o$cont_raw!=o$c0),"rows",nrow(o),"\n")
 print(O[,lapply(.SD,mean),by=fam,.SDcols=4:7]); d <- O[,lapply(.SD,mean),by=a,.SDcols=4:7]
 for(t in list(O,d)){ cat("cont_raw vs single:",w(t$cont_raw,t$single),"\nPRIMARY trunc vs cont_raw:",w(t$cont_trunc,t$cont_raw),"\nrie vs cont_raw:",w(t$cont_rie,t$cont_raw),"\n trunc vs single:",w(t$cont_trunc,t$single),"\n-- donor level --\n") } }
cat("done\n")
