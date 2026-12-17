# Rules: 判定基準_単一細胞_合体_計算前.md
src <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
s <- readLines("scripts/151_denoise_merge.R"); a <- grep("^samef <- ",s); b <- grep("^one <- ",s); eval(parse(text=s[a:(b-1)]))
U <- readRDS("results/sc/rds_metacell_X.rds")
one <- function(u){ set.seed(20261216); X <- u$X; p <- ncol(X); C <- cor(X); dimnames(C) <- NULL; v <- eigen(C,symmetric=TRUE)$vectors[,1]
  cs <- cutx(C,12L,"signed"); cu <- cutx(C,6L,"unsigned")
  po <- which(v>0); ne <- which(v<0); po <- head(po[order(-abs(v[po]))],200); ne <- head(ne[order(-abs(v[ne]))],200)
  rbindlist(lapply(c(.25,.45),function(mc){ ls <- mmerge(cs,X,mc); lu <- mmerge(cu,X,mc); mo <- mm <- NA_real_
    if(min(length(po),length(ne))>=30){ f <- function(x,y){ s <- samef(ls,x,y); w <- samef(lu,x,y); if(identical(x,y)){ t <- upper.tri(s); s <- s[t]; w <- w[t] }; mean(!s&w) }; mo <- f(po,ne); mm <- mean(c(f(po,po),f(ne,ne))) }
    sg <- integer(p); ks <- setdiff(unique(lu),0)
    for(k in ks){ ix <- which(lu==k); sg[ix] <- ifelse(cor(X[,ix,drop=FALSE],svd(scale(X[,ix,drop=FALSE]),nu=1,nv=0)$u[,1])>0,1L,2L) }
    rnd <- mean(replicate(20,{ s2 <- sg; for(k in ks){ ix <- which(lu==k); s2[ix] <- sg[ix][sample.int(length(ix))] }; unname(jnet(ls,splitu(lu,s2))["wt"]) }))
    data.table(ds=u$ds,ct=u$ct,k=u$k,mch=mc,merge_opp=mo,merge_same=mm,J=unname(jnet(ls,lu)["wt"]),J_split=unname(jnet(ls,splitu(lu,sg))["wt"]),J_rand=rnd) })) }
R <- mclapply(U,function(u) tryCatch(one(u),error=function(e) paste(u$ds,u$ct,u$k,conditionMessage(e))),mc.cores=12,mc.preschedule=FALSE)
bad <- !sapply(R,is.data.frame); cat("failed",sum(bad),"\n"); if(any(bad)) print(R[bad]); R <- rbindlist(R[!bad]); fwrite(R,"results/sc/sc_merge.csv")
O <- fread("results/sc/sc_fair.csv"); k <- merge(R,unique(O[mode=="faq",.(ds,ct,k,mch,J0=J)]),by=c("ds","ct","k","mch")); cat("control max diff",max(abs(k$J-k$J0),na.rm=TRUE),"rows",nrow(k),"\n")
b <- R[,lapply(.SD,mean,na.rm=TRUE),by=.(ds,ct,k),.SDcols=5:9]; b <- b[is.finite(J)]
print(b[,.(n=.N,J=median(J),split=median(J_split),rand=median(J_rand),opp=median(merge_opp,na.rm=TRUE),same=median(merge_same,na.rm=TRUE),p_split=wilcox.test(J_split,J,paired=TRUE,exact=FALSE)$p.value,p_rand=wilcox.test(J_split,J_rand,paired=TRUE,exact=FALSE)$p.value,up=sum(J_split>J)),by=k])
print(b[k==25],digits=3); print(b[k==25,.(d=mean(J_split-J),d_rand=mean(J_split-J_rand)),by=ds])
print(unique(O[,.(ds,ct,k,mode,mch,ps,pu,J)])[,.(ps=median(ps),pu=median(pu),J=median(J,na.rm=TRUE)),by=.(mode,k)][order(mode,k)]); cat("done\n")
