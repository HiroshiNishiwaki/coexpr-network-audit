# Check 2: does RMT laminin component add information over simple scores?
setwd("."); s12 <- readLines("scripts/12_comp.R"); Sys.setenv(CT="HNSC")
eval(parse(text=sub("pick\\(M,5000\\); rm\\(M\\)","pick(M,5000); M0 <- M",s12[1:grep("^D\\$STAR_2000",s12)])))
X <- D$STAR_2000; PT <- rownames(X); N <- nrow(X); LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3")
PEMT <- c("SERPINE1","TGFBI","MMP10","LAMC2","P4HA2","PDPN","ITGA5","LAMA3","CDH13","TNC","MMP2","EMP3","INHBA","LAMB3")
HALL <- scan("data/genesets/hallmark_emt.gmt",what="",quiet=TRUE)[-(1:2)]
E0 <- M0[rowMeans(M0)>1,]; cat("background genes",nrow(E0),"\n")
zmean <- function(gs){ g <- intersect(gs,rownames(E0)); cat(length(g),"of",length(gs),"\n"); colMeans(t(scale(t(E0[g,,drop=FALSE])))) }
base <- comp(X,nc); C6 <- base$S[,6]; stopifnot(cor(C6,base$S[,6])==1)
S <- data.frame(C6=C6[PT], LAMC2=zmean("LAMC2")[PT], lam4=zmean(LAM)[PT], pEMT14=zmean(PEMT)[PT], hallEMT=zmean(HALL)[PT])
fwrite(data.table(pat=PT,S),"results/check/B_scores.csv"); print(round(cor(S),3)); fwrite(as.data.table(round(cor(S),4),keep.rownames=TRUE),"results/check/B_cor.csv")
C <- K[match(PT,K$pat)]; cmp <- setdiff(names(S),"C6")
lr <- list()
for(set in c("adj","HPVneg")){ d <- data.frame(age=C$age,st4=C$st4,hpv=C$hpv); ok <- complete.cases(d)&!is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(set=="HPVneg"){ ok <- ok&C$hpv%in%0; d$hpv <- NULL }
  Y <- Surv(C$tm[ok],C$OS[ok]); z <- as.data.frame(scale(S[ok,]))
  f0 <- coxph(Y~.,data=cbind(z[,0,drop=FALSE],d[ok,,drop=FALSE]))
  for(m in cmp){ A <- coxph(Y~.,data=cbind(d[ok,,drop=FALSE],z[m])); B <- coxph(Y~.,data=cbind(d[ok,,drop=FALSE],z[c(m,"C6")])); a <- anova(A,B); pv <- function(x) x[[ncol(x)]][2]
    A2 <- coxph(Y~.,data=cbind(d[ok,,drop=FALSE],z["C6"])); b <- anova(A2,B)
    lr[[length(lr)+1]] <- data.table(set=set,comparator=m,n=sum(ok),events=sum(C$OS[ok]),
      HR_cmp_alone=exp(coef(A)[m]),p_cmp_alone=summary(A)$coef[m,5],HR_C6_alone=exp(coef(A2)["C6"]),p_C6_alone=summary(A2)$coef["C6",5],
      HR_C6_adj=exp(coef(B)["C6"]),p_C6_adj=summary(B)$coef["C6",5],HR_cmp_adj=exp(coef(B)[m]),p_cmp_adj=summary(B)$coef[m,5],
      LR_addC6=a$Chisq[2],p_addC6=pv(a),LR_addCmp=b$Chisq[2],p_addCmp=pv(b)) } }
lr <- rbindlist(lr); fwrite(lr,"results/check/B_lrtest.csv"); print(lr[,.(set,comparator,n,events,HR_cmp_alone=round(HR_cmp_alone,3),p_cmp_alone=signif(p_cmp_alone,2),HR_C6_alone=round(HR_C6_alone,3),HR_C6_adj=round(HR_C6_adj,3),p_C6_adj=signif(p_C6_adj,2),HR_cmp_adj=round(HR_cmp_adj,3),p_cmp_adj=signif(p_cmp_adj,2),p_addC6=signif(p_addC6,3),p_addCmp=signif(p_addCmp,3))])
## C-index, component rebuilt inside training folds; component picked by laminin loading only (no outcome)
d <- data.frame(age=C$age,st4=C$st4,hpv=C$hpv); ok <- complete.cases(d)&!is.na(C$OS)&!is.na(C$tm)&C$tm>0
set.seed(20261219); FO <- do.call(c,lapply(1:20,function(r) split(sample(N),rep(1:5,length.out=N))))
cv <- rbindlist(mclapply(seq_along(FO),function(q) tryCatch({ te <- FO[[q]]; tr <- setdiff(1:N,te); a <- tr[ok[tr]]; b <- te[ok[te]]; if(sum(C$OS[b])<2) return(NULL)
  r <- comp(X[tr,],1); gi <- match(LAM,colnames(X)); k <- which.max(colMeans(cor(X[tr,gi],r$S)^2)); v <- r$V[,k]
  mu <- colMeans(X[tr,]); sv <- pmax(apply(X[tr,],2,sd),1e-8); sc <- function(i) as.numeric(sweep(sweep(X[i,],2,mu),2,sv,"/")%*%v)
  zz <- function(gs,i){ g <- intersect(gs,rownames(E0)); m <- rowMeans(E0[g,colnames(E0)%in%PT[a],drop=FALSE]); s <- pmax(apply(E0[g,PT[a],drop=FALSE],1,sd),1e-8); colMeans((E0[g,PT[i],drop=FALSE]-m)/s) }
  mk <- function(i) data.frame(C6=sc(i),LAMC2=zz("LAMC2",i),lam4=zz(LAM,i),pEMT14=zz(PEMT,i),hallEMT=zz(HALL,i))
  Ztr <- mk(a); Zte <- mk(b); ce <- scale(Ztr); Zte <- scale(Zte,attr(ce,"scaled:center"),pmax(attr(ce,"scaled:scale"),1e-8)); Ztr <- as.data.frame(ce); Zte <- as.data.frame(Zte)
  Y <- Surv(C$tm[a],C$OS[a]); ci <- function(f,nw) concordance(Surv(C$tm[b],C$OS[b])~as.numeric(predict(f,newdata=nw)),reverse=TRUE)$concordance
  mods <- c(list(clinical=character(0),C6="C6"),setNames(lapply(cmp,identity),cmp),setNames(lapply(cmp,function(m) c(m,"C6")),paste0(cmp,"+C6")))
  rbindlist(lapply(names(mods),function(nm){ v2 <- mods[[nm]]; f <- coxph(Y~.,data=cbind(d[a,,drop=FALSE],Ztr[v2])); data.table(fold=q,model=nm,cindex=ci(f,cbind(d[b,,drop=FALSE],Zte[v2]))) })) },
  error=function(e) data.table(fold=q,model="ERR",err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
fwrite(cv,"results/check/B_cindex.csv"); print(cv[,.N,by=model][model=="ERR"]); w <- dcast(cv[model!="ERR"],fold~model,value.var="cindex")
print(cv[model!="ERR",.(cindex=round(mean(cindex),4),sd=round(sd(cindex),3),folds=.N),by=model][order(-cindex)])
for(m in cmp) cat(sprintf("%s: +C6 - alone = %+.4f (folds better %d/%d, p=%.3g)\n",m,mean(w[[paste0(m,"+C6")]]-w[[m]]),sum(w[[paste0(m,"+C6")]]>w[[m]]),nrow(w),wilcox.test(w[[paste0(m,"+C6")]],w[[m]],paired=TRUE)$p.value))
cat("done B\n")
