# nested CV (OS), all five methods on identical folds; covariates age + stage IV (+HPV)
setwd("."); s2 <- readLines("scripts/12_comp.R"); eval(parse(text=s2[1:(grep("^sets?.*<- if|^CT <-",s2)[1])]))
C <- K[match(pat0,K$pat)]; cv <- data.frame(age=C$age); if(mean(!is.na(C$st4))>=.5&&length(unique(na.omit(C$st4)))>1) cv$st4 <- C$st4; if(CT=="HNSC") cv$hpv <- C$hpv
X <- Xmad; n <- nrow(X); ok <- complete.cases(cv)&!is.na(C$tm)&!is.na(C$OS)&C$tm>0; if(sum(C$OS[ok])<20){ cat("too few events\n"); quit() }
set.seed(20261217); F <- do.call(c,lapply(1:5,function(r) split(sample(n),rep(1:5,length.out=n))))
o <- mclapply(seq_along(F),function(q) tryCatch({ te <- F[[q]]; tr <- setdiff(1:n,te); if(sum(C$OS[te][ok[te]])<2) return(NULL)
 mu <- colMeans(X[tr,]); sdv <- pmax(apply(X[tr,],2,sd),1e-8); z <- function(i) sweep(sweep(X[i,],2,mu),2,sdv,"/")
 W <- lapply(both(X[tr,])$lab,function(l) if(any(l>0)) ME(X[tr,],l)$W); s <- svdv(X[tr,]); k <- sum(s$ev>(1+sqrt(ncol(X)/s$N))^2); W$RMT_component <- if(k>0) vec(s,k)
 a <- tr[ok[tr]]; b <- te[ok[te]]; cs <- scale(as.matrix(cv)[a,,drop=FALSE]); ce <- scale(as.matrix(cv)[b,,drop=FALSE],attr(cs,"scaled:center"),pmax(attr(cs,"scaled:scale"),1e-8)); S <- Surv(C$tm[a],C$OS[a]); ci <- function(lp) concordance(Surv(C$tm[b],C$OS[b])~as.numeric(lp),reverse=TRUE)$concordance
 r <- data.table(method="clinical",cindex=ci(ce%*%coef(coxph(S~cs)))); for(m in names(W)) if(!is.null(W[[m]])){ A <- z(a)%*%W[[m]]; v <- pmax(apply(A,2,sd),1e-8); A <- sweep(A,2,v,"/"); B <- sweep(z(b)%*%W[[m]],2,v,"/"); g <- cv.glmnet(cbind(cs,A),S,family="cox",alpha=0,penalty.factor=c(rep(0,ncol(cs)),rep(1,ncol(A)))); r <- rbind(r,data.table(method=m,cindex=ci(predict(g,cbind(ce,B),s="lambda.min")))) }
 cbind(type=CT,q=q,r) },error=function(e) data.table(type=CT,q=q,method="ERR",err=conditionMessage(e))),mc.cores=nc,mc.preschedule=FALSE)
fwrite(rbindlist(o,fill=TRUE),sprintf("results/comp/%s_cv5.csv",CT)); cat("done",CT,"\n")
