# Sign balance of the leading eigenvector. Rules: 判定基準_u1符号_計算前.md
src <- readLines("./scripts/136_multiverse51.R")
eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
dir.create("results/u1",showWarnings=FALSE)
met <- function(C){ p <- nrow(C); e <- eigen(C,symmetric=TRUE); u <- e$vectors[,1]; r <- C[upper.tri(C)]
  f1 <- (e$values[1]-1)/(p-1); rms <- sqrt(mean(r^2))
  data.table(p=p,lam1=e$values[1]/p,sign_bias=abs(mean(sign(u))),w=abs(sum(u))/sum(abs(u)),
    f1=f1,rms=rms,sandwich=f1<=rms+1e-9 & rms<=sqrt(f1)+1e-9,
    max_abs=max(abs(r)),edge_rho=cor(((1+r)/2)^12,abs(r)^6)) }
CO <- c(TY,GEOC,NCC)
R <- mclapply(CO,function(cc) tryCatch({ z <- getco(cc); cbind(cohort=cc,met(cor(z$X))) },
  error=function(e) paste(cc,conditionMessage(e))),mc.cores=10,mc.preschedule=FALSE)
bad <- !sapply(R,is.data.frame); cat("failed:",sum(bad),"\n"); if(any(bad)) print(R[bad])
R <- rbindlist(R[!bad])
R <- merge(R,fread("results/multiverse51/summary51.csv")[,.(cohort,src,lam1_frac)],by="cohort")
R <- merge(R,fread("results/estimators/real51.csv")[est=="pearson",.(cohort,J_type,J_faq,J_own)],by="cohort")
cat("n =",nrow(R)," control max|lam1 diff| =",max(abs(R$lam1-R$lam1_frac)),"\n")
stopifnot(max(abs(R$lam1-R$lam1_frac))<1e-6)
fwrite(R,"results/u1/u1_51.csv")
cat("sandwich holds:",sum(R$sandwich),"/",nrow(R),"\n")
cat("w quantiles\n"); print(quantile(R$w)); print(quantile(R$sign_bias))
cat("w>=.8:",sum(R$w>=.8)," w<.5:",sum(R$w<.5),"\n"); print(R[,.(n=.N,w=median(w)),by=src])
sp <- function(x,y){ z <- suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); sprintf("rho=%.3f p=%.3g",z$estimate,z$p.value) }
psp <- function(x,y,g){ k <- is.finite(x)&is.finite(y)&is.finite(g); x<-rank(x[k]);y<-rank(y[k]);g<-rank(g[k]); n<-sum(k)
  r <- cor(resid(lm(x~g)),resid(lm(y~g))); t <- r*sqrt((n-3)/(1-r^2)); sprintf("n=%d partial=%.3f p=%.3g",n,r,2*pt(-abs(t),n-3)) }
cat("lam1 vs w:",sp(R$lam1,R$w)," lam1 vs sign_bias:",sp(R$lam1,R$sign_bias),"\nlam1 vs edge_rho:",sp(R$lam1,R$edge_rho),"\n")
for(v in c("J_faq","J_type","J_own")){ y <- R[[v]]; cat("\n##",v,"\n lam1",sp(R$lam1,y),"\n w",sp(R$w,y),"\n sign_bias",sp(R$sign_bias,y),
  "\n w|lam1",psp(R$w,y,R$lam1),"\n lam1|w",psp(R$lam1,y,R$w),"\n edge_rho",sp(R$edge_rho,y),"\n")
  print(round(coef(summary(lm(y~lam1+w,R))),4)); print(round(coef(summary(lm(y~lam1*w,R))),4))
  cat("outliers\n"); print(R[lam1>=quantile(lam1,2/3) & y<median(y,na.rm=TRUE),.(cohort,lam1,w,J=get(v))]) }
U <- readRDS("results/sc/rds_metacell_X.rds"); U <- U[sapply(U,function(u) u$k==25)]
S <- rbindlist(mclapply(U,function(u) cbind(ds=u$ds,ct=u$ct,met(cor(u$X))),mc.cores=6))
J <- unique(fread("results/sc/sc_fair.csv")[k==25,.(ds,ct,mode,mch,J)])[,.(J=median(J,na.rm=TRUE)),by=.(ds,ct,mode)]
S <- merge(S,dcast(J,ds+ct~mode,value.var="J"),by=c("ds","ct")); fwrite(S,"results/u1/u1_sc.csv"); print(S,digits=3)
cat("sc w vs faq",sp(S$w,S$faq)," lam1 vs w",sp(S$lam1,S$w),"\ndone\n")
