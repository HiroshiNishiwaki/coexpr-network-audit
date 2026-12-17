# Parameter-free cliff formula: tests on new simulations and on the 51 cohorts. Rules: results/check/判定基準_崖の数式_計算前.md
s127 <- readLines("./scripts/127_unsigned.R")
src <- s127[1:(grep("^one <- function",s127)-1)]
src <- sub("cut_t <- function(C,X,P,type)","cut_t <- function(C,X,P,type,h0=.995)",src,fixed=TRUE); src <- sub("cutHeight=.995","cutHeight=h0",src,fixed=TRUE)
eval(parse(text=src)); stopifnot(any(grepl("cutHeight=h0",src)),any(grepl("h0=.995",src)))
dir.create("results/formula",showWarnings=FALSE)
bstar <- function(r,h,ty) log(1/(1-h))/(if(ty=="signed") log(2/(1+r)) else log(1/r))
PW <- list(signed=c(1:30,seq(32,60,2)),unsigned=1:30)
G <- CJ(n=c(200L,800L),rho=c(.15,.30,.50),rep=1:5); G[,seed:=20261216L+700000L+.I]
K <- CJ(i=seq_len(nrow(G)),ty=c("signed","unsigned"),h=c(.98,.995,.999))
R <- rbindlist(mclapply(seq_len(nrow(K)),function(j){ q <- cbind(G[K$i[j]],K[j,.(type=ty,h)]); tryCatch({
  g <- gen3(q$n,2000L,q$rho,q$seed); C <- cor(g$X); dimnames(C) <- NULL
  rbindlist(lapply(PW[[q$type]],function(P) cbind(q,power=P,ari=ev2(mmerge(cut_t(C,g$X,P,q$type,q$h),g$X,.45),g$truth)$ari))) },
  error=function(e) cbind(q,err=conditionMessage(e))) },mc.cores=24,mc.preschedule=FALSE),fill=TRUE)
if(!"err"%in%names(R)) R[,err:=NA_character_]; fwrite(R,"results/formula/sweep.csv"); cat("errors",R[!is.na(err),.N],"\n"); R <- R[is.na(err)]
W <- R[,.(ari=mean(ari)),by=.(n,rho,h,type,power)]
S <- W[order(power),{ b <- max(ari); pb <- power[which.max(ari)]; z <- power[ari<b/2&power>=pb]; .(best=round(b,3),at=pb,obs=if(length(z)) as.numeric(min(z)) else NA_real_) },by=.(n,rho,h,type)]
S[,pred:=mapply(function(r,h,t) ceiling(bstar(r,h,t)),rho,h,type)][,rel:=abs(pred-obs)/obs]
cat("\n===== TEST 1 =====\n"); print(S[order(type,rho,h,n)]); fwrite(S,"results/formula/test1.csv"); u <- S[is.finite(obs)]
cat("usable",nrow(u),"of",nrow(S)," median rel.err",round(median(u$rel),3)," Spearman",round(cor(u$pred,u$obs,method="spearman"),3)," median obs/pred",round(median(u$obs/u$pred),3),"\n")
print(u[,.(n=.N,rel=round(median(rel),3),rho_s=round(cor(pred,obs,method="spearman"),3),ratio=round(median(obs/pred),2)),by=type])
rt <- dcast(S,n+rho+h~type,value.var="obs"); rt[,ratio:=signed/unsigned]; cat("signed/unsigned observed ratio by rho (theory",paste(round(sapply(c(.15,.3,.5),function(r) log(1/r)/log(2/(1+r))),2),collapse=" "),")\n"); print(rt[,.(ratio=round(median(ratio,na.rm=TRUE),2)),by=rho])

cat("\n===== TEST 2 =====\n")
s136 <- readLines("scripts/136_multiverse51.R"); eval(parse(text=s136[1:(grep("^## ---- one cohort",s136)-1)]))
T2 <- rbindlist(mclapply(c(TY,GEOC,NCC),function(cn) tryCatch({ z <- readRDS(sprintf("results/multiverse51/rds/%s.rds",cn)); X <- getco(cn)$X; stopifnot(identical(colnames(X),z$gn))
  G <- as.data.table(z$G); a <- z$L[,which(G$type=="signed"&G$mch==.45&G$dp==0)]; b <- z$L[,which(G$type=="unsigned"&G$mch==.45&G$dp==0)]
  C <- abs(cor(X)); i <- which(a>0); if(!length(i)) return(data.table(cohort=cn,p0=z$p0))
  m <- numeric(length(a)); for(k in unique(a[i])){ w <- which(a==k); D <- C[w,w]; diag(D) <- NA; m[w] <- apply(D,1,median,na.rm=TRUE) }
  data.table(cohort=cn,p0=z$p0,n=length(i),pred=mean(m[i]^z$p0>.005),obs=mean(b[i]>0),lam1=z$desc$lam1_frac) },error=function(e) data.table(cohort=cn,err=conditionMessage(e))),mc.cores=8),fill=TRUE)
if(!"err"%in%names(T2)) T2[,err:=NA_character_]; print(T2[!is.na(err)]); fwrite(T2,"results/formula/test2.csv"); v <- T2[is.finite(pred)&is.finite(obs)]
ct <- cor.test(v$pred,v$obs,method="spearman",exact=FALSE); cat("cohorts",nrow(v)," Spearman",round(ct$estimate,3)," p",signif(ct$p.value,3)," MAE",round(mean(abs(v$pred-v$obs)),3)," bias pred-obs",round(mean(v$pred-v$obs),3),"\n")
cat("lam1_frac vs pred Spearman",round(cor(v$lam1,v$pred,method="spearman"),3),"  lam1_frac vs obs",round(cor(v$lam1,v$obs,method="spearman"),3),"\n")
print(v[order(pred),.(cohort,p0,pred=round(pred,2),obs=round(obs,2),lam1=round(lam1,2))]); cat("\ndone\n")
