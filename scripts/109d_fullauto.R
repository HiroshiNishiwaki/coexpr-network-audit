# Development run, part 4: the one untested fully-automatic pair, P-B + M-A.
# Added at the user's request; development seeds (20261215+900000+i), same as job 9094591.
setwd(".")
s9 <- readLines("scripts/109b_auto_kme.R")
eval(parse(text=s9[1:(grep("^one <- function",s9)-1)]))

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); s95 <- nullq(Z)
  Ct <- clean(ee,"trunc",edge,p,N)$C
  PB <- p_snr(Ct,s95,1/p); PC <- p_medk(Ct)
  gb <- merge_gap(cut0(Ct,X,PB),X); gc_ <- merge_gap(cut0(Ct,X,PC),X)
  l12 <- cut0(Ct,X,12L)
  rbindlist(list(
    cbind(data.table(arm="auto_BA",power=PB,mch=gb$mch),ev2(gb$l,truth)),
    cbind(data.table(arm="auto_CA",power=PC,mch=gc_$mch),ev2(gc_$l,truth)),
    cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(l12,X,.45),truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim5_fullauto.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== fully automatic pairs (development seeds) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),det=round(mean(detected),3),
  false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),power=round(mean(power),2),
  mch=round(mean(mch,na.rm=TRUE),3)),by=arm][order(-ARI)])
pr <- D[arm=="prescription"]; kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
for(a in c("auto_BA","auto_CA")){ z <- D[arm==a]
  m <- merge(z[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],pr[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
  cat(sprintf("%s: ARI %.4f vs prescription %.4f, ratio %.3f, paired p %.3g, (i) %s\n",a,mean(z$ari),mean(pr$ari),
    mean(z$ari)/mean(pr$ari),wilcox.test(m$a,m$b,paired=TRUE)$p.value,mean(z$ari)>=.95*mean(pr$ari))) }
cat("\ndone 109d_fullauto\n")
