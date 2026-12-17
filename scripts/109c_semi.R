# Development run, part 3: partial automation (fixed power 12 + automatic merge rule).
# Declared in results/check/判定基準_自動規則_計算前.md 追記2. Same dev seeds as job 9094591.
setwd(".")
s9 <- readLines("scripts/109b_auto_kme.R")
eval(parse(text=s9[1:(grep("^one <- function",s9)-1)]))   # 109 helpers + merge_kme

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Ct <- clean(ee,"trunc",edge,p,N)$C
  l0 <- cut0(Ct,X,12L)
  ga <- merge_gap(l0,X); gb <- merge_sil(l0,X); ld <- merge_kme(l0,X)
  rbindlist(list(
    cbind(data.table(arm="semi_A",power=12L,mch=ga$mch),ev2(ga$l,truth)),
    cbind(data.table(arm="semi_B",power=12L,mch=gb$mch),ev2(gb$l,truth)),
    cbind(data.table(arm="semi_D",power=12L,mch=NA_real_),ev2(ld,truth)),
    cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(l0,X,.45),truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim5_semi.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== development arms: partial automation (same seeds as 9094591) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),det=round(mean(detected),3),
  false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),mch=round(mean(mch,na.rm=TRUE),3)),by=arm][order(-ARI)])
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
pr <- D[arm=="prescription"]; kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
for(a in c("semi_A","semi_B","semi_D")){ z <- D[arm==a]
  m <- merge(z[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],pr[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
  w <- suppressWarnings(wilcox.test(m$a,m$b,paired=TRUE)$p.value)
  cat(sprintf("%s: ARI %.4f vs prescription %.4f, ratio %.3f, paired p %.3g, (i) %s\n",
    a,mean(z$ari),mean(pr$ari),mean(z$ari)/mean(pr$ari),w,mean(z$ari)>=.95*mean(pr$ari))) }
cat("\ndone 109c_semi\n")
