# Evaluation stage 2: frozen fully-automatic rule auto_BA, on a third, unused seed block.
# Frozen in results/check/判定基準_自動規則_計算前.md 追記4 before these seeds were ever used.
setwd(".")
s9 <- readLines("scripts/109b_auto_kme.R")
eval(parse(text=s9[1:(grep("^one <- function",s9)-1)]))

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); s95 <- nullq(Z)
  Cr <- clean(ee,"raw",edge,p,N)$C; Ct <- clean(ee,"trunc",edge,p,N)$C
  pa <- p_auto(Cr); ld <- mmerge(cut0(Cr,X,pa),X,.25)
  l12 <- cut0(Ct,X,12L); ga <- merge_gap(l12,X)
  PB <- p_snr(Ct,s95,1/p); gb <- merge_gap(cut0(Ct,X,PB),X)
  rbindlist(list(
    cbind(data.table(arm="default",power=pa,mch=.25),ev2(ld,truth)),
    cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(l12,X,.45),truth)),
    cbind(data.table(arm="semi_A",power=12L,mch=ga$mch),ev2(ga$l,truth)),
    cbind(data.table(arm="auto_BA",power=PB,mch=gb$mch),ev2(gb$l,truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+970000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"  (third seed block, never used)\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim7_eval2.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== EVALUATION STAGE 2 (third seed block, 100 runs) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),sd=round(sd(ari),3),jac_small=round(mean(jac_small),4),
  det=round(mean(detected),3),false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),
  power=round(mean(power),2),mch=round(mean(mch,na.rm=TRUE),3)),by=arm][order(-ARI)])
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
cat("\n== values auto_BA chose ==\n")
print(D[arm=="auto_BA",.(power_mean=round(mean(power),2),power_min=min(power),power_max=max(power),
  mch_mean=round(mean(mch,na.rm=TRUE),3),mch_sd=round(sd(mch,na.rm=TRUE),3)),by=.(n,rho)])
kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
pr <- D[arm=="prescription"]; df <- D[arm=="default"]
cat("\n################ pre-registered verdict (evaluation 2) ################\n")
for(a in c("auto_BA","semi_A")){ z <- D[arm==a]
  m1 <- merge(z[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],pr[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
  m2 <- merge(z[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],df[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
  w1 <- wilcox.test(m1$a,m1$b,paired=TRUE)$p.value; w2 <- wilcox.test(m2$a,m2$b,paired=TRUE)$p.value
  c1 <- mean(z$ari) >= .95*mean(pr$ari); c2 <- (mean(z$ari)>mean(df$ari)) && w2 < .05
  cat(sprintf("%-8s ARI %.4f | presc %.4f ratio %.3f p %.3g | default %.4f p %.3g | (i) %s (ii) %s -> %s\n",
    a,mean(z$ari),mean(pr$ari),mean(z$ari)/mean(pr$ari),w1,mean(df$ari),w2,c1,c2,if(c1&&c2) "PASS" else "FAIL")) }
cat("######################################################################\n\ndone 112_eval2\n")
