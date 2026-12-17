# Evaluation stage: frozen rule semi_A vs default vs prescription, on FRESH seeds.
# Frozen in results/check/判定基準_自動規則_計算前.md 追記3 before these seeds were ever used.
setwd(".")
s9 <- readLines("scripts/109b_auto_kme.R")
eval(parse(text=s9[1:(grep("^one <- function",s9)-1)]))

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Cr <- clean(ee,"raw",edge,p,N)$C; Ct <- clean(ee,"trunc",edge,p,N)$C
  pa <- p_auto(Cr); ld <- mmerge(cut0(Cr,X,pa),X,.25)
  l0 <- cut0(Ct,X,12L); ga <- merge_gap(l0,X)
  rbindlist(list(
    cbind(data.table(arm="default",power=pa,mch=.25),ev2(ld,truth)),
    cbind(data.table(arm="prescription",power=12L,mch=.45),ev2(mmerge(l0,X,.45),truth)),
    cbind(data.table(arm="semi_A",power=12L,mch=ga$mch),ev2(ga$l,truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+950000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"  (evaluation seeds, never used before)\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim6_eval.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== EVALUATION STAGE (fresh seeds, 100 runs) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),sd=round(sd(ari),3),jac_small=round(mean(jac_small),4),
  det=round(mean(detected),3),false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),
  power=round(mean(power),2),mch=round(mean(mch,na.rm=TRUE),3)),by=arm][order(-ARI)])
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
cat("\n== cut height chosen automatically by semi_A ==\n")
print(D[arm=="semi_A",.(mean=round(mean(mch,na.rm=TRUE),3),sd=round(sd(mch,na.rm=TRUE),3),
  min=round(min(mch,na.rm=TRUE),2),max=round(max(mch,na.rm=TRUE),2)),by=.(n,rho)])
kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
pr <- D[arm=="prescription"]; df <- D[arm=="default"]; sa <- D[arm=="semi_A"]
m1 <- merge(sa[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],pr[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
m2 <- merge(sa[,.(k=kk(.SD),a=ari),.SDcols=c("n","rho","rep")],df[,.(k=kk(.SD),b=ari),.SDcols=c("n","rho","rep")],by="k")
w1 <- wilcox.test(m1$a,m1$b,paired=TRUE)$p.value; w2 <- wilcox.test(m2$a,m2$b,paired=TRUE)$p.value
c1 <- mean(sa$ari) >= .95*mean(pr$ari); c2 <- (mean(sa$ari)>mean(df$ari)) && w2 < .05
cat("\n################ pre-registered verdict (evaluation) ################\n")
cat(sprintf("semi_A %.4f | prescription %.4f (ratio %.3f, paired p %.3g) | default %.4f (paired p %.3g)\n",
  mean(sa$ari),mean(pr$ari),mean(sa$ari)/mean(pr$ari),w1,mean(df$ari),w2))
cat(sprintf("(i) ratio >= 0.95 : %s\n(ii) beats default, p<0.05 : %s\n=> %s\n",c1,c2,
  if(c1&&c2) "PASS: automatic mergeCutHeight adopted (power stays fixed at 12)" else "FAIL: keep the fixed 0.45"))
cat("####################################################################\n\ndone 111_eval\n")
