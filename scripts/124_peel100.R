# Idea E confirmation: iterative peeling (residual variant) at 100 runs, EVALUATION seeds (950000).
# The development run (40 runs, seeds 900000) is results/peel/peel_runs.csv.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
source("scripts/peel_core.R")
dir.create("results/peel",showWarnings=FALSE)
REP <- 25L; PW <- 12L; MCH <- .45

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Ct <- clean(ee,"trunc",edge,p,N)$C
  base <- mmerge(cut0(Ct,X,PW),X,MCH)
  py <- pk_peel(X,cut0,mmerge,PW,MCH,"Y")
  px <- pk_peel(X,cut0,mmerge,PW,MCH,"X")
  rbindlist(list(
    cbind(data.table(arm="prescription",rounds=1L),ev2(base,truth)),
    cbind(data.table(arm="peel_exclude",rounds=px$rounds),ev2(px$l,truth)),
    cbind(data.table(arm="peel_residual",rounds=py$rounds),ev2(py$l,truth))),fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+950000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"  (evaluation seeds 950000)\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=min(nc,20),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/peel/peel100.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== 100 runs, evaluation seeds ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),ARI_se=round(sd(ari)/sqrt(.N),4),
  jac_small=round(mean(jac_small),4),jac_small_se=round(sd(jac_small)/sqrt(.N),4),
  det=round(mean(detected),3),false_modules=round(mean(false_modules),3),
  mods=round(mean(modules),2),rounds=round(mean(rounds),2)),by=arm][order(-jac_small)])
cat("\n== small-module Jaccard by condition ==\n")
print(dcast(D[,.(j=round(mean(jac_small),3)),by=.(arm,n,rho)],arm~n+rho,value.var="j"))
cat("\n== false modules by condition ==\n")
print(dcast(D[,.(f=round(mean(false_modules),2)),by=.(arm,n,rho)],arm~n+rho,value.var="f"))
kk <- function(x) paste(x$n,x$rho,x$rep,sep="_")
pr <- D[arm=="prescription"]
for(a in c("peel_residual","peel_exclude")){ z <- D[arm==a]
  m <- merge(data.table(k=kk(z),a=z$jac_small,fa=z$false_modules,aa=z$ari),
             data.table(k=kk(pr),b=pr$jac_small,fb=pr$false_modules,ba=pr$ari),by="k")
  cat("\n#### ",a," vs prescription  (n=",nrow(m),") ####\n",sep="")
  cat("  small-module Jaccard ",round(mean(m$a),4)," vs ",round(mean(m$b),4),
      "  wins ",sum(m$a>m$b),"/",nrow(m),"  paired Wilcoxon p=",
      signif(wilcox.test(m$a,m$b,paired=TRUE)$p.value,3),"\n",sep="")
  cat("  ARI                  ",round(mean(m$aa),4)," vs ",round(mean(m$ba),4),
      "  paired p=",signif(wilcox.test(m$aa,m$ba,paired=TRUE)$p.value,3),"\n",sep="")
  cat("  false modules        ",round(mean(m$fa),3)," vs ",round(mean(m$fb),3),
      "  paired p=",signif(wilcox.test(m$fa,m$fb,paired=TRUE)$p.value,3),"\n",sep="") }
cat("\nVERDICT (pre-set: residual variant must keep a significant small-module gain with no rise in false modules)\n")
