# Simulation block D: do power-selection rules on the raw matrix catch up with denoising?
# Rules fixed in results/check/判定基準_シグネチャ対決と人工データ_計算前.md (追記3) before any result was read.
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))   # helpers, gen3, ev2, SIZES, SMALL, LARGE
REP <- 10; PW <- c(4:12,14,16,18); MATS <- c("raw","trunc","rie")

## median-connectivity rule: smallest power whose median connectivity drops to 1 or below
medk_power <- function(C){ S <- (1+C)/2
  for(pw in pwv){ k <- colSums(S^pw)-1; if(median(k)<=1) return(pw) }
  max(pwv) }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  rbindlist(lapply(MATS,function(a){
    cc <- tryCatch(clean(ee,a,edge,p,N),error=function(z) NULL); if(is.null(cc)) return(data.table(mat=a,err="clean"))
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(data.table(mat=a,err="degenerate"))
    pa <- tryCatch(fromcor(cc$C,X)$P,error=function(z) NA_real_)
    pm <- medk_power(cc$C)
    pset <- sort(unique(c(PW,pa,pm,6,9,12))); pset <- pset[is.finite(pset)]
    r <- rbindlist(lapply(pset,function(pw){ f <- tryCatch(fromcor(cc$C,X,pw),error=function(z) NULL)
      if(is.null(f)) return(data.table(mat=a,power=pw,err="wgcna"))
      cbind(data.table(mat=a,power=pw),ev2(f$l,truth)) }),fill=TRUE)
    r[,`:=`(auto_power=pa,medk_power=pm)][] }),fill=TRUE) }

G <- CJ(n=c(100,200,400,800),p=2000,rho=c(.15,.3),rep=1:REP); G[,seed:=20261215L+500000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],mat="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim3_power_rules.csv")
cat("errors:\n"); print(R[!is.na(err),.N,by=.(mat,err)])

## ---- apply each selection rule to every run ----
pick <- function(d,rule){ switch(rule,
  auto   = d[power==auto_power][1],
  fix6   = d[power==6][1],
  fix9   = d[power==9][1],
  fix12  = d[power==12][1],
  medk   = d[power==medk_power][1],
  oracle = { z <- d[power %in% PW]; if(!nrow(z)) NULL else z[which.max(ari)] }) }
RULES <- c("auto","fix6","fix9","fix12","medk","oracle")
A <- rbindlist(lapply(RULES,function(rl) R[is.na(err),{ x <- pick(.SD,rl)
  if(is.null(x)||!nrow(x)||is.na(x$ari)) NULL else cbind(rule=rl,x[,.(power,ari,mean_jac,detected,jac_small,det_small,jac_large,det_large,false_modules,modules)])
  },by=.(n,rho,rep,mat)]),fill=TRUE)
fwrite(A,"results/sim/sim3_by_rule.csv")

cat("\n=== ARI by matrix x selection rule (mean over 80 runs) ===\n")
print(dcast(A,mat~rule,value.var="ari",fun.aggregate=function(x) round(mean(x),4))[,.SD,.SDcols=c("mat",RULES)])
cat("\n=== small modules (<=120 genes): max Jaccard ===\n")
print(dcast(A,mat~rule,value.var="jac_small",fun.aggregate=function(x) round(mean(x),4))[,.SD,.SDcols=c("mat",RULES)])
cat("\n=== detection rate ===\n")
print(dcast(A,mat~rule,value.var="detected",fun.aggregate=function(x) round(mean(x),4))[,.SD,.SDcols=c("mat",RULES)])
cat("\n=== false modules per run ===\n")
print(dcast(A,mat~rule,value.var="false_modules",fun.aggregate=function(x) round(mean(x),3))[,.SD,.SDcols=c("mat",RULES)])
cat("\n=== power actually chosen ===\n")
print(dcast(A,mat~rule,value.var="power",fun.aggregate=function(x) round(mean(x),1))[,.SD,.SDcols=c("mat",RULES)])
cat("\n=== ARI lost against the oracle (how much the rule costs) ===\n")
O <- merge(A[rule!="oracle"],A[rule=="oracle",.(n,rho,rep,mat,ari_or=ari)],by=c("n","rho","rep","mat"))
print(dcast(O[,.(loss=mean(ari_or-ari)),by=.(mat,rule)],mat~rule,value.var="loss",fun.aggregate=function(x) round(x,4)))
cat("\n=== by sample size (ARI) ===\n")
print(dcast(A,n+mat~rule,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))

## ---- the question this block exists to answer ----
cat("\n################ does a fixed power rescue the raw matrix? ################\n")
best_raw <- A[mat=="raw"&rule!="oracle",.(ari=mean(ari)),by=rule][order(-ari)][1]
tr_auto  <- A[mat=="trunc"&rule=="auto",mean(ari)]
tr_best  <- A[mat=="trunc"&rule!="oracle",.(ari=mean(ari)),by=rule][order(-ari)][1]
ri_best  <- A[mat=="rie"&rule!="oracle",.(ari=mean(ari)),by=rule][order(-ari)][1]
cat(sprintf("best usable rule on raw     : %-7s ARI %.4f\n",best_raw$rule,best_raw$ari))
cat(sprintf("truncation with WGCNA auto  : %-7s ARI %.4f\n","auto",tr_auto))
cat(sprintf("best usable rule on trunc   : %-7s ARI %.4f\n",tr_best$rule,tr_best$ari))
cat(sprintf("best usable rule on RIE     : %-7s ARI %.4f\n",ri_best$rule,ri_best$ari))
pr <- A[mat=="raw"&rule==best_raw$rule][order(n,rho,rep)]
pt <- A[mat=="trunc"&rule==tr_best$rule][order(n,rho,rep)]
k <- merge(pr[,.(n,rho,rep,a=ari)],pt[,.(n,rho,rep,b=ari)],by=c("n","rho","rep"))
cat(sprintf("paired over %d runs: raw(best rule) - trunc(best rule) = %+.4f, Wilcoxon p = %.4g\n",
  nrow(k),mean(k$a-k$b),suppressWarnings(wilcox.test(k$a,k$b,paired=TRUE)$p.value)))
cat("interpretation is fixed in advance: if the best usable rule on the raw matrix matches truncation,\n")
cat("the claim becomes 'WGCNA's default power selection is broken; two independent fixes exist'.\n")
cat("##########################################################################\n")
cat("\ndone 103_power\n")
