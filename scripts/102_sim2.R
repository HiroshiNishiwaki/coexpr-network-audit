# Simulation block C: realistic conditions. Rules fixed in 判定基準_シグネチャ対決と人工データ_計算前.md (追記2)
setwd(".")
s <- readLines("scripts/100_sim.R")
eval(parse(text=s[1:(grep("^## ---- grid",s)-1)]))     # helpers, metrics, ARMS, clean/fromcor/official
dir.create("results/sim",showWarnings=FALSE)
REP <- 10; PW <- c(4:12,14,16,18)
SIZES <- c(800L,400L,200L,120L,60L,40L,30L,30L)        # 1680 of 2000 genes; the rest are noise genes
SMALL <- which(SIZES<=120); LARGE <- which(SIZES>=200)

## ---- generator: uneven module sizes + 2 global confounders + heavy-tailed noise ----
gen3 <- function(n,p,rho,seed){ set.seed(seed)
  truth <- integer(p); i0 <- 0L
  for(k in seq_along(SIZES)){ truth[(i0+1):(i0+SIZES[k])] <- k; i0 <- i0+SIZES[k] }
  E <- matrix(rt(n*p,df=3)/sqrt(3),n,p)
  Fm <- matrix(rnorm(n*length(SIZES)),n,length(SIZES))
  rv <- pmin(.9,pmax(.02,runif(p,rho*.5,rho*1.5)))
  for(k in seq_along(SIZES)){ i <- which(truth==k); for(j in i) E[,j] <- sqrt(rv[j])*Fm[,k]+sqrt(1-rv[j])*E[,j] }
  g1 <- scale(rnorm(n))[,1]                                   # purity-like, continuous, loads on every gene
  l1 <- rnorm(p,0,.35)
  g2 <- scale(as.numeric(factor(sample(1:3,n,TRUE))))[,1]      # batch-like, discrete, loads on half the genes
  l2 <- ifelse(runif(p)<.5,.25,0)
  E <- E + outer(g1,l1) + outer(g2,l2)
  colnames(E) <- paste0("g",seq_len(p)); list(X=E,truth=truth) }

## ---- metrics split by module size (C-3) ----
ev2 <- function(l,truth){ Tr <- lapply(seq_along(SIZES),function(k) which(truth==k))
  De <- lapply(setdiff(sort(unique(l)),0),function(k) which(l==k))
  bj <- sapply(Tr,function(x) if(!length(De)) 0 else max(sapply(De,jac1,b=x)))
  fj <- if(!length(De)) numeric(0) else sapply(De,function(x) max(sapply(Tr,jac1,b=x)))
  data.table(modules=length(De),ari=ari(truth,l),mean_jac=mean(bj),detected=mean(bj>=.5),
    jac_small=mean(bj[SMALL]),det_small=mean(bj[SMALL]>=.5),
    jac_large=mean(bj[LARGE]),det_large=mean(bj[LARGE]>=.5),
    false_modules=sum(fj<.2),genes_assigned=sum(l>0)) }

runone <- function(q,powers=NULL){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); Kc <- sum(ee$values>edge)
  r <- rbindlist(lapply(ARMS,function(a){ cc <- tryCatch(clean(ee,a,edge,p,N),error=function(z) NULL)
    if(is.null(cc)) return(data.table(arm=a,err="clean"))
    if(max(abs(cc$C[upper.tri(cc$C)]))<1e-8) return(cbind(data.table(arm=a,power=NA_real_,auto=TRUE),ev2(integer(p),truth)))
    pa <- tryCatch(fromcor(cc$C,X)$P,error=function(z) NA_real_)
    pset <- if(is.null(powers)) pa else union(powers,pa)
    rbindlist(lapply(pset,function(pw){ if(!is.finite(pw)) return(NULL)
      f <- tryCatch(fromcor(cc$C,X,pw),error=function(z) NULL); if(is.null(f)) return(data.table(arm=a,power=pw,err="wgcna"))
      cbind(data.table(arm=a,power=pw,auto=isTRUE(pw==pa)),ev2(f$l,truth)) }),fill=TRUE) }),fill=TRUE)
  of <- tryCatch(official(X),error=function(z) NULL)
  ro <- if(is.null(of)) data.table(arm="official",err="wgcna") else
    cbind(data.table(arm="official",power=of$P,auto=TRUE),ev2(of$l,truth))
  if(!is.null(powers)&&!is.null(of)) ro <- rbind(ro, rbindlist(lapply(setdiff(powers,of$P),function(pw){
    f <- tryCatch(official(X,pw),error=function(z) NULL); if(is.null(f)) return(data.table(arm="official",power=pw,err="wgcna"))
    cbind(data.table(arm="official",power=pw,auto=FALSE),ev2(f$l,truth)) }),fill=TRUE), fill=TRUE)
  r <- rbind(r, ro, fill=TRUE)
  cbind(q[rep(1,nrow(r))],edge=edge,Kc=Kc,r) }

## ---- C-1 main grid ----
G <- CJ(n=c(100,200,400,800),p=2000,rho=c(.15,.3),rep=1:REP); G[,seed:=20261215L+700000L+.I]; G <- G[order(-n)]
cat("C-1 runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(runone(G[i]),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim2_realistic.csv")
cat("errors:\n"); print(R[!is.na(err),.N,by=.(arm,err)])
cat("\n== realistic conditions, at each method's own auto-selected power\n")
print(R[is.na(err),.(runs=.N,ARI=round(mean(ari),4),Jacc=round(mean(mean_jac),4),det=round(mean(detected),3),
  jac_small=round(mean(jac_small),4),det_small=round(mean(det_small),3),
  jac_large=round(mean(jac_large),4),det_large=round(mean(det_large),3),
  false_mod=round(mean(false_modules),2),mods=round(mean(modules),2),power=round(mean(power),1)),by=arm][order(-ARI)])
cat("\n== by sample size (ARI)\n"); print(dcast(R[is.na(err)],n~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
cat("\n== by sample size (small modules, max Jaccard)\n"); print(dcast(R[is.na(err)],n~arm,value.var="jac_small",fun.aggregate=function(x) round(mean(x),4)))
cat("\n== by within-module correlation (ARI)\n"); print(dcast(R[is.na(err)],rho~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
W <- dcast(R[is.na(err),.(ari=mean(ari),js=mean(jac_small)),by=.(n,rho,arm)],n+rho~arm,value.var=c("ari","js"))
fwrite(W,"results/sim/sim2_condition_means.csv"); print(W)
for(a in setdiff(c(ARMS,"official"),"trunc")) if(paste0("ari_",a) %in% names(W))
  cat(sprintf("trunc vs %-9s ARI diff %+.4f  win/loss %d/%d   small-module Jaccard diff %+.4f\n",a,
    mean(W$ari_trunc-W[[paste0("ari_",a)]]),sum(W$ari_trunc>W[[paste0("ari_",a)]]),sum(W$ari_trunc<W[[paste0("ari_",a)]]),
    mean(W$js_trunc-W[[paste0("js_",a)]])))
cat("\n== conditions where truncation LOSES to raw (full list)\n")
print(W[ari_trunc<ari_raw])

## ---- C-2 power sweep: who steps off the cliff ----
G2 <- CJ(n=c(200,800),p=2000,rho=.3,rep=1:REP); G2[,seed:=20261215L+600000L+.I]
cat("\nC-2 sweep runs:",nrow(G2),"\n"); flush.console()
S2 <- rbindlist(mclapply(seq_len(nrow(G2)),function(i) tryCatch(runone(G2[i],PW),
  error=function(z) cbind(G2[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(S2)) S2[,err:=NA_character_]
fwrite(S2,"results/sim/sim2_power_sweep.csv")
cat("\n== ARI by power (n=200 and n=800 pooled)\n")
print(dcast(S2[is.na(err)&power %in% PW],power~arm,value.var="ari",fun.aggregate=function(x) round(mean(x),4)))
cat("\n== powers with detection rate >= 0.5, out of",length(PW),"\n")
print(S2[is.na(err)&power %in% PW,.(det=mean(detected)),by=.(arm,power)][,.(good_powers=sum(det>=.5)),by=arm][order(-good_powers)])
## cliff: ARI at the auto power < 0.8 x best ARI over the sweep, per run and arm
cl <- S2[is.na(err),{ best <- max(ari[power %in% PW],na.rm=TRUE); au <- ari[auto==TRUE][1]
  .(auto_power=power[auto==TRUE][1],ari_auto=au,ari_best=best,cliff=is.finite(au)&&is.finite(best)&&best>0&&au<.8*best) },by=.(n,rho,rep,arm)]
fwrite(cl,"results/sim/sim2_cliff.csv")
cat("\n== fraction of runs where the auto-selected power steps off the cliff\n")
print(cl[,.(runs=.N,cliff_rate=round(mean(cliff),3),auto_power=round(mean(auto_power,na.rm=TRUE),1),
  ari_auto=round(mean(ari_auto,na.rm=TRUE),4),ari_best=round(mean(ari_best,na.rm=TRUE),4)),by=.(arm,n)][order(arm,n)])
cat("\ndone 102_sim2\n")
