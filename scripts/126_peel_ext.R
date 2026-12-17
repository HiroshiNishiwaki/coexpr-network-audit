# Idea E on real data, part 2: external cohorts, split-half reproducibility.
setwd(".")
s14 <- readLines("scripts/114_ext_auto.R")
eval(parse(text=paste(s14[1:(grep("^one <- function",s14)-1)],collapse="\n")))
source("scripts/peel_core.R")
PW <- 12L; MCH <- .45

one <- function(co){ X <- prep(co); N <- nrow(X); p <- ncol(X)
  if(N < 100) return(data.table(cohort=co,arm="SKIP",N=N))
  cm <- cmats(X)
  lp <- mmerge(cut0(cm$trunc,X,PW),X,MCH)
  py <- pk_peel(X,cut0,mmerge,PW,MCH,"Y")
  A <- list(prescription=list(l=lp,rounds=1L),peel_residual=list(l=py$l,rounds=py$rounds))
  hv <- lapply(A,function(z) hall(z$l,colnames(X)))
  set.seed(20261216L+sum(utf8ToInt(co)))
  SP <- lapply(1:REPS,function(r){ i <- sample(N); list(i[1:floor(N/2)],i[(floor(N/2)+1):N]) })
  sh <- rbindlist(lapply(1:REPS,function(r) rbindlist(lapply(1:2,function(h){
    ii <- SP[[r]][[h]]; Xs <- X[ii,,drop=FALSE]
    cs <- cmats(Xs)
    l1 <- mmerge(cut0(cs$trunc,Xs,PW),Xs,MCH)
    l2 <- pk_peel(Xs,cut0,mmerge,PW,MCH,"Y")$l
    data.table(r=r,h=h,prescription=paste(l1,collapse=","),peel_residual=paste(l2,collapse=",")) }))))
  ar <- rbindlist(lapply(1:REPS,function(r){ z <- sh[r==r]; zz <- sh[sh$r==r]
    rbindlist(lapply(c("prescription","peel_residual"),function(a){
      v1 <- as.integer(strsplit(zz[[a]][1],",")[[1]]); v2 <- as.integer(strsplit(zz[[a]][2],",")[[1]])
      data.table(arm=a,r=r,ari=ari(v1,v2)) })) }))
  rbindlist(lapply(names(A),function(a){ z <- A[[a]]
    data.table(cohort=co,N=N,arm=a,rounds=z$rounds,modules=nm(z$l),genes=sum(z$l>0),
      hall_sets=hv[[a]]$sets,ari_sh=mean(ar[arm==a,ari],na.rm=TRUE)) }),fill=TRUE) }

cat("cohorts:",length(COH),"\n"); flush.console()
R <- rbindlist(mclapply(COH,function(co) tryCatch(one(co),error=function(e)
  data.table(cohort=co,arm="ERR",err=conditionMessage(e))),mc.cores=6,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/peel/ext_peel.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(cohort,err)])
D <- R[is.na(err) & arm %in% c("prescription","peel_residual")]
cat("\n== external cohorts: split-half ARI ==\n")
print(D[,.(cohorts=.N,ari=round(mean(ari_sh,na.rm=TRUE),4),modules=round(mean(modules),2),
  rounds=round(mean(rounds),2),hall=round(mean(hall_sets),2)),by=arm])
cat("\n== per cohort ==\n")
print(dcast(D,cohort+N~arm,value.var=c("ari_sh","modules","hall_sets"))[order(-N)])
a <- D[arm=="peel_residual"]; b <- D[arm=="prescription"]
m <- merge(a[,.(cohort,aa=ari_sh,ha=hall_sets)],b[,.(cohort,ab=ari_sh,hb=hall_sets)],by="cohort")
m <- m[is.finite(aa) & is.finite(ab)]
cat("\npaired on",nrow(m),"cohorts: ARI peel",round(mean(m$aa),4)," vs prescription",round(mean(m$ab),4),
    " wins",sum(m$aa>m$ab),"/",nrow(m)," p=",signif(wilcox.test(m$aa,m$ab,paired=TRUE)$p.value,3),"\n")
cat("Hallmark sets: peel",round(mean(m$ha),2)," vs prescription",round(mean(m$hb),2),"\n")
