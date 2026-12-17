# Continuous version of the shuffle probe: upper quantile of the TOM for real vs shuffled data,
# at soft powers 1..18. Requested as case C (ratio / difference instead of a module count).
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
dir.create("results/probe",showWarnings=FALSE)
PW <- 1:18; QT <- c(.99,.999)

tomq <- function(C,P){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0)
  v <- TM[upper.tri(TM)]; rm(TM,A)
  q <- quantile(v,QT,names=FALSE); c(q99=q[1],q999=q[2],mean=mean(v)); }

prof <- function(X,label){ Z <- zs5(X); n <- nrow(Z); p <- ncol(Z)
  ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/n))^2, shmax5(Z,5))
  Zs <- apply(Z,2,sample)                                   # one gene-wise shuffle, reused for all powers
  es <- eigen(crossprod(Zs)/n,symmetric=TRUE); es$values <- pmax(es$values,0)
  edge_s <- max((1+sqrt(p/n))^2, shmax5(Zs,5))
  CC <- list(real_raw   = clean5(ee,"raw",edge,p,n)$C,
             real_trunc = clean5(ee,"trunc",edge,p,n)$C,
             shuf_raw   = crossprod(Zs)/n,
             shuf_trunc = clean5(es,"trunc",edge_s,p,n)$C)
  rbindlist(lapply(PW,function(pw){
    r <- lapply(CC,function(C) tryCatch(tomq(C,pw),error=function(z) c(q99=NA,q999=NA,mean=NA)))
    data.table(data=label,n=n,p=p,power=pw,
      real_trunc_q99=r$real_trunc["q99"], shuf_raw_q99=r$shuf_raw["q99"], shuf_trunc_q99=r$shuf_trunc["q99"],
      real_raw_q99=r$real_raw["q99"],
      ratio_truncVSshufraw   = r$real_trunc["q99"]/r$shuf_raw["q99"],
      diff_truncVSshufraw    = r$real_trunc["q99"]-r$shuf_raw["q99"],
      ratio_truncVSshuftrunc = r$real_trunc["q99"]/r$shuf_trunc["q99"],
      diff_truncVSshuftrunc  = r$real_trunc["q99"]-r$shuf_trunc["q99"],
      ratio_rawVSshufraw     = r$real_raw["q99"]/r$shuf_raw["q99"],
      real_trunc_q999=r$real_trunc["q999"], shuf_raw_q999=r$shuf_raw["q999"]) })) }

## ---- simulation ------------------------------------------------------------
SIM <- rbindlist(mclapply(1:6,function(i){ nn <- if(i<=3) 200L else 800L; r <- ((i-1)%%3)+1
  prof(gen3(nn,2000L,.30,20261216L+700000L+nn*10+r)$X,sprintf("sim_n%d_r%d",nn,r)) },mc.cores=min(nc,6)))
fwrite(SIM,"results/probe/tomratio_sim.csv")
cat("== simulation: TOM 99th percentile, real (MP-truncated) vs shuffled ==\n")
print(SIM[,.(power,data,real=round(real_trunc_q99,5),shuf_raw=round(shuf_raw_q99,5),
  ratio=round(ratio_truncVSshufraw,2),diff=round(diff_truncVSshufraw,5))][order(data,power)][data=="sim_n200_r1"])
cat("\n-- ratio (truncated real / raw shuffled), by power --\n")
print(dcast(SIM,power~data,value.var="ratio_truncVSshufraw")[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
cat("\n-- difference (truncated real - raw shuffled) --\n")
print(dcast(SIM,power~data,value.var="diff_truncVSshufraw")[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,3) else x)])
cat("\n-- power maximising ratio / difference, per dataset --\n")
print(SIM[,.(best_ratio_power=power[which.max(ratio_truncVSshufraw)],max_ratio=round(max(ratio_truncVSshufraw,na.rm=TRUE),2),
  best_diff_power=power[which.max(diff_truncVSshufraw)],max_diff=signif(max(diff_truncVSshufraw,na.rm=TRUE),3),
  best_ratio_power_trunc=power[which.max(ratio_truncVSshuftrunc)]),by=data])

## ---- TCGA ------------------------------------------------------------------
tc <- tryCatch({ s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
  e41 <- new.env(); eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]),envir=e41)
  s50 <- readLines("scripts/50_strategy.R")
  eval(parse(text=paste(s50[grep("^loadT <-",s50):(grep("^wg <- function",s50)-1)],collapse="\n")),envir=e41)
  e41$loadT },error=function(z){ cat("loadT unavailable:",conditionMessage(z),"\n"); NULL })
if(!is.null(tc)){
  A <- fread("results/auto/tcga33_auto4.csv")[arm=="default",.(type,N)][order(N)]
  pick <- A$type[unique(pmax(1,round(c(.1,.4,.7,1)*nrow(A))))]
  cat("\ncancers:",paste(pick,collapse=", "),"\n"); flush.console()
  TC <- rbindlist(mclapply(pick,function(t) tryCatch(prof(tc(t,2000),t),
    error=function(z) data.table(data=t,power=NA_integer_)),mc.cores=min(nc,4)),fill=TRUE)
  fwrite(TC,"results/probe/tomratio_tcga.csv")
  cat("\n== TCGA: ratio (truncated real / raw shuffled), by power ==\n")
  print(dcast(TC[!is.na(power)],power~data,value.var="ratio_truncVSshufraw")[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
  cat("\n-- difference --\n")
  print(dcast(TC[!is.na(power)],power~data,value.var="diff_truncVSshufraw")[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,3) else x)])
  cat("\n-- power maximising ratio / difference --\n")
  print(TC[!is.na(power),.(best_ratio_power=power[which.max(ratio_truncVSshufraw)],max_ratio=round(max(ratio_truncVSshufraw,na.rm=TRUE),2),
    best_diff_power=power[which.max(diff_truncVSshufraw)],max_diff=signif(max(diff_truncVSshufraw,na.rm=TRUE),3)),by=data])
}
cat("\ndone 117_tom_ratio\n")
