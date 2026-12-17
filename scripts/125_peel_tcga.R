# Idea E on real data, part 1: TCGA 33 cancers, fixed prescription vs iterative peeling (residual).
setwd(".")
s13 <- readLines("scripts/113_tcga_auto.R")
eval(parse(text=paste(s13[1:(grep("^one <- function",s13)-1)],collapse="\n")))
source("scripts/peel_core.R")
PW <- 12L; MCH <- .45
ty <- c("HNSC",readLines("data/types.txt"))

one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X)
  pats <- rownames(X); CT <<- t
  e <- eig(X); sv <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(sv$Z,5))
  Ct <- clean(e,"trunc",edge)$C
  lp <- mmerge(cut0(Ct,X,PW),X,MCH)
  py <- pk_peel(X,cut0,mmerge,PW,MCH,"Y")
  arms <- list(prescription=list(l=lp,rounds=1L),peel_residual=list(l=py$l,rounds=py$rounds))
  tr <- if(is.null(py$trace)) data.table() else cbind(type=t,py$trace)
  res <- rbindlist(lapply(names(arms),function(a){ z <- arms[[a]]; cx <- coxq(z$l,X,pats)
    v <- permnull(z$l,X,pats,NPERM)
    data.table(type=t,N=N,arm=a,rounds=z$rounds,modules=nm(z$l),genes=sum(z$l>0),
      n_prog=if(is.null(cx)) 0L else sum(cx$q<.05),
      best_q=if(is.null(cx)) NA_real_ else min(cx$q,na.rm=TRUE),
      perm_mean=mean(v),perm_fpr=mean(v>0),edge=edge) }),fill=TRUE)
  list(res=res,tr=tr) }

cat("cancers:",length(ty),"\n"); flush.console()
L <- mclapply(ty,function(t) tryCatch(one(t),error=function(e)
  list(res=data.table(type=t,arm="ERR",err=conditionMessage(e)),tr=data.table())),
  mc.cores=6,mc.preschedule=FALSE)
R <- rbindlist(lapply(L,`[[`,"res"),fill=TRUE); TR <- rbindlist(lapply(L,`[[`,"tr"),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/peel/tcga33_peel.csv"); if(nrow(TR)) fwrite(TR,"results/peel/tcga33_peel_rounds.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(type,err)])
D <- R[is.na(err)]
cat("\n== TCGA 33 cancers: prescription vs iterative peeling ==\n")
print(D[,.(cancers=.N,modules=round(mean(modules),2),genes=round(mean(genes)),
  rounds=round(mean(rounds),2),prog_modules=sum(n_prog),
  cancers_with_hit=sum(n_prog>0),perm_fpr=round(mean(perm_fpr),4)),by=arm])
cat("\n== per cancer ==\n")
print(dcast(D,type+N~arm,value.var=c("modules","n_prog","rounds"))[order(-N)])
a <- D[arm=="peel_residual"]; b <- D[arm=="prescription"]
m <- merge(a[,.(type,ma=modules,pa=n_prog)],b[,.(type,mb=modules,pb=n_prog)],by="type")
cat("\nmodules  peel",round(mean(m$ma),2)," vs prescription",round(mean(m$mb),2),
    " paired p=",signif(wilcox.test(m$ma,m$mb,paired=TRUE)$p.value,3),"\n")
cat("prognostic modules  peel",sum(m$pa)," vs prescription",sum(m$pb),
    " cancers where peel finds more:",sum(m$pa>m$pb)," fewer:",sum(m$pa<m$pb),"\n")
if(nrow(TR)) { cat("\n== rounds: how many genes each round adds ==\n")
  print(TR[,.(cancers=.N,p_in=round(mean(p_in)),modules=round(mean(modules),2),
    new_genes=round(mean(new_genes),1)),by=round][order(round)]) }
