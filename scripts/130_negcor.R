# Does the unsigned cliff at power 6 survive when modules contain anti-correlated genes?
# The P* measurement in 127 used a positive-only generator; this is the stated limitation.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
s127 <- readLines("scripts/127_unsigned.R")
eval(parse(text=paste(s127[grep("^adj <- function",s127):(grep("^one <- function",s127)-1)],collapse="\n")))
dir.create("results/method",showWarnings=FALSE)
REP <- 5L; PWS <- c(1:18,20L,24L); MCHS <- c(.25,.45)

## gen5: same sizes and rho as gen3, but a fraction FNEG of each module's genes is anti-correlated
## with the rest of its module (one latent factor, loadings of both signs).
gen5 <- function(n,p,rho,seed,FNEG=.4){ set.seed(seed)
  sz <- round(SIZES*p/2000); sz <- sz[sz>=10]
  X <- matrix(rnorm(n*p),n,p); truth <- integer(p); st <- 0L
  for(k in seq_along(sz)){ m <- sz[k]; idx <- st+seq_len(m); st <- st+m
    f <- rnorm(n); sgn <- rep(1,m); sgn[seq_len(max(1,round(FNEG*m)))] <- -1
    rv <- runif(m,rho*.5,rho*1.5)
    for(j in seq_along(idx)) X[,idx[j]] <- sqrt(rv[j])*sgn[j]*f + sqrt(1-rv[j])*X[,idx[j]]
    truth[idx] <- k }
  list(X=X,truth=truth,sz=sz) }

one <- function(q){ g <- gen5(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5))
  Cs <- list(raw=clean(ee,"raw",edge,p,N)$C, trunc=clean(ee,"trunc",edge,p,N)$C)
  out <- list()
  for(ty in c("signed","unsigned","hybrid")) for(ar in names(Cs)) for(P in PWS){
    l0 <- tryCatch(cut_t(Cs[[ar]],X,P,ty),error=function(z) NULL); if(is.null(l0)) next
    for(mc in MCHS) out[[length(out)+1L]] <- cbind(data.table(type=ty,matrix=ar,power=P,mch=mc),
      ev2(mmerge(l0,X,mc),truth)) }
  rbindlist(out,fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]
cat("anti-correlated generator (40% of each module's genes carry a negative loading)\n")
cat("runs:",nrow(G),"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],type="ALL",err=conditionMessage(z))),mc.cores=min(nc,10),mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/method/netype_sweep_neg.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(type,err)])
D <- R[is.na(err)]
for(mc in MCHS){ cat("\n================ mergeCutHeight",mc,"================\n")
  W <- D[mch==mc,.(ari=mean(ari),jac=mean(jac_small)),by=.(type,matrix,power)]
  print(dcast(W,power~type+matrix,value.var="ari"))
  cat("\n-- cliff boundary P* (raw, ARI < 50% of that type's best raw ARI) --\n")
  for(ty in c("signed","unsigned","hybrid")){ z <- W[type==ty & matrix=="raw"][order(power)]
    best <- max(z$ari); bad <- z$power[z$ari<best/2]
    ps <- if(length(bad)) min(bad[bad>=z$power[which.max(z$ari)]]) else NA_integer_
    cat(sprintf("%-9s best ARI %.3f at power %d ; P* = %s\n",ty,best,z$power[which.max(z$ari)],
      ifelse(is.na(ps),"none in range",ps))) } }
cat("\nCompare with the positive-only generator (127): signed 14, unsigned 6, hybrid 6.\n")
