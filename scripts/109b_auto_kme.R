# Development run, part 2: adds the kME non-degradation merge rule (M-D).
# Same seeds as job 9094591 so the arms are directly paired. Rules: 判定基準_自動規則_計算前.md 追記1(b).
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))   # helpers, power rules, cut0, merge_mp/gap/sil

## ---- M-D : merge a pair only if the mean kME does not get worse ------------
kme_mean <- function(idx,X){ sv <- svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
  r <- as.numeric(cor(X[,idx,drop=FALSE],sv)); if(mean(r)<0) r <- -r; mean(r) }
merge_kme <- function(l,X){ l <- as.integer(l)
  for(pass in 1:20){ ks <- setdiff(sort(unique(l)),0); if(length(ks)<2) break
    M <- MEs(l,X); R <- abs(cor(M)); diag(R) <- 0
    pr <- which(upper.tri(R),arr.ind=TRUE); pr <- pr[order(-R[upper.tri(R)]),,drop=FALSE]
    did <- FALSE
    for(z in seq_len(nrow(pr))){ a <- ks[pr[z,1]]; b <- ks[pr[z,2]]
      ia <- which(l==a); ib <- which(l==b)
      before <- (length(ia)*kme_mean(ia,X)+length(ib)*kme_mean(ib,X))/(length(ia)+length(ib))
      after  <- kme_mean(c(ia,ib),X)
      if(after >= before){ l[l==b] <- a; did <- TRUE; break } }
    if(!did) break }
  l }

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); s95 <- nullq(Z)
  Ct <- clean(ee,"trunc",edge,p,N)$C
  PA <- p_snr(Ct,s95,.05); l0 <- cut0(Ct,X,PA)
  out <- list(cbind(data.table(arm="auto_AD",power=PA,mch=NA_real_),ev2(merge_kme(l0,X),truth)),
              cbind(data.table(arm="auto_AC",power=PA,mch=NA_real_),ev2(merge_mp(l0,X,Z),truth)),
              cbind(data.table(arm="premerge",power=PA,mch=0),ev2(l0,truth)))
  rbindlist(out,fill=TRUE) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:25L); G[,seed:=20261215L+900000L+.I]; G <- G[order(-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),
  error=function(z) cbind(G[i],arm="ALL",err=conditionMessage(z))),mc.cores=nc,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/sim/sim5_auto_kme.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.N,by=.(arm,err)])
D <- R[is.na(err)]
cat("\n== development arms (same seeds as job 9094591) ==\n")
print(D[,.(runs=.N,ARI=round(mean(ari),4),jac_small=round(mean(jac_small),4),det=round(mean(detected),3),
  false_mod=round(mean(false_modules),3),mods=round(mean(modules),2),power=round(mean(power),2)),by=arm][order(-ARI)])
cat("\n== by condition (ARI) ==\n"); print(dcast(D[,.(ARI=round(mean(ari),3)),by=.(arm,n,rho)],arm~n+rho,value.var="ARI"))
cat("\ndone 109b_auto_kme\n")
