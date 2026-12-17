# Post hoc: exact within-dataset permutation for the frozen formula vs J_net at type-appropriate powers.
suppressMessages(library(data.table)); s <- readLines("scripts/143_block_perm.R"); eval(parse(text=s[grep("^perms",s)]))
R <- unique(fread("results/sc/sc_fair.csv")[,.(ds,ct,k,mode,mch,J)])[,.(J=if(all(is.na(J))) NA_real_ else median(J,na.rm=TRUE)),by=.(ds,ct,k,mode)]
R <- merge(R,fread("results/sc/predictions.csv")[,.(ds,ct,k,Jhat2)],by=c("ds","ct","k"))[is.finite(J)]
for(m in c("faq","own")) for(kk in c(10,25,50)){ u <- R[mode==m&k==kk][order(ds)]; ix <- split(seq_len(nrow(u)),u$ds); P <- lapply(ix,perms); g <- as.matrix(expand.grid(lapply(P,seq_along)))
  f <- function(y) cor(u$Jhat2,y,method="spearman"); o <- f(u$J); st <- apply(g,1,function(r){ j <- integer(nrow(u)); for(d in seq_along(ix)) j[ix[[d]]] <- P[[d]][[r[d]]]; f(u$J[j]) })
  lo <- sapply(unique(u$ds),function(d) cor(u[ds!=d]$Jhat2,u[ds!=d]$J,method="spearman"))
  cat(m,"k",kk,"n",nrow(u),"rho",round(o,3),"within-dataset p one-sided",signif(mean(st>=o-1e-12),3),"two-sided",signif(mean(abs(st)>=abs(o)-1e-12),3),"leave-one-dataset-out",paste(round(range(lo),2),collapse="-"),"MAE",round(mean(abs(u$Jhat2-u$J)),3),"agree<0.5",round(mean((u$Jhat2<.5)==(u$J<.5)),2),"\n") }
