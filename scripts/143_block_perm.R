# Post hoc: exact within-dataset permutation test for card 1 (units are not independent across only 4 datasets).
suppressMessages(library(data.table)); R <- fread("results/sc/sc_results.csv")[is.finite(J_type)]
perms <- function(v) if(length(v)<=1) list(v) else do.call(c,lapply(seq_along(v),function(i) lapply(perms(v[-i]),function(p) c(v[i],p))))
for(kk in c(10,25,50)){ u <- R[k==kk][order(ds)]; ix <- split(seq_len(nrow(u)),u$ds); P <- lapply(ix,perms)
  g <- as.matrix(expand.grid(lapply(P,seq_along))); f <- function(a,b) cor(a,b,method="spearman")
  for(v in c("Jhat2","Jhat1")){ o <- f(u[[v]],u$J_type)
    s <- apply(g,1,function(r){ j <- integer(nrow(u)); for(d in seq_along(ix)) j[ix[[d]]] <- P[[d]][[r[d]]]; f(u[[v]],u$J_type[j]) })
    w <- sapply(ix,function(i) f(u[[v]][i],u$J_type[i]))
    cat("k",kk,v,"rho",round(o,3)," exact within-dataset p(one-sided)",signif(mean(s>=o-1e-12),3)," two-sided",signif(mean(abs(s)>=abs(o)-1e-12),3)," perms",length(s)," within rho:",paste(names(w),round(w,2),collapse=" "),"\n") } }
