.libPaths(c("./Rlib",.libPaths())); setwd("."); library(data.table)
f <- list.files("results","_full.rds$",full.names=TRUE); o <- rbindlist(lapply(f,function(x){ r <- readRDS(x); L <- r$full$lab
 fwrite(data.table(gene=r$genes,as.data.table(L)),sprintf("results/%s_modules.csv",r$type))
 rbindlist(lapply(names(L),function(m) data.table(type=r$type,n=r$n,method=m,modules=length(setdiff(unique(L[[m]]),0)),assigned=mean(L[[m]]>0),largest=max(c(0,table(L[[m]][L[[m]]>0]))),K=r$full$K,edge=r$full$edge,perm_max=max(r$perm_max),power=r$full$power,fit=r$full$fit,covars=paste(r$covars,collapse="+")))) })); fwrite(o,"results/modules_full.csv")
