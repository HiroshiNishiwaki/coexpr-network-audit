# Post hoc: split "top-1 changed" into "vanished" (one side has no FDR<0.05 set) and "replaced" (both sides have one).
suppressMessages(library(data.table)); options(width=170)
B <- fread("results/pathway/pathway_pairs.csv")[both_empty==FALSE][,`:=`(u=cohort,one=xor(nx==0,ny==0),d="bulk")]
S <- fread("results/sc/sc_pathway_pairs.csv")[both_empty==FALSE][,`:=`(u=paste(ds,ct),one=one_empty,d=paste0("sc_k",k))]
A <- rbind(B[,.(d,u,coll,axis,one,top1_change,top3_jacc)],S[,.(d,u,coll,axis,one,top1_change,top3_jacc)])
R <- A[axis=="type",.(pairs=.N,changed=sum(top1_change),vanished=sum(one),both=sum(!one),replaced=sum(!one&top1_change==1),
  units_both=uniqueN(u[!one])),by=.(d,coll)]
R[,`:=`(vanished_pct=round(100*vanished/pairs),replaced_among_both=round(100*replaced/both))]
m <- A[axis=="type"&one==FALSE,.(x=mean(top1_change),j=mean(top3_jacc)),by=.(d,coll,u)][,.(unit_median_both=round(median(x),3),j3_both=round(median(j),3)),by=.(d,coll)]
print(merge(R,m,by=c("d","coll"),all=TRUE)); fwrite(merge(R,m,by=c("d","coll"),all=TRUE),"results/pathway/flip_decomposition.csv")
z <- rbindlist(lapply(list.files("results/sc/rds",full.names=TRUE),function(f){ r <- readRDS(f); G <- as.data.table(r$G)
 G[,.(type,k=r$k,nmod=apply(r$L,2,function(l) uniqueN(l[l>0])),big=apply(r$L,2,function(l) if(any(l>0)) max(table(l[l>0])) else 0L))] }))
print(z[,.(settings=.N,modules=median(nmod),none=sum(nmod==0),largest=median(big)),by=.(k,type)][order(k,type)])
