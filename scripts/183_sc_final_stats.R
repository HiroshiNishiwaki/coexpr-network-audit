# Final single-cell comparison summary. Rules: 判定基準_単一細胞最終比較_計算前.md
library(data.table); options(width=210)
R <- rbindlist(lapply(list.files("results/truth/sc_final","csv$",full.names=TRUE),fread),fill=TRUE); fwrite(R,"results/truth/sc_final_all.csv"); md <- function(x) if(all(is.na(x))) NA_real_ else median(x,na.rm=TRUE); mn <- function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
U <- unique(R[,.(ds,ct,keep,ndon,mpool,mdon)]); cat("datasets",uniqueN(U$ds),"units",nrow(U),"| cells kept by donor rule: median",round(median(U$keep),2),"min",round(min(U$keep),2),"| donor-metacell usable units",sum(U$mdon>=40),"| metacells pooled/donor median",median(U$mpool),median(U$mdon),"\n")
K <- c("ds","ct","truth","axis"); Z <- merge(R[me!="base"],R[me=="base"],by=K,suffixes=c("",".0")); rt <- function(a,b) fifelse(b>0,a/b,NA_real_)
Z[,`:=`(rsig=rt(sig,sig.0),rtop=rt(top20,top20.0),dJ=J-J.0,dARI=ARI-ARI.0,dnet=net-net.0)]; v <- c("rsig","rtop","dJ","dARI","dnet","J","J.0","ARI","ARI.0","top20","top20.0","top20n","top20n.0","net","net.0","nmod","nmod.0"); P <- Z[,lapply(.SD,mn),by=.(truth,axis,me,ds),.SDcols=v]; fwrite(P,"results/truth/sc_final_paired.csv")
wp <- function(x){ x <- x[!is.na(x)&x!=0]; if(length(x)<5) NA_real_ else suppressWarnings(wilcox.test(x)$p.value) }
S <- P[,c(list(nds=.N,nsig=sum(!is.na(rsig)),line=mn(c(md(rsig),md(rtop))),p_top=wp(top20-top20.0),p_net=wp(dnet)),lapply(.SD,md)),by=.(truth,axis,me),.SDcols=v]
print(S[order(truth,axis,me)],digits=2,nrows=200)
C <- merge(S[truth=="chip",.(axis,me,line,dnet)],S[truth=="perturb",.(axis,me,dnetP=dnet)],by=c("axis","me")); C[,pass:=line<=.85&dnet>=0&dnetP>=0]; cat("\n== line ==\n"); print(C[order(axis,line)],digits=2,nrows=99)
B <- R[me%in%c("base","donL")&truth=="chip",lapply(.SD,mn),by=.(me,axis,ds),.SDcols=c("top20","top20n")]; cat("\n== top20 vs random truth (own level) ==\n"); print(B[,.(top20=md(top20),rand=md(top20n),p=wp(top20-top20n),n=.N),by=.(me,axis)][order(me,axis)],digits=2)
