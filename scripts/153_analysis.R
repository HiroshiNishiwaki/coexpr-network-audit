# Analysis half of 151 and 152, rerun from saved files after a display bug (T masked). No rule changed.
setwd("."); s <- readLines("scripts/109_auto.R"); suppressMessages(eval(parse(text=s[1:(grep("^## ---- one run",s)-1)])))
FAM <- list(HNSC=c("GSE117973","GSE41613","GSE65858","HNSC"),BRCA=c("GSE20685","GSE21653","BRCA"),
  LUNG=c("GSE30219","GSE68465","LUAD","LUSC"),CRC=c("GSE39582","GSE87211","COAD","READ"))
F <- fread("results/denoise/faq51.csv"); B <- fread("results/denoise/merge51.csv")
w <- function(a,b){ k <- is.finite(a)&is.finite(b); a<-a[k]; b<-b[k]; sprintf("n=%d mean %.3f vs %.3f  median %.3f vs %.3f  W/T/L %d/%d/%d  p=%.3g",length(a),mean(a),mean(b),median(a),median(b),sum(a>b),sum(a==b),sum(a<b),suppressWarnings(wilcox.test(a,b,paired=TRUE)$p.value)) }
cat("\n== A secondary: J_faq ==\n"); m <- F[,.(J=if(all(is.na(J))) NA_real_ else median(J,na.rm=TRUE),ms=mean(ms),mu=mean(mu),gs=mean(grey_s),gu=mean(grey_u)),by=.(cohort,arm)]
print(m[,.(n=sum(is.finite(J)),J=median(J,na.rm=TRUE),ms=median(ms),mu=median(mu),grey_s=median(gs),grey_u=median(gu),le1=sum(ms<=1|mu<=1)),by=arm])
D <- dcast(m,cohort~arm,value.var="J"); k <- merge(D,fread("results/estimators/real51.csv")[est=="pearson",.(cohort,J_faq)],by="cohort"); cat("control max|J_faq diff|",max(abs(k$raw-k$J_faq),na.rm=TRUE),"\n")
cat("trunc vs raw:",w(D$trunc,D$raw),"\nrie vs raw:",w(D$rie,D$raw),"\n")
cat("\n== B ==\n"); b <- B[,lapply(.SD,mean,na.rm=TRUE),by=cohort,.SDcols=setdiff(names(B),c("cohort","mch"))]; b <- merge(b,fread("results/u1/u1_51.csv")[,.(cohort,w,lam1)],by="cohort")
print(summary(b[,-1])); cat("two-pole cohorts:",sum(is.finite(b$merge_opp)),"\nmerge_opp vs merge_same:",w(b$merge_opp,b$merge_same),"\nB2 split vs J:",w(b$J_split,b$J),"\nB2 split vs rand:",w(b$J_split,b$J_rand),"\n")
for(v in c("merge_opp","mixed_mod")) print(cor.test(b[[v]],b$J,method="spearman",exact=FALSE)[c("estimate","p.value")])
print(cor.test(b$J_split-b$J,b$w,method="spearman",exact=FALSE)[c("estimate","p.value")]); print(b[,.(n=.N,J=median(J,na.rm=TRUE),split=median(J_split,na.rm=TRUE),rand=median(J_rand,na.rm=TRUE),merge=median(merge_opp,na.rm=TRUE)),by=.(bipolar=w<.5)])
if(!nzchar(Sys.getenv("CO_ONLY"))){ cat("\n== A primary ==\n"); Q <- lapply(setNames(unlist(FAM),unlist(FAM)),function(cc) readRDS(sprintf("results/denoise/rds/%s.rds",cc)))
 for(cc in names(Q)) cat(cc,"p0",sapply(Q[[cc]],`[[`,"p0"),"nsig",sapply(Q[[cc]],`[[`,"nsig"),"\n")
 top <- function(S,keep) head(S$stab[gene%in%keep&score>0][order(-score)]$gene,20); sg <- function(S,keep,n) if(is.null(S$base)) character(0) else head(S$base[gene%in%keep][order(-kme)]$gene,n)
 O <- rbindlist(lapply(names(FAM),function(f) rbindlist(lapply(FAM[[f]],function(a) rbindlist(lapply(setdiff(FAM[[f]],a),function(bb){ keep <- intersect(Q[[a]]$raw$gn,Q[[bb]]$raw$gn); ref <- sg(Q[[bb]]$raw,keep,50); if(!length(ref)) return(NULL)
  h <- function(g) length(intersect(g,ref)); data.table(fam=f,a=a,b=bb,single=h(sg(Q[[a]]$raw,keep,20)),cont_raw=h(top(Q[[a]]$raw,keep)),cont_trunc=h(top(Q[[a]]$trunc,keep)),cont_rie=h(top(Q[[a]]$rie,keep))) }))))))
 fwrite(O,"results/denoise/overlap.csv"); o <- merge(O,fread("results/multiverse51/stability_overlap.csv")[,.(a,b,s0=single,c0=cont)],by=c("a","b")); cat("control mismatches: single",sum(o$single!=o$s0),"cont",sum(o$cont_raw!=o$c0),"rows",nrow(o),"\n")
 print(O[,lapply(.SD,mean),by=fam,.SDcols=4:7]); d <- O[,lapply(.SD,mean),by=a,.SDcols=4:7]
 for(t in list(O,d)){ cat("cont_raw vs single:",w(t$cont_raw,t$single),"\nPRIMARY trunc vs cont_raw:",w(t$cont_trunc,t$cont_raw),"\nrie vs cont_raw:",w(t$cont_rie,t$cont_raw),"\n trunc vs single:",w(t$cont_trunc,t$single),"\n-- donor level --\n") } }
cat("done\n")

cat("#### SC\n"); R <- fread("results/sc/sc_merge.csv")
O <- fread("results/sc/sc_fair.csv"); k <- merge(R,unique(O[mode=="faq",.(ds,ct,k,mch,J0=J)]),by=c("ds","ct","k","mch")); cat("control max diff",max(abs(k$J-k$J0),na.rm=TRUE),"rows",nrow(k),"\n")
b <- R[,lapply(.SD,mean,na.rm=TRUE),by=.(ds,ct,k),.SDcols=5:9]; b <- b[is.finite(J)]
print(b[,.(n=.N,J=median(J),split=median(J_split),rand=median(J_rand),opp=median(merge_opp,na.rm=TRUE),same=median(merge_same,na.rm=TRUE),p_split=wilcox.test(J_split,J,paired=TRUE,exact=FALSE)$p.value,p_rand=wilcox.test(J_split,J_rand,paired=TRUE,exact=FALSE)$p.value,up=sum(J_split>J)),by=k])
print(b[k==25],digits=3); print(b[k==25,.(d=mean(J_split-J),d_rand=mean(J_split-J_rand)),by=ds])
print(unique(O[,.(ds,ct,k,mode,mch,ps,pu,J)])[,.(ps=median(ps),pu=median(pu),J=median(J,na.rm=TRUE)),by=.(mode,k)][order(mode,k)]); cat("done\n")
