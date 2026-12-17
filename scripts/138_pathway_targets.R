# Idea 1: does switching the network type replace the TOP PATHWAYS a paper would report?
# Idea 3: do continuous-consensus hubs recover more known disease genes / drug targets?
# Rules frozen in results/check/判定基準_結論反転と既知遺伝子_計算前.md before anything was computed.
# Uses only results/multiverse51/rds/*.rds, MSigDB gmt files and the Open Targets lists already fetched.
setwd(".")
suppressMessages({library(data.table); library(parallel)})
RD <- "results/multiverse51/rds"; OT <- "data/opentargets"
dir.create("results/pathway",showWarnings=FALSE)
NHUB <- 20L; NTOP3 <- 3L

EXCL <- c("GSE193677","GSE141910")      # no disease label / Ensembl ids : frozen before computing
CO <- setdiff(sub("\\.rds$","",list.files(RD,pattern="\\.rds$")), EXCL)
cat("cohorts:",length(CO),"  excluded:",paste(EXCL,collapse=","),"\n")

rdgmt <- function(p){ if(!file.exists(p)) return(NULL)
  g <- strsplit(readLines(p),"\t"); names(g) <- sapply(g,`[`,1); lapply(g,function(z) z[-(1:2)]) }
COL <- list(
  Hallmark = rdgmt("data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"),
  KEGG     = rdgmt("data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"),
  GOBP     = rdgmt("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"))
for(k in names(COL)) cat(k,":",if(is.null(COL[[k]])) "NOT AVAILABLE" else length(COL[[k]]),"sets\n")
COL <- COL[!sapply(COL,is.null)]

top3 <- function(g,gn,HS){                      # HS already restricted to the cohort's background
  if(!length(g)||!length(HS)) return(character(0))
  U <- length(gn); ng <- length(g)
  q  <- sapply(HS,function(h) length(intersect(g,h)))
  nh <- sapply(HS,length)
  pv <- ifelse(q==0, 1, phyper(q-1,nh,U-nh,ng,lower.tail=FALSE))
  fd <- p.adjust(pv,"BH"); o <- order(fd,pv)
  nmo <- names(HS)[o]; fo <- fd[o]
  nmo[fo < .05][seq_len(min(NTOP3,sum(fo < .05)))] }

jac <- function(a,b) if(!length(a)&&!length(b)) NA_real_ else length(intersect(a,b))/length(union(a,b))

## ---------------------------------------------------------------- idea 1
one1 <- function(co){ z <- readRDS(sprintf("%s/%s.rds",RD,co)); gn <- z$gn; G <- as.data.table(z$G)
  HSl <- lapply(COL,function(cl){ h <- lapply(cl,function(s) intersect(s,gn)); h[sapply(h,length)>=5] })
  US <- lapply(seq_len(ncol(z$L)),function(i) if(!length(z$sig[[i]])) character(0) else gn[z$L[,i] %in% z$sig[[i]]])
  TP <- lapply(names(HSl),function(cn) lapply(US,function(g) top3(g,gn,HSl[[cn]])))
  names(TP) <- names(HSl)
  out <- list()
  for(i in 1:nrow(G)) for(j in 1:nrow(G)) if(i<j){ a <- G[i]; b <- G[j]
    ax <- if(a$type!=b$type && a$mch==b$mch && a$dp==b$dp) "type"
     else if(a$mch!=b$mch && a$type==b$type && a$dp==b$dp) "mch"
     else if(a$type==b$type && a$mch==b$mch && abs(a$dp-b$dp)==4) "power" else NA
    if(is.na(ax)) next
    for(cn in names(TP)){ x <- TP[[cn]][[i]]; y <- TP[[cn]][[j]]
      if(!length(x)&&!length(y)) { out[[length(out)+1L]] <- data.table(cohort=co,src=z$src,coll=cn,axis=ax,
          both_empty=TRUE,top1_change=NA_integer_,top3_jacc=NA_real_,nx=0L,ny=0L); next }
      out[[length(out)+1L]] <- data.table(cohort=co,src=z$src,coll=cn,axis=ax,both_empty=FALSE,
        top1_change=as.integer(!(length(x)&&length(y)&&x[1]==y[1])),
        top3_jacc=jac(x,y), nx=length(x), ny=length(y)) } }
  rbindlist(out) }

cat("\n== idea 1: pathway-level conclusions ==\n"); flush.console()
P1 <- rbindlist(mclapply(CO,function(co){ cat(".",sep=""); flush.console()
  tryCatch(one1(co),error=function(e) data.table(cohort=co,coll=NA,axis=NA,note=conditionMessage(e)))
},mc.cores=8,mc.preschedule=FALSE),fill=TRUE)
cat("\n"); fwrite(P1,"results/pathway/pathway_pairs.csv")
if("note" %in% names(P1) && P1[!is.na(note),.N]) print(P1[!is.na(note),.(cohort,note)])

PC <- P1[both_empty==FALSE, .(pairs=.N, top1_change=mean(top1_change), top3_jacc=mean(top3_jacc,na.rm=TRUE)),
         by=.(cohort,src,coll,axis)]
fwrite(PC,"results/pathway/pathway_cohort.csv")
cat("\nPRIMARY (idea 1): Hallmark, type axis, cohort-level fraction of pairs whose TOP-1 pathway changes\n")
h <- PC[coll=="Hallmark" & axis=="type"]
cat("  cohorts with a usable comparison:",nrow(h),"of",length(CO),"\n")
cat("  MEDIAN top1_change =",round(median(h$top1_change),4),
    "   mean =",round(mean(h$top1_change),4),"\n")
cat("  >=0.5 -> the first reported pathway flips in most cohorts ; 0.2-0.5 -> partial ; <0.2 -> robust (idea 1 fails)\n")
cat("\nall collections x axes (cohort-level medians):\n")
print(dcast(PC[,.(top1=round(median(top1_change),3),j3=round(median(top3_jacc,na.rm=TRUE),3),n=.N),
             by=.(coll,axis)], coll~axis, value.var=c("top1","j3","n")))
cat("\nby source, Hallmark/type:\n")
print(PC[coll=="Hallmark"&axis=="type",.(cohorts=.N,top1=round(median(top1_change),3),
        j3=round(median(top3_jacc,na.rm=TRUE),3)),by=src])
cat("\npairs where BOTH settings had no enriched set (excluded from the denominator):",
    P1[both_empty==TRUE,.N],"of",nrow(P1),"\n")

## ---------------------------------------------------------------- idea 3
cat("\n== idea 3: known disease genes / drug targets ==\n")
man <- fread(sprintf("%s/manifest.tsv",OT))
one3 <- function(co){ z <- readRDS(sprintf("%s/%s.rds",RD,co))
  f <- sprintf("%s/%s.tsv",OT,co); if(!file.exists(f)) return(data.table(cohort=co,note="no target list"))
  tg <- fread(f); gn <- z$gn
  st <- as.data.table(z$stab)
  hsingle <- if(is.null(z$base)) character(0) else head(as.data.table(z$base)[order(-kme)]$gene,NHUB)
  hcont   <- head(st[score>0][order(-score)]$gene, NHUB)
  hhard   <- head(st[cnt>=9L][order(-kme_med)]$gene, NHUB)
  sc <- setNames(tg$score,tg$gene)
  hit <- function(h) sum(h %in% tg$gene)
  ssum <- function(h){ v <- sc[h]; sum(v[!is.na(v)]) }
  data.table(cohort=co,src=z$src,n_pool=sum(gn %in% tg$gene),
    n_single=length(hsingle),n_cont=length(hcont),n_hard=length(hhard),
    hit_single=hit(hsingle),hit_cont=hit(hcont),hit_hard=hit(hhard),
    sc_single=ssum(hsingle),sc_cont=ssum(hcont),sc_hard=ssum(hhard),note=NA_character_) }
T3 <- rbindlist(lapply(CO,one3),fill=TRUE)
fwrite(T3,"results/pathway/targets.csv")
ok <- T3[!is.na(src) & n_single>0 & n_cont>0]
cat("cohorts with both hub sets:",nrow(ok),"of",length(CO),
    "  (single missing:",T3[is.na(src)|n_single==0,.N]," continuous missing:",T3[is.na(src)|n_cont==0,.N],")\n")
cat("median known-gene hits out of 20 :  single",median(ok$hit_single),
    "  continuous",median(ok$hit_cont),"  hard 9/12",median(ok$hit_hard),"\n")
cat("mean   :  single",round(mean(ok$hit_single),2),"  continuous",round(mean(ok$hit_cont),2),
    "  hard",round(mean(ok$hit_hard),2),"\n")
w <- tryCatch(wilcox.test(ok$hit_cont,ok$hit_single,paired=TRUE),error=function(e) NULL)
cat("PRIMARY (idea 3) continuous vs single, paired Wilcoxon : p =",
    if(is.null(w)) NA else signif(w$p.value,3),
    "  wins",sum(ok$hit_cont>ok$hit_single),"/ ties",sum(ok$hit_cont==ok$hit_single),
    "/ losses",sum(ok$hit_cont<ok$hit_single),"\n")
ws <- tryCatch(wilcox.test(ok$sc_cont,ok$sc_single,paired=TRUE),error=function(e) NULL)
cat("SECONDARY association-score sum : p =",if(is.null(ws)) NA else signif(ws$p.value,3),
    "  median single",round(median(ok$sc_single),2)," continuous",round(median(ok$sc_cont),2),"\n")
okh <- ok[n_hard>0]
wh <- tryCatch(wilcox.test(okh$hit_hard,okh$hit_single,paired=TRUE),error=function(e) NULL)
cat("reference only (hard 9/12 vs single, n =",nrow(okh),") : p =",if(is.null(wh)) NA else signif(wh$p.value,3),"\n")
cat("\nby source:\n")
print(ok[,.(cohorts=.N,single=round(mean(hit_single),2),cont=round(mean(hit_cont),2)),by=src])
cat("\ndone\n")
