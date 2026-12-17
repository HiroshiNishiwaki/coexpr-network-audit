# Card 3: do multiverse-consensus pathways replicate better in an independent cohort
# of the same disease than the pathways from one WGCNA setting?
# Rules frozen in results/check/判定基準_NC本気3枚_計算前.md (card 3 + 追記1) before anything was computed.
# Uses only results/multiverse51/rds/*.rds and the MSigDB gmt files.
setwd(".")
suppressMessages({library(data.table); library(parallel)})
RD <- "results/multiverse51/rds"; dir.create("results/pathway",showWarnings=FALSE)
NTOP5 <- 5L; NREF <- 10L

FAM <- list(
  HNSC = c("GSE117973","GSE41613","GSE65858","HNSC"),
  BRCA = c("GSE20685","GSE21653","BRCA"),
  LUNG = c("GSE30219","GSE68465","LUAD","LUSC"),
  CRC  = c("GSE39582","GSE87211","COAD","READ"))

rdgmt <- function(p){ if(!file.exists(p)) return(NULL)
  g <- strsplit(readLines(p),"\t"); names(g) <- sapply(g,`[`,1); lapply(g,function(z) z[-(1:2)]) }
COL <- list(GOBP = rdgmt("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"),
            KEGG = rdgmt("data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"),
            Hallmark = rdgmt("data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"))

enr <- function(g,gn,HS){                      # returns named FDR vector for sets with FDR<0.05
  if(!length(g)||!length(HS)) return(numeric(0))
  U <- length(gn); ng <- length(g)
  q  <- sapply(HS,function(h) length(intersect(g,h))); nh <- sapply(HS,length)
  pv <- ifelse(q==0,1,phyper(q-1,nh,U-nh,ng,lower.tail=FALSE))
  fd <- p.adjust(pv,"BH"); fd <- fd[fd < .05]; sort(fd) }

cohort_sets <- function(co){
  z <- readRDS(sprintf("%s/%s.rds",RD,co)); gn <- z$gn; G <- as.data.table(z$G)
  ib <- which(G$type=="signed" & G$mch==.45 & G$dp==0L)[1]
  US <- lapply(seq_len(ncol(z$L)),function(i) if(!length(z$sig[[i]])) character(0) else gn[z$L[,i] %in% z$sig[[i]]])
  out <- list()
  for(cn in names(COL)){ cl <- COL[[cn]]; if(is.null(cl)) next
    HS <- lapply(cl,function(s) intersect(s,gn)); HS <- HS[sapply(HS,length)>=5]
    E <- lapply(US,function(g) enr(g,gn,HS))
    top5 <- lapply(E,function(e) names(e)[seq_len(min(NTOP5,length(e)))])
    allset <- unique(unlist(top5))
    cons <- character(0)
    if(length(allset)){
      cnt <- sapply(allset,function(s) sum(sapply(top5,function(t) s %in% t)))
      bq  <- sapply(allset,function(s){ v <- sapply(E,function(e) if(s %in% names(e)) e[[s]] else NA_real_)
                                        if(all(is.na(v))) 1 else min(v,na.rm=TRUE) })
      o <- order(-cnt, bq, allset)                        # tie-break frozen in 追記1
      cons <- allset[o][seq_len(min(NTOP5,length(allset)))]
      hard <- allset[cnt>=9L]; hard <- hard[order(bq[match(hard,allset)])]
      hard <- hard[seq_len(min(NTOP5,length(hard)))]
    } else hard <- character(0)
    out[[cn]] <- list(single=top5[[ib]], cons=cons, hard=hard[!is.na(hard)],
                      ref=names(E[[ib]])[seq_len(min(NREF,length(E[[ib]])))]) }
  out }

CO <- unique(unlist(FAM))
cat("cohorts:",length(CO),"\n"); flush.console()
SETS <- mclapply(CO,function(co) tryCatch(cohort_sets(co),error=function(e) NULL),mc.cores=8,mc.preschedule=FALSE)
names(SETS) <- CO
cat("loaded:",sum(!sapply(SETS,is.null)),"\n")

OUT <- list()
for(f in names(FAM)){ cos <- intersect(FAM[[f]],CO)
  for(a in cos) for(b in cos) if(a!=b){ if(is.null(SETS[[a]])||is.null(SETS[[b]])) next
    for(cn in names(COL)){ A <- SETS[[a]][[cn]]; B <- SETS[[b]][[cn]]; if(is.null(A)||is.null(B)) next
      if(!length(B$ref) || (!length(A$single) && !length(A$cons))){
        OUT[[length(OUT)+1L]] <- data.table(fam=f,a=a,b=b,coll=cn,usable=FALSE,
          single=NA_integer_,cons=NA_integer_,hard=NA_integer_,nref=length(B$ref)); next }
      OUT[[length(OUT)+1L]] <- data.table(fam=f,a=a,b=b,coll=cn,usable=TRUE,
        single=length(intersect(A$single,B$ref)), cons=length(intersect(A$cons,B$ref)),
        hard=length(intersect(A$hard,B$ref)),
        n_single=length(A$single),n_cons=length(A$cons),n_hard=length(A$hard),nref=length(B$ref)) } }}
O <- rbindlist(OUT,fill=TRUE)
fwrite(O,"results/pathway/consensus_pathway.csv")

cat("\n===== CARD 3 : consensus pathways vs one setting =====\n")
for(cn in names(COL)){ V <- O[coll==cn & usable==TRUE]
  cat("\n--",cn,": usable pairs",nrow(V),"of",O[coll==cn,.N],"--\n")
  if(!nrow(V)) next
  print(V[,.(pairs=.N,single=round(mean(single),2),consensus=round(mean(cons),2),hard=round(mean(hard),2)),by=fam])
  cat("median overlap with the independent cohort's top-10 :  single",median(V$single),
      " consensus",median(V$cons)," hard",median(V$hard),"\n")
  w <- tryCatch(wilcox.test(V$cons,V$single,paired=TRUE),error=function(e) NULL)
  cat(if(cn=="GOBP") "PRIMARY " else "secondary ","consensus vs single : p =",
      if(is.null(w)) NA else signif(w$p.value,3),
      " wins",sum(V$cons>V$single),"/ ties",sum(V$cons==V$single),"/ losses",sum(V$cons<V$single),"\n")
  wh <- tryCatch(wilcox.test(V$hard,V$single,paired=TRUE),error=function(e) NULL)
  cat("  reference hard 9/12 vs single : p =",if(is.null(wh)) NA else signif(wh$p.value,3),"\n") }
cat("\n(primary verdict: GO:BP, p<0.05 and median higher -> the filter keeps replicating pathways;\n",
    " otherwise state plainly that the solution did not win at the pathway level)\n")
cat("\ndone\n")
