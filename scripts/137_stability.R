# Strengthening 4: does the perturbation-stability filter beat a single WGCNA setting
# on independent cohorts of the same disease?
# Rules frozen in results/check/判定基準_NC強化4点_計算前.md (追記1-3) before anything was computed.
# Reads only the RDS written by scripts/136_multiverse51.R.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
s97 <- readLines("scripts/97_geo2_run.R")
eval(parse(text=paste(s97[1:(grep("^scores <- function",s97)-1)],collapse="\n")))   # ldg, ldgse, cx1
s13 <- readLines("scripts/113_tcga_auto.R")
e13 <- new.env(); eval(parse(text=paste(s13[1:(grep("^## ---- the frozen rule",s13)-1)],collapse="\n")),e13)
source("scripts/hung_core.R")
NTOP <- 2000L; NHUB <- 20L; NREF <- 50L
RD <- "results/multiverse51/rds"

FAM <- list(
  HNSC = c("GSE117973","GSE41613","GSE65858","HNSC"),
  BRCA = c("GSE20685","GSE21653","BRCA"),
  LUNG = c("GSE30219","GSE68465","LUAD","LUSC"),
  CRC  = c("GSE39582","GSE87211","COAD","READ"))

prep_mat <- function(M,cpm){ storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(cpm && max(M,na.rm=TRUE) > 100){ lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }
TY <- c("HNSC",readLines("data/types.txt"))
getco <- function(nm){
  if(nm %in% TY){ X <- e13$loadT(nm,NTOP); list(X=X,kind="cox_tcga",pats=rownames(X)) }
  else { z <- if(nm=="GSE65858") ldgse() else ldg(nm); list(X=prep_mat(z$M,FALSE),kind="cox_geo",C=z$C) } }

RR <- list(); for(f in names(FAM)) for(co in FAM[[f]]){
  p <- sprintf("%s/%s.rds",RD,co); if(file.exists(p)) RR[[co]] <- readRDS(p) }
cat("loaded RDS:",length(RR),"of",length(unlist(FAM)),"\n")
miss <- setdiff(unlist(FAM),names(RR)); if(length(miss)) cat("missing:",paste(miss,collapse=","),"\n")

## ---- the three gene sets ---------------------------------------------------
sel_single <- function(z,keep,n){ if(is.null(z$base)) return(character(0))
  b <- z$base[gene %in% keep][order(-kme)]; head(b$gene,n) }
sel_stable9 <- function(z,keep,n){ s <- z$stab[cnt>=9L & gene %in% keep][order(-kme_med)]; head(s$gene,n) }
sel_cont <- function(z,keep,n){ s <- z$stab[gene %in% keep & score>0][order(-score)]; head(s$gene,n) }

## ---- primary: overlap with the independent cohort's top-50 -----------------
OUT <- list()
for(f in names(FAM)){ cos <- intersect(FAM[[f]],names(RR))
  if(length(cos)<2) next
  for(a in cos) for(b in cos) if(a!=b){
    za <- RR[[a]]; zb <- RR[[b]]
    keep <- intersect(za$gn,zb$gn)
    ref <- sel_single(zb,keep,NREF)
    if(!length(ref)) { OUT[[length(OUT)+1L]] <- data.table(fam=f,a=a,b=b,n_common=length(keep),
        ref=0L,single=NA_integer_,stable9=NA_integer_,cont=NA_integer_,n_stab9=NA_integer_,note="no reference module"); next }
    hs <- sel_single(za,keep,NHUB); h9 <- sel_stable9(za,keep,NHUB); hc <- sel_cont(za,keep,NHUB)
    OUT[[length(OUT)+1L]] <- data.table(fam=f,a=a,b=b,n_common=length(keep),ref=length(ref),
      single=length(intersect(hs,ref)), stable9=length(intersect(h9,ref)), cont=length(intersect(hc,ref)),
      n_single=length(hs), n_stab9=length(h9), n_cont=length(hc),
      n_stab9_pool=za$stab[cnt>=9L,.N], note=NA_character_) }}
O <- rbindlist(OUT,fill=TRUE)
fwrite(O,"results/multiverse51/stability_overlap.csv")

cat("\n===== STRENGTHENING 4 : replication in an independent cohort of the same disease =====\n")
print(O[,.(pairs=.N,single=round(mean(single,na.rm=TRUE),2),stable9=round(mean(stable9,na.rm=TRUE),2),
           cont=round(mean(cont,na.rm=TRUE),2)),by=fam])
V <- O[!is.na(single)]
cat("\nall pairs n =",nrow(V),"\n")
cat("median overlap with the independent cohort's top-50:  single",median(V$single),
    " stable9",median(V$stable9)," continuous",median(V$cont),"\n")
w1 <- tryCatch(wilcox.test(V$stable9,V$single,paired=TRUE),error=function(e) NULL)
w2 <- tryCatch(wilcox.test(V$cont,V$single,paired=TRUE),error=function(e) NULL)
cat("PRIMARY  stable9 vs single : p =",if(is.null(w1)) NA else signif(w1$p.value,3),
    " wins",sum(V$stable9>V$single),"/ ties",sum(V$stable9==V$single),"/ losses",sum(V$stable9<V$single),"\n")
cat("SECONDARY continuous vs single : p =",if(is.null(w2)) NA else signif(w2$p.value,3),
    " wins",sum(V$cont>V$single),"/ ties",sum(V$cont==V$single),"/ losses",sum(V$cont<V$single),"\n")
cat("  p<0.05 and median higher -> the filter improves replication ; otherwise it did NOT win on real data\n")
cat("\nhow many settings produced any FDR<0.05 disease module, and how many genes passed 9/12:\n")
print(rbindlist(lapply(names(RR),function(k) data.table(cohort=k,n_sig_settings=RR[[k]]$n_sig_settings,
      n_stable9=RR[[k]]$stab[cnt>=9L,.N], n_base=if(is.null(RR[[k]]$base)) 0L else nrow(RR[[k]]$base)))))

## ---- secondary: prognostic replication in the independent cohort -----------
cat("\n===== SECONDARY : prognostic association of the transplanted hub set =====\n")
sc1 <- function(X,g){ i <- match(intersect(g,colnames(X)),colnames(X)); if(length(i)<3) return(NULL)
  Z <- scale(X[,i,drop=FALSE]); Z[is.na(Z)] <- 0; as.numeric(rowMeans(Z)) }
PG <- list()
for(f in names(FAM)){ cos <- intersect(FAM[[f]],names(RR)); if(length(cos)<2) next
  for(b in cos){ zb <- tryCatch(getco(b),error=function(e) NULL); if(is.null(zb)) next
    for(a in setdiff(cos,b)){ za <- RR[[a]]; keep <- intersect(za$gn,colnames(zb$X))
      sets <- list(single=sel_single(za,keep,NHUB), stable9=sel_stable9(za,keep,NHUB), cont=sel_cont(za,keep,NHUB))
      for(nmz in names(sets)){ g <- sets[[nmz]]; s <- sc1(zb$X,g); if(is.null(s)) next
        pv <- NA_real_; be <- NA_real_
        if(zb$kind=="cox_geo"){ r <- tryCatch(cx1(matrix(s,ncol=1,dimnames=list(NULL,"s")),zb$C),error=function(e) NULL)
          if(!is.null(r)&&nrow(r)){ pv <- r$p[1]; be <- r$beta[1] } }
        else { r <- tryCatch(e13$cox(matrix(s,ncol=1,dimnames=list(NULL,"M1")),zb$pats,"adj"),error=function(e) NULL)
          if(!is.null(r)&&nrow(r)){ pv <- r$p[1]; be <- log(r$HR[1]) } }
        PG[[length(PG)+1L]] <- data.table(fam=f,donor=a,host=b,set=nmz,n_genes=length(g),p=pv,beta=be) }}}}
PGd <- rbindlist(PG,fill=TRUE)
if(nrow(PGd)){ fwrite(PGd,"results/multiverse51/stability_prognosis.csv")
  print(PGd[,.(pairs=.N,median_p=signif(median(p,na.rm=TRUE),3),sig=sum(p<.05,na.rm=TRUE),
               median_absbeta=round(median(abs(beta),na.rm=TRUE),3)),by=set])
  wd <- dcast(PGd,fam+donor+host~set,value.var="p")
  if(all(c("single","stable9") %in% names(wd))){
    k <- complete.cases(wd[,.(single,stable9)])
    cat("paired Wilcoxon on -log10(p), stable9 vs single : p =",
        signif(tryCatch(wilcox.test(-log10(wd$stable9[k]),-log10(wd$single[k]),paired=TRUE)$p.value,error=function(e) NA),3),
        " n =",sum(k),"\n") }
  if(all(c("single","cont") %in% names(wd))){
    k <- complete.cases(wd[,.(single,cont)])
    cat("paired Wilcoxon on -log10(p), continuous vs single : p =",
        signif(tryCatch(wilcox.test(-log10(wd$cont[k]),-log10(wd$single[k]),paired=TRUE)$p.value,error=function(e) NA),3),
        " n =",sum(k),"\n") }
} else cat("no prognostic comparison could be made\n")

## ---- retention: core modules surviving every setting -----------------------
cat("\n===== retention : core modules (Jaccard >= 0.5 against the best match in all 12 settings) =====\n")
core1 <- function(z){ L <- z$L; G <- z$G
  ib <- which(G$type=="signed" & G$mch==.45 & G$dp==0L)[1]
  lb <- L[,ib]; ks <- setdiff(sort(unique(lb)),0); if(!length(ks)) return(0L)
  sum(sapply(ks,function(k){ ia <- lb==k
    all(sapply(setdiff(seq_len(ncol(L)),ib),function(j){ lj <- L[,j]; kj <- setdiff(sort(unique(lj)),0)
      if(!length(kj)) return(FALSE)
      max(sapply(kj,function(q){ ib2 <- lj==q; sum(ia&ib2)/sum(ia|ib2) })) >= .5 })) })) }
CR <- rbindlist(lapply(names(RR),function(k) data.table(cohort=k,n_core=core1(RR[[k]]),
     n_stable9=RR[[k]]$stab[cnt>=9L,.N])))
print(CR)
cat("median n_core",as.numeric(median(CR$n_core))," median n_stable9",as.numeric(median(CR$n_stable9)),
    " fraction reaching 20 stable hubs",round(mean(CR$n_stable9>=20),3),"\n")
cat("pre-registered practicality line: n_stable median >=20 AND n_core median >=2 AND >=70% of cohorts reach 20 hubs\n")
cat("\ndone\n")
