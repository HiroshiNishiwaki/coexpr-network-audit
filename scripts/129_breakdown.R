# What are the extra prognostic modules that iterative peeling finds on TCGA?
# Classification rules frozen in results/check/判定基準_皮むきモジュール内訳_計算前.md before any gene list was read.
setwd(".")
s13 <- readLines("scripts/113_tcga_auto.R")
eval(parse(text=paste(s13[1:(grep("^one <- function",s13)-1)],collapse="\n")))
source("scripts/peel_core.R")
dir.create("results/peel",showWarnings=FALSE)
PW <- 12L; MCH <- .45
ty <- c("HNSC",readLines("data/types.txt"))
GMT <- "data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"
gl <- strsplit(readLines(GMT),"\t"); names(gl) <- sapply(gl,`[`,1)
hbest <- function(g,gn){ U <- length(gn)
  HS <- lapply(gl,function(z) intersect(z[-(1:2)],gn)); HS <- HS[sapply(HS,length)>=5]
  if(!length(HS)) return(c(NA,NA))
  pv <- sapply(HS,function(h){ q <- length(intersect(g,h))
    if(!q) 1 else phyper(q-1,length(h),U-length(h),length(g),lower.tail=FALSE) })
  q <- p.adjust(pv,"BH"); i <- which.min(q)
  if(isTRUE(q[i]<.05)) c(names(HS)[i],signif(q[i],3)) else c(NA_character_,signif(min(q,na.rm=TRUE),3)) }

one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X)
  pats <- rownames(X); CT <<- t; gn <- colnames(X)
  e <- eig(X); sv <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(sv$Z,5))
  Ct <- clean(e,"trunc",edge)$C
  lp <- mmerge(cut0(Ct,X,PW),X,MCH)
  ly <- pk_peel(X,cut0,mmerge,PW,MCH,"Y")$l
  cp <- coxq(lp,X,pats); cy <- coxq(ly,X,pats)
  if(is.null(cy)) return(NULL)
  qp <- if(is.null(cp)) NULL else setNames(cp$q,as.character(cp[[1]]))
  prog_p <- if(is.null(cp)) integer(0) else cp$k[which(cp$q<.05)]
  Pl <- setdiff(sort(unique(lp)),0)
  ky <- cy$k[which(cy$q<.05)]
  if(!length(ky)) return(NULL)
  rbindlist(lapply(ky,function(k){
    M <- which(ly==k); ov <- sapply(Pl,function(j){ P <- which(lp==j)
      c(length(intersect(M,P))/length(union(M,P)), length(intersect(M,P))/length(M)) })
    jmax <- if(length(Pl)) max(ov[1,]) else 0; cmax <- if(length(Pl)) max(ov[2,]) else 0
    part <- if(length(Pl)) Pl[which.max(ov[1,])] else NA_integer_
    cls <- if(jmax>=.5) "duplicate" else if(cmax>=.8) "split" else if(cmax<.5) "new" else "intermediate"
    hb <- if(length(M)) hbest(gn[M],gn) else c(NA_character_,NA)
    hbp <- if(!is.na(part) && part %in% Pl) hbest(gn[lp==part],gn) else c(NA,NA)
    data.table(type=t,peel_module=k,size=length(M),class=cls,jmax=round(jmax,3),cmax=round(cmax,3),
      partner=part,partner_prognostic=!is.na(part) && part %in% prog_p,
      hallmark=hb[1],hallmark_q=hb[2],partner_hallmark=hbp[1],
      n_prog_prescription=length(prog_p),n_mod_prescription=length(Pl)) }),fill=TRUE) }

cat("cancers:",length(ty),"\n"); flush.console()
R <- rbindlist(mclapply(ty,function(t) tryCatch(one(t),error=function(e)
  data.table(type=t,class="ERR",err=conditionMessage(e))),mc.cores=6,mc.preschedule=FALSE),fill=TRUE)
if(!"err" %in% names(R)) R[,err:=NA_character_]
fwrite(R,"results/peel/peel_breakdown.csv")
if(nrow(R[!is.na(err)])) print(R[!is.na(err),.(type,err)])
D <- R[is.na(err) & class!="ERR"]
cat("\n== classification of peeling's prognostic modules (",nrow(D)," in total) ==\n",sep="")
print(D[,.(n=.N,pct=round(100*.N/nrow(D),1),median_size=as.numeric(median(size)),
  partner_was_prognostic=sum(partner_prognostic)),by=class][order(-n)])
cat("\n== size distribution by class ==\n"); print(D[,.(min=min(size),med=as.numeric(median(size)),max=max(size)),by=class])
cat("\n== 'new' modules whose best Hallmark set differs from the partner's ==\n")
NW <- D[class=="new" & !is.na(hallmark) & (is.na(partner_hallmark) | hallmark!=partner_hallmark)]
print(NW[order(size),.(type,peel_module,size,jmax,cmax,hallmark,hallmark_q,partner_hallmark)])
cat("\ncase-study candidates (new, 30-80 genes, Hallmark-annotated):\n")
print(NW[size>=30 & size<=80][order(hallmark_q),.(type,peel_module,size,hallmark,hallmark_q)])
cat("\nVERDICT (pre-set): share classified 'new' = ",round(100*mean(D$class=="new"),1),"%\n",sep="")
cat("  >=30% new -> peeling digs out independent signal; 10-30% -> mostly splitting with some new;\n")
cat("  <10% -> over-splitting, and the real-data selling point must be changed.\n")
