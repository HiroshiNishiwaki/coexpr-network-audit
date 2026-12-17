# Analysis A: frozen laminin module vs existing signatures, 24 external cohorts.
# Rules fixed in results/check/判定基準_シグネチャ対決と人工データ_計算前.md before any value was read.
setwd(".")
s97 <- readLines("scripts/97_geo2_run.R")
eval(parse(text=s97[1:(grep("^scores <- function",s97)-1)]))   # libs, FR, ldg/ldgse/ldcp, cx1
dir.create("results/sig",showWarnings=FALSE)
set.seed(20261215)

## ---- comparator gene sets (fixed in advance) ----
gm <- strsplit(readLines("data/msigdb_dl/h.all.v2024.1.Hs.symbols.gmt"),"\t")
HM <- lapply(gm,function(x) unique(x[-(1:2)])); names(HM) <- sapply(gm,`[`,1)
cat("hallmark sets:",length(HM),"\n")
PEMT <- c("SERPINE1","TGFBI","MMP10","LAMC2","P4HA2","PDPN","ITGA5","LAMA3","CDH13","TNC","MMP2","EMP3","INHBA","LAMB3")
LAM4 <- c("LAMC2","LAMB3","ITGA2","LAMA3")
CMP <- c(list(LAMC2="LAMC2", lam4=LAM4, pEMT14=PEMT),
         HM[c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_HYPOXIA","HALLMARK_G2M_CHECKPOINT",
              "HALLMARK_E2F_TARGETS","HALLMARK_INFLAMMATORY_RESPONSE")])
PRIM <- c("LAMC2","lam4","pEMT14","HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_HYPOXIA","HALLMARK_G2M_CHECKPOINT")
KILL <- c("pEMT14","HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")   # the two sets the stopping rule hangs on

## ---- scores ----
zmat <- function(M){ Z <- t(scale(t(M))); Z[is.na(Z)] <- 0; Z }     # z per gene, across the cohort's samples
sscore <- function(Z,gs,mode="mean"){ g <- intersect(gs,rownames(Z))
  if(length(g)/length(gs) < .7) return(NULL)
  A <- Z[g,,drop=FALSE]
  if(mode=="mean") return(colMeans(A))
  if(length(g)<2) return(colMeans(A))
  u <- svd(t(A),nu=1,nv=1)$u[,1]; if(mean(cor(t(A),u))<0) u <- -u; u }
mkscores <- function(L){ M <- L$M; Z <- zmat(M)
  hit <- intersect(FR$gene,rownames(M))
  if(length(hit)/nrow(FR) < .7) return(NULL)
  Zl <- t(Z[hit,,drop=FALSE])
  pc <- svd(Zl,nu=1,nv=1)$u[,1]; if(mean(cor(Zl,pc))<0) pc <- -pc
  w <- FR$kME[match(hit,FR$gene)]
  S <- data.table(laminin=pc, laminin_fx=as.numeric(Zl %*% (w/sqrt(sum(w^2)))))
  miss <- character(0)
  for(nmv in names(CMP)){ v <- sscore(Z,CMP[[nmv]],"mean"); if(is.null(v)) miss <- c(miss,nmv) else S[[nmv]] <- v }
  for(nmv in names(CMP)){ v <- sscore(Z,CMP[[nmv]],"pc"); if(!is.null(v)) S[[paste0(nmv,"__pc")]] <- v }
  hbl <- list(); for(nmv in names(HM)){ v <- sscore(Z,HM[[nmv]],"mean"); if(!is.null(v)) hbl[[nmv]] <- v }
  HB <- if(length(hbl)) as.data.table(hbl) else data.table()
  list(S=S,HB=HB,miss=miss,genes=length(hit),frac=length(hit)/nrow(FR)) }

## ---- Cox: comparator alone / laminin alone / both, with likelihood-ratio tests ----
prep <- function(C){ d <- data.frame(row.names=seq_len(nrow(C)))
  if(mean(!is.na(C$age))>.5) d$age <- C$age
  if(mean(!is.na(C$st4))>.5 && length(unique(na.omit(C$st4)))>1) d$st4 <- C$st4
  if(mean(!is.na(C$hpv))>.5 && length(unique(na.omit(C$hpv)))>1) d$hpv <- C$hpv
  ok <- !is.na(C$OS)&!is.na(C$tm)&C$tm>0; if(ncol(d)) ok <- ok & complete.cases(d)
  list(d=d,ok=ok,cov=if(!ncol(d)) "none" else paste(names(d),collapse="+")) }
fitm <- function(sv,D,Z,vars){ dd <- as.data.frame(Z[,vars,drop=FALSE]); if(!is.null(D)) dd <- cbind(dd,D)
  tryCatch(coxph(sv~.,data=dd),error=function(e) NULL) }
pv <- function(a) a[[ncol(a)]][2]
pair1 <- function(S,C,lamcol,cname,coh,endp){ P <- prep(C); ok <- P$ok
  if(sum(C$OS[ok])<10) return(NULL)
  if(!all(c(lamcol,cname) %in% names(S))) return(NULL)
  Z <- as.data.frame(scale(as.matrix(S[ok,c(lamcol,cname),with=FALSE]))); names(Z) <- c("lam","cmp")
  if(any(!is.finite(as.matrix(Z)))||any(apply(Z,2,sd)==0)) return(NULL)
  sv <- Surv(C$tm[ok],C$OS[ok]); D <- if(ncol(P$d)) P$d[ok,,drop=FALSE] else NULL
  f1 <- fitm(sv,D,Z,"cmp"); f2 <- fitm(sv,D,Z,"lam"); f3 <- fitm(sv,D,Z,c("lam","cmp"))
  if(is.null(f1)||is.null(f2)||is.null(f3)) return(NULL)
  s1 <- summary(f1); s2 <- summary(f2); s3 <- summary(f3)
  a13 <- anova(f1,f3); a23 <- anova(f2,f3)
  data.table(cohort=coh,endp=endp,comparator=cname,covars=P$cov,n=sum(ok),events=sum(C$OS[ok]),
    r_lam_cmp=cor(Z$lam,Z$cmp),
    HR_cmp=s1$coef["cmp",2],p_cmp=s1$coef["cmp",5],
    HR_lam=s2$coef["lam",2],p_lam=s2$coef["lam",5],beta_lam=s2$coef["lam",1],se_lam=s2$coef["lam",3],
    HR_lam_adj=s3$coef["lam",2],p_lam_adj=s3$coef["lam",5],beta_lam_adj=s3$coef["lam",1],se_lam_adj=s3$coef["lam",3],
    HR_cmp_adj=s3$coef["cmp",2],p_cmp_adj=s3$coef["cmp",5],beta_cmp_adj=s3$coef["cmp",1],se_cmp_adj=s3$coef["cmp",3],
    LR_add_lam=a13$Chisq[2],p_add_lam=pv(a13),LR_add_cmp=a23$Chisq[2],p_add_cmp=pv(a23)) }

## ---- C-index: 5-fold x 5 repeats inside each cohort ----
cvcoh <- function(S,C,cname,coh){ P <- prep(C); ok <- which(P$ok); if(length(ok)<40||sum(C$OS[ok])<10) return(NULL)
  if(!all(c("laminin",cname) %in% names(S))) return(NULL)
  Z <- as.data.frame(scale(as.matrix(S[ok,c("laminin",cname),with=FALSE]))); names(Z) <- c("lam","cmp")
  D <- if(ncol(P$d)) P$d[ok,,drop=FALSE] else NULL; tm <- C$tm[ok]; ev <- C$OS[ok]; N <- length(ok)
  mods <- list(clinical=character(0),cmp="cmp",lam="lam",both=c("cmp","lam"))
  FO <- do.call(c,lapply(1:5,function(r) split(sample(N),rep(1:5,length.out=N))))
  rbindlist(lapply(seq_along(FO),function(q){ te <- FO[[q]]; tr <- setdiff(1:N,te)
    if(sum(ev[te])<2||sum(ev[tr])<5) return(NULL)
    sv <- Surv(tm[tr],ev[tr])
    rbindlist(lapply(names(mods),function(mn){ vs <- mods[[mn]]
      dd <- if(!length(vs)&&is.null(D)) NULL else { x <- as.data.frame(Z[tr,vs,drop=FALSE]); if(!is.null(D)) x <- cbind(x,D[tr,,drop=FALSE]); x }
      if(is.null(dd)||!ncol(dd)) return(NULL)
      f <- tryCatch(coxph(sv~.,data=dd),error=function(e) NULL); if(is.null(f)) return(NULL)
      nw <- { x <- as.data.frame(Z[te,vs,drop=FALSE]); if(!is.null(D)) x <- cbind(x,D[te,,drop=FALSE]); x }
      ci <- tryCatch(concordance(Surv(tm[te],ev[te])~as.numeric(predict(f,newdata=nw)),reverse=TRUE)$concordance,error=function(e) NA_real_)
      data.table(cohort=coh,comparator=cname,fold=q,model=mn,cindex=ci) })) })) }

## ---- load every cohort ----
CPT <- sub("\\.f4$","",basename(Sys.glob("data/cptac/*.f4")))
LL <- c(lapply(c(NEW,OLD),ldg), list(ldgse()), lapply(CPT,ldcp))
cat("cohorts loaded:",length(LL),"\n"); flush.console()

RES <- list(); CV <- list(); BG <- list(); NOTE <- list()
for(L in LL){ coh <- L$cohort
  MS <- tryCatch(mkscores(L),error=function(e){ NOTE[[coh]] <<- conditionMessage(e); NULL })
  if(is.null(MS)){ NOTE[[coh]] <- c(NOTE[[coh]],"laminin transplant not possible (<70% genes)"); next }
  S <- MS$S; C <- L$C; endp <- C$endp[1]
  if(length(MS$miss)) NOTE[[coh]] <- paste("comparators not computable:",paste(MS$miss,collapse=","))
  RES[[coh]] <- rbindlist(lapply(names(CMP),function(cn) pair1(S,C,"laminin",cn,coh,endp)),fill=TRUE)
  RES[[paste0(coh,"__fx")]] <- rbindlist(lapply(names(CMP),function(cn){ r <- pair1(S,C,"laminin_fx",cn,coh,endp)
    if(!is.null(r)&&nrow(r)) r[,score:="laminin_fixed"][] }),fill=TRUE)
  RES[[paste0(coh,"__pcc")]] <- rbindlist(lapply(names(CMP),function(cn){ cn2 <- paste0(cn,"__pc"); if(!cn2 %in% names(S)) return(NULL)
    r <- pair1(S,C,"laminin",cn2,coh,endp); if(!is.null(r)&&nrow(r)) r[,score:="comparator_pc"][] }),fill=TRUE)
  CV[[coh]] <- rbindlist(mclapply(names(CMP),function(cn) tryCatch(cvcoh(S,C,cn,coh),error=function(e) NULL),mc.cores=nc),fill=TRUE)
  if(ncol(MS$HB)){ P <- prep(C)
    BG[[coh]] <- { r <- cx1(as.matrix(MS$HB),C); if(is.null(r)) NULL else r[,cohort:=coh][,endp:=endp][] } }
  cat("done",coh,"\n"); flush.console() }

A <- rbindlist(RES,fill=TRUE)
if(!"score" %in% names(A)) A[,score:="laminin_pc"] else A[is.na(score),score:="laminin_pc"]
fwrite(A,"results/sig/headtohead_per_cohort.csv")
CVd <- rbindlist(CV,fill=TRUE); fwrite(CVd,"results/sig/cindex_folds.csv")
BGd <- rbindlist(BG,fill=TRUE); fwrite(BGd,"results/sig/hallmark_background_per_cohort.csv")
cat("\ncohorts with notes:\n"); for(k in names(NOTE)) cat(" ",k,":",paste(NOTE[[k]],collapse=" | "),"\n")

## ---- pooled (DerSimonian-Laird) ----
dl <- function(b,s){ w <- 1/s^2; mf <- sum(w*b)/sum(w); Q <- sum(w*(b-mf)^2); df <- length(b)-1
  C <- sum(w)-sum(w^2)/sum(w); t2 <- max(0,(Q-df)/C); wr <- 1/(s^2+t2)
  mu <- sum(wr*b)/sum(wr); se <- sqrt(1/sum(wr))
  list(k=length(b),HR=exp(mu),lo=exp(mu-1.96*se),hi=exp(mu+1.96*se),p=2*pnorm(-abs(mu/se)),
       I2=max(0,(Q-df)/max(Q,1e-9))*100,mu=mu,se=se) }

P1 <- A[score=="laminin_pc"]
cat("\n=== PRIMARY: pooled laminin HR after adjusting for each comparator, OS cohorts ===\n")
pool <- rbindlist(lapply(names(CMP),function(cn){ s <- P1[comparator==cn&endp=="OS"&is.finite(se_lam_adj)&se_lam_adj<5]
  if(nrow(s)<3) return(NULL); u <- dl(s$beta_lam,s$se_lam); r <- dl(s$beta_lam_adj,s$se_lam_adj)
  sc <- dl(s$beta_cmp_adj,s$se_cmp_adj)
  data.table(comparator=cn,primary=cn %in% PRIM,cohorts=r$k,n=sum(s$n),events=sum(s$events),
    mean_r=round(mean(s$r_lam_cmp),3),
    HR_lam_unadj=round(u$HR,3),p_lam_unadj=signif(u$p,3),
    HR_lam_adj=round(r$HR,3),ci=sprintf("%.3f-%.3f",r$lo,r$hi),p_lam_adj=signif(r$p,3),I2=round(r$I2),
    HR_cmp_adj=round(sc$HR,3),p_cmp_adj=signif(sc$p,3),
    LRadd_sig=sum(s$p_add_lam<.05),LRadd_n=nrow(s)) }))
print(pool,nrows=50)
fwrite(pool,"results/sig/pooled_adjusted.csv")

cat("\n--- same, by endpoint (DSS / DFS) ---\n")
pe <- rbindlist(lapply(c("DSS","DFS"),function(e) rbindlist(lapply(names(CMP),function(cn){
  s <- P1[comparator==cn&endp==e&is.finite(se_lam_adj)&se_lam_adj<5]; if(nrow(s)<2) return(NULL)
  r <- dl(s$beta_lam_adj,s$se_lam_adj)
  data.table(endpoint=e,comparator=cn,cohorts=r$k,HR_lam_adj=round(r$HR,3),ci=sprintf("%.3f-%.3f",r$lo,r$hi),p=signif(r$p,3)) }))))
print(pe,nrows=50); fwrite(pe,"results/sig/pooled_adjusted_other_endpoints.csv")

cat("\n--- sensitivity: fixed-weight laminin score, and comparators scored by PC1 (OS) ---\n")
sens <- rbindlist(lapply(c("laminin_fixed","comparator_pc"),function(sc) rbindlist(lapply(names(CMP),function(cn){
  cn2 <- if(sc=="comparator_pc") paste0(cn,"__pc") else cn
  s <- A[score==sc&comparator==cn2&endp=="OS"&is.finite(se_lam_adj)&se_lam_adj<5]; if(nrow(s)<3) return(NULL)
  r <- dl(s$beta_lam_adj,s$se_lam_adj)
  data.table(variant=sc,comparator=cn,cohorts=r$k,HR_lam_adj=round(r$HR,3),ci=sprintf("%.3f-%.3f",r$lo,r$hi),p=signif(r$p,3)) }))))
print(sens,nrows=50); fwrite(sens,"results/sig/pooled_sensitivity.csv")

## ---- C-index ----
cat("\n=== C-index: does laminin add on top of each comparator? ===\n")
M <- dcast(CVd[!is.na(cindex)],cohort+comparator+fold~model,value.var="cindex")
PC <- M[,.(clinical=mean(clinical,na.rm=TRUE),cmp=mean(cmp,na.rm=TRUE),lam=mean(lam,na.rm=TRUE),both=mean(both,na.rm=TRUE),
  folds=.N),by=.(cohort,comparator)]
PC <- merge(PC,unique(P1[,.(cohort,endp)]),by="cohort",all.x=TRUE)
fwrite(PC,"results/sig/cindex_per_cohort.csv")
ct <- rbindlist(lapply(names(CMP),function(cn){ s <- PC[comparator==cn&endp=="OS"&is.finite(both)&is.finite(cmp)]
  if(nrow(s)<3) return(NULL); d1 <- s$both-s$cmp; d2 <- s$both-s$lam
  data.table(comparator=cn,primary=cn %in% PRIM,cohorts=nrow(s),
    C_clinical=round(mean(s$clinical,na.rm=TRUE),4),C_cmp=round(mean(s$cmp),4),C_lam=round(mean(s$lam),4),C_both=round(mean(s$both),4),
    d_lam_over_cmp=round(mean(d1),4),better=sum(d1>0),p_lam_over_cmp=signif(suppressWarnings(wilcox.test(d1)$p.value),3),
    d_cmp_over_lam=round(mean(d2),4),p_cmp_over_lam=signif(suppressWarnings(wilcox.test(d2)$p.value),3)) }))
print(ct,nrows=50); fwrite(ct,"results/sig/cindex_pooled.csv")

## ---- 50-hallmark background ----
cat("\n=== background: all 50 hallmark sets, pooled over OS cohorts (laminin's rank) ===\n")
if(nrow(BGd)){ hb <- rbindlist(lapply(unique(BGd$score),function(sn){ s <- BGd[score==sn&endp=="OS"&is.finite(se)&se<5]
    if(nrow(s)<3) return(NULL); r <- dl(s$beta,s$se); data.table(set=sn,cohorts=r$k,HR=round(r$HR,3),p=signif(r$p,3),mu=r$mu) }))
  lamp <- dl(P1[comparator=="pEMT14"&endp=="OS"&is.finite(se_lam)]$beta_lam, P1[comparator=="pEMT14"&endp=="OS"&is.finite(se_lam)]$se_lam)
  hb <- rbind(hb,data.table(set="**LAMININ_MODULE**",cohorts=lamp$k,HR=round(lamp$HR,3),p=signif(lamp$p,3),mu=lamp$mu))
  hb <- hb[order(-mu)]; hb[,rank:=.I]
  cat("laminin module rank:",hb[set=="**LAMININ_MODULE**",rank],"of",nrow(hb),"\n")
  print(hb[1:min(15,nrow(hb))]); cat("...\n"); print(hb[set=="**LAMININ_MODULE**"])
  fwrite(hb,"results/sig/hallmark_background_pooled.csv") }

## ---- the pre-declared stopping rule ----
cat("\n################ PRE-DECLARED STOPPING RULE ################\n")
getr <- function(tb,cn){ if(is.null(tb)||!nrow(tb)||!("comparator" %in% names(tb))) return(NULL); r <- tb[comparator==cn]; if(nrow(r)==1) r else NULL }
c1 <- all(sapply(KILL,function(cn){ r <- getr(pool,cn); !is.null(r) && r$HR_lam_adj>1 && r$p_lam_adj<.05 }))
c2 <- all(sapply(KILL,function(cn){ r <- getr(ct,cn); !is.null(r) && r$d_lam_over_cmp>0 && r$p_lam_over_cmp<.05 }))
for(cn in KILL){ r <- getr(pool,cn); s <- getr(ct,cn)
  cat(sprintf("%-50s adjusted HR %s (p=%s)   dC %s (p=%s)\n",cn,
    if(is.null(r)) "NA" else sprintf("%.3f",r$HR_lam_adj), if(is.null(r)) "NA" else signif(r$p_lam_adj,3),
    if(is.null(s)) "NA" else sprintf("%+.4f",s$d_lam_over_cmp), if(is.null(s)) "NA" else signif(s$p_lam_over_cmp,3))) }
cat("condition 1 (adjusted HR still significant):",c1,"\n")
cat("condition 2 (C-index gain):",c2,"\n")
cat("VERDICT:",if(c1&&c2) "marker paper continues" else "marker paper is folded (pre-declared)","\n")
cat("###########################################################\n")
cat("\ndone 101_sig\n")
