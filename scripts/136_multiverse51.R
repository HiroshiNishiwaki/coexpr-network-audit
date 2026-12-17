# Strengthening 1-3: multiverse audit over all 51 cohorts, with Hungarian whole-network
# matching, significant-module union, and the physical descriptors.
# Rules frozen in results/check/判定基準_NC強化4点_計算前.md (incl. 追記1-3) before anything was computed.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))          # libs, nullq, cut0, MEs, mmerge, nm, ari ...
clean5 <- clean; zs5 <- zs; shmax5 <- shmax                      # the 97/41 header below overwrites clean()
s97 <- readLines("scripts/97_geo2_run.R")
eval(parse(text=paste(s97[1:(grep("^scores <- function",s97)-1)],collapse="\n")))   # ldg, ldgse, cx1
s13 <- readLines("scripts/113_tcga_auto.R")
e13 <- new.env(); eval(parse(text=paste(s13[1:(grep("^## ---- the frozen rule",s13)-1)],collapse="\n")),e13)  # loadT, coxq
source("scripts/hung_core.R")
dir.create("results/multiverse51",showWarnings=FALSE)
dir.create("results/multiverse51/rds",showWarnings=FALSE)
NTOP <- 2000L; NHUB <- 20L; NREF <- 50L; PWG <- c(4:12,14,16,18)
DDN <- "data/noncancer"

cat("== Hungarian unit test (pre-registered) ==\n"); hung_test(); flush.console()

## ---- cohort registry -------------------------------------------------------
TY   <- c("HNSC",readLines("data/types.txt"))
GEOC <- c(list.files("data/geo/proc"),"GSE65858")
NCC  <- c("GSE193677","GSE141910","GSE205672")

prep_mat <- function(M, cpm){
  storage.mode(M) <- "double"; M <- M[is.finite(rowSums(M)),,drop=FALSE]
  if(cpm && max(M,na.rm=TRUE) > 100){ lib <- colSums(M); M <- log2(t(t(M)/lib)*1e6+1) }
  mu <- rowMeans(M); M <- M[mu>=median(mu),,drop=FALSE]
  v <- matrixStats::rowVars(M); o <- order(-v)[1:min(NTOP,nrow(M))]
  X <- t(M[o,,drop=FALSE]); colnames(X) <- make.unique(rownames(M)[o]); X }

load_193677 <- function(){ M <- as.matrix(fread(cmd=paste0("zcat ",DDN,"/GSE193677/counts.txt.gz"),header=TRUE),rownames=1)
  pat <- sub("^MSCCR_reGRID_([^_]+)_Biopsy_.*$","\\1",colnames(M))
  keep <- !duplicated(pat); M <- M[,keep,drop=FALSE]; colnames(M) <- pat[keep]; M }
load_205672 <- function(){ d <- fread(cmd=paste0("zcat ",DDN,"/GSE205672/fpkm.txt.gz"),header=TRUE)
  sel <- grep("_PBMC_unstim_(HC|SS)_FPKM$",names(d),value=TRUE)
  M <- as.matrix(d[,..sel]); rownames(M) <- make.unique(as.character(d[["SymbolID"]])); M }
load_141910 <- function(){ td <- file.path(DDN,"GSE141910","x")
  fs <- list.files(td,full.names=TRUE)
  L <- lapply(fs,function(f){ z <- fread(cmd=paste("zcat",f),header=TRUE); setnames(z,c("gene","val")); z })
  gn <- Reduce(intersect,lapply(L,`[[`,"gene"))
  M <- sapply(L,function(z) z[match(gn,z$gene)][["val"]]); rownames(M) <- gn
  colnames(M) <- sub("^GSM[0-9]+_","",sub("\\.csv\\.gz$","",basename(fs))); M }

getco <- function(nm){
  if(nm %in% TY){ X <- e13$loadT(nm,NTOP); return(list(X=X,src="TCGA",kind="cox_tcga",pats=rownames(X))) }
  if(nm %in% GEOC){ z <- if(nm=="GSE65858") ldgse() else ldg(nm)
    X <- prep_mat(z$M,FALSE); return(list(X=X,src="GEO_ext",kind="cox_geo",C=z$C)) }
  if(nm=="GSE193677") return(list(X=prep_mat(load_193677(),TRUE),src="non_cancer",kind="none"))
  if(nm=="GSE141910"){ X <- prep_mat(load_141910(),TRUE)
    return(list(X=X,src="non_cancer",kind="group",grp=ifelse(grepl("^C",rownames(X)),"control","case"))) }
  if(nm=="GSE205672"){ X <- prep_mat(load_205672(),TRUE)
    return(list(X=X,src="non_cancer",kind="group",grp=ifelse(grepl("_HC_",rownames(X)),"control","case"))) }
  stop("unknown cohort") }

## ---- one setting -----------------------------------------------------------
adjm <- function(C,P,type) switch(type, signed=((1+C)/2)^P, unsigned=abs(C)^P)
cutx <- function(C,P,type){ A <- adjm(C,P,type); dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType=if(type=="signed") "signed" else "unsigned",verbose=0)
  d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2L,minClusterSize=30L,
        cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc(); l }

MEk <- function(X,l,ks) sapply(ks,function(k) svd(scale(X[,l==k,drop=FALSE]),nu=1,nv=0)$u[,1])

dtest <- function(z,l,X){                       # p-value per module, BH inside
  ks <- setdiff(sort(unique(l)),0); if(!length(ks)) return(NULL)
  if(z$kind=="none") return(NULL)
  if(z$kind=="cox_tcga"){ cx <- tryCatch(e13$coxq(l,X,z$pats),error=function(e) NULL)
    if(is.null(cx)||!nrow(cx)) return(NULL)
    return(data.table(k=cx$k,p=cx$p)[order(k)]) }
  E <- MEk(X,l,ks); colnames(E) <- as.character(ks)
  if(z$kind=="cox_geo"){ r <- tryCatch(cx1(E,z$C),error=function(e) NULL)
    if(is.null(r)||!nrow(r)) return(NULL)
    return(data.table(k=as.integer(r$score),p=r$p)) }
  g <- factor(z$grp)
  data.table(k=ks,p=sapply(seq_along(ks),function(j)
    tryCatch(wilcox.test(E[,j]~g)$p.value,error=function(e) NA_real_))) }

## ---- whole-network agreement ----------------------------------------------
jmat <- function(la,lb){ ka <- setdiff(sort(unique(la)),0); kb <- setdiff(sort(unique(lb)),0)
  if(!length(ka)||!length(kb)) return(NULL)
  J <- outer(ka,kb,Vectorize(function(a,b){ ia <- la==a; ib <- lb==b
    sum(ia&ib)/sum(ia|ib) }))
  list(J=J,sa=sapply(ka,function(a) sum(la==a)),sb=sapply(kb,function(b) sum(lb==b))) }

jnet <- function(la,lb){
  z <- jmat(la,lb); if(is.null(z)) return(c(plain=NA_real_,wt=NA_real_))
  J <- z$J; na <- nrow(J); nb <- ncol(J); K <- max(na,nb)
  Jp <- matrix(0,K,K); Jp[1:na,1:nb] <- J
  a <- hung_max(Jp); mj <- Jp[cbind(1:K,a)]
  plain <- mean(mj)                                     # padded modules count as Jaccard 0
  ja <- mj[1:na]; jb <- numeric(nb)
  for(i in 1:K) if(a[i] <= nb && i <= na) jb[a[i]] <- Jp[i,a[i]]
  wt <- (sum(ja*z$sa)/sum(z$sa) + sum(jb*z$sb)/sum(z$sb))/2
  c(plain=plain,wt=wt) }

## ---- descriptors -----------------------------------------------------------
desc <- function(X,C,ev,edge){
  off <- C[upper.tri(C)]
  lam <- ev$values
  c(neg_frac=mean(off < -0.3), neg_mean=mean(abs(off[off<0])), r_q01=unname(quantile(off,.01)),
    lam1_frac=lam[1]/sum(lam), near_edge=sum(lam>=edge & lam<=1.5*edge),
    gap_ratio={ k <- sum(lam>edge); if(k<1||k>=length(lam)) NA_real_ else lam[k]/lam[k+1] }) }

## ---- one cohort ------------------------------------------------------------
one <- function(cname){
  z <- getco(cname); X <- z$X; N <- nrow(X); p <- ncol(X); gn <- colnames(X)
  if(z$src=="TCGA") assign("CT",cname,envir=e13)   # 113 sets CT per cancer; HPV adjustment only for HNSC
  Z <- zs5(X); ev <- eigen(crossprod(Z)/N,symmetric=TRUE); ev$values <- pmax(ev$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax5(Z,5)); C <- clean5(ev,"raw",edge,p,N)$C
  f <- pickSoftThreshold.fromSimilarity((1+C)/2,powerVector=PWG,RsquaredCut=.8,verbose=0)
  p0 <- if(is.na(f$powerEstimate)) 18L else as.integer(f$powerEstimate)
  G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L),sorted=FALSE)[,power:=pmax(1L,p0+dp)]
  setorder(G,type,mch,dp)
  S <- vector("list",nrow(G))
  for(i in seq_len(nrow(G))){ g <- G[i]
    l <- tryCatch(mmerge(cutx(C,g$power,g$type),X,g$mch),error=function(e) NULL)
    if(is.null(l)) l <- integer(p)
    dt <- dtest(z,l,X)
    QQ <- if(is.null(dt)) NULL else { dt[,q:=p.adjust(p,"BH")][] }
    sig <- if(is.null(QQ)) integer(0) else QQ[!is.na(q) & q < .05, k]
    S[[i]] <- list(l=l,q=QQ,sig=sig,
      best=if(is.null(QQ)||!nrow(QQ)) NA_integer_ else QQ$k[which.min(QQ$p)]) }
  names(S) <- sprintf("%s|%.2f|%+d",G$type,G$mch,G$dp)

  ## pairs along each single axis
  prs <- list(); key <- function(i) G[i]
  for(i in 1:nrow(G)) for(j in 1:nrow(G)) if(i<j){
    a <- G[i]; b <- G[j]
    ax <- if(a$type!=b$type && a$mch==b$mch && a$dp==b$dp) "type"
     else if(a$mch!=b$mch && a$type==b$type && a$dp==b$dp) "mch"
     else if(a$type==b$type && a$mch==b$mch && abs(a$dp-b$dp)==4) "power" else NA
    if(is.na(ax)) next
    v <- jnet(S[[i]]$l,S[[j]]$l)
    ua <- gn[S[[i]]$l %in% S[[i]]$sig]; ub <- gn[S[[j]]$l %in% S[[j]]$sig]
    ju <- if(!length(ua)&&!length(ub)) NA_real_ else length(intersect(ua,ub))/length(union(ua,ub))
    hub <- function(ii){ s <- S[[ii]]; if(!length(s$sig)) return(character(0))
      idx <- which(s$l %in% s$sig); me <- svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
      km <- abs(as.numeric(cor(X[,idx,drop=FALSE],me))); gn[idx[order(-km)][1:min(NHUB,length(idx))]] }
    ha <- hub(i); hb <- hub(j)
    bj <- { ba <- S[[i]]$best; bb <- S[[j]]$best
      if(is.na(ba)||is.na(bb)) NA_real_ else { ia <- S[[i]]$l==ba; ib <- S[[j]]$l==bb; sum(ia&ib)/sum(ia|ib) } }
    prs[[length(prs)+1L]] <- data.table(cohort=cname,src=z$src,axis=ax,a=names(S)[i],b=names(S)[j],
      j_plain=v["plain"],j_wt=v["wt"],j_union=ju,hub_union=length(intersect(ha,hb)),
      n_sig_a=length(S[[i]]$sig),n_sig_b=length(S[[j]]$sig),j_best=bj) }
  P <- rbindlist(prs)

  ## strengthening 4 inputs: per-gene stability over the 12 settings
  cnt <- integer(p); kml <- vector("list",p)
  for(i in seq_len(nrow(G))){ s <- S[[i]]; if(!length(s$sig)) next
    idx <- which(s$l %in% s$sig); if(!length(idx)) next
    me <- svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
    km <- abs(as.numeric(cor(X[,idx,drop=FALSE],me)))
    cnt[idx] <- cnt[idx]+1L
    for(u in seq_along(idx)) kml[[idx[u]]] <- c(kml[[idx[u]]],km[u]) }
  STB <- data.table(gene=gn,cnt=cnt,kme_med=sapply(kml,function(v) if(length(v)) median(v) else NA_real_))
  STB[,score:=(cnt/nrow(G))*fifelse(is.na(kme_med),0,kme_med)]

  ## single-setting baseline: signed, mch 0.45, power p0
  ib <- which(G$type=="signed" & G$mch==.45 & G$dp==0L)[1]
  sb <- S[[ib]]; base <- NULL
  if(!is.na(sb$best)){ idx <- which(sb$l==sb$best)
    me <- svd(scale(X[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
    km <- abs(as.numeric(cor(X[,idx,drop=FALSE],me)))
    base <- data.table(gene=gn[idx],kme=km)[order(-kme)] }

  D <- as.list(desc(X,C,ev,edge))
  saveRDS(list(cohort=cname,src=z$src,N=N,p=p,p0=p0,gn=gn,G=G,
               L=do.call(cbind,lapply(S,`[[`,"l")), sig=lapply(S,`[[`,"sig"),
               best=sapply(S,`[[`,"best"), stab=STB, base=base, desc=D,
               n_sig_settings=sum(sapply(S,function(s) length(s$sig)>0))),
          sprintf("results/multiverse51/rds/%s.rds",cname))

  sm <- data.table(cohort=cname,src=z$src,N=N,p=p,p0=p0,
    j_type_wt   = median(P[axis=="type",  j_wt],na.rm=TRUE),
    j_type_plain= median(P[axis=="type",  j_plain],na.rm=TRUE),
    j_mch_wt    = median(P[axis=="mch",   j_wt],na.rm=TRUE),
    j_pow_wt    = median(P[axis=="power", j_wt],na.rm=TRUE),
    j_union_type= median(P[axis=="type",  j_union],na.rm=TRUE),
    hub_type    = median(P[axis=="type",  hub_union],na.rm=TRUE),
    j_best_type = median(P[axis=="type",  j_best],na.rm=TRUE),
    n_sig_settings = sum(sapply(S,function(s) length(s$sig)>0)),
    n_stable = sum(STB$cnt>=9L), n_dm_base = if(is.null(base)) 0L else nrow(base),
    modules_med = as.numeric(median(sapply(S,function(s) length(setdiff(unique(s$l),0))))))
  sm <- cbind(sm,as.data.table(D))
  list(sm=sm,pairs=P) }

CO <- c(TY,GEOC,NCC)
if(nzchar(Sys.getenv("CO_ONLY"))) CO <- strsplit(Sys.getenv("CO_ONLY"),",")[[1]]
cat("cohorts:",length(CO),"\n"); flush.console()
RES <- mclapply(CO,function(cc){ cat("== ",cc,"\n"); flush.console()
  tryCatch(one(cc),error=function(e) list(sm=data.table(cohort=cc,err=conditionMessage(e)),pairs=NULL))
}, mc.cores=6, mc.preschedule=FALSE)
SM <- rbindlist(lapply(RES,`[[`,"sm"),fill=TRUE)
PR <- rbindlist(lapply(RES,`[[`,"pairs"),fill=TRUE)
if(!"err" %in% names(SM)) SM[,err:=NA_character_]
fwrite(SM,"results/multiverse51/summary51.csv"); fwrite(PR,"results/multiverse51/pairs51.csv")

cat("\n===== STRENGTHENING 1+2 : whole-network agreement =====\n")
cat("failed cohorts:",SM[!is.na(err),.N],"\n"); if(SM[!is.na(err),.N]) print(SM[!is.na(err),.(cohort,err)])
ok <- SM[is.na(err)]
cat("\nPRIMARY  median j_net (size-weighted) when only the network TYPE is switched:\n")
cat("  all cohorts (n=",ok[!is.na(j_type_wt),.N],") = ",round(median(ok$j_type_wt,na.rm=TRUE),4),"\n",sep="")
cat("  <0.5 -> module structure itself is replaced ; 0.5-0.8 -> mixed ; >=0.8 -> reviewer is right\n")
print(ok[,.(cohorts=.N,j_type_wt=round(median(j_type_wt,na.rm=TRUE),4),j_type_plain=round(median(j_type_plain,na.rm=TRUE),4),
            j_mch_wt=round(median(j_mch_wt,na.rm=TRUE),4),j_pow_wt=round(median(j_pow_wt,na.rm=TRUE),4),
            j_union=round(median(j_union_type,na.rm=TRUE),4),hub=round(as.numeric(median(hub_type,na.rm=TRUE)),2),
            j_best=round(median(j_best_type,na.rm=TRUE),4)),by=src])
cat("\nby axis, all cohorts pooled (median of pairwise j_wt):\n")
print(PR[,.(pairs=.N,j_wt=round(median(j_wt,na.rm=TRUE),4),j_plain=round(median(j_plain,na.rm=TRUE),4),
            j_union=round(median(j_union,na.rm=TRUE),4),hub20=round(as.numeric(median(hub_union,na.rm=TRUE)),2)),by=axis])

cat("\n===== STRENGTHENING 3 : what predicts collapse =====\n")
cat("pre-registered prediction: higher neg_frac -> lower j_type_wt (negative rho)\n")
vars <- c("neg_frac","neg_mean","r_q01","lam1_frac","near_edge","gap_ratio")
ct <- rbindlist(lapply(vars,function(v){ x <- ok[[v]]; y <- ok$j_type_wt; k <- is.finite(x)&is.finite(y)
  if(sum(k)<8) return(data.table(var=v,n=sum(k),rho=NA_real_,p=NA_real_))
  r <- suppressWarnings(cor.test(x[k],y[k],method="spearman"))
  data.table(var=v,n=sum(k),rho=unname(r$estimate),p=unname(r$p.value)) }))
ct[,q:=p.adjust(p,"BH")]
print(ct[,.(var,n,rho=round(rho,3),p=signif(p,3),q_BH=signif(q,3))])
cat("\nPRIMARY (strengthening 3): neg_frac rho =",round(ct[var=="neg_frac",rho],3),
    " q =",signif(ct[var=="neg_frac",q],3),
    "\n  significant (q<0.05) and rho<=-0.4 -> neg_frac predicts collapse ; otherwise NOT predicted\n")

cat("\n===== retention (pre-registered trade-off check) =====\n")
print(ok[,.(cohorts=.N,n_stable_med=as.numeric(median(n_stable)),
            frac_ge20=round(mean(n_stable>=20),3),
            sig_settings_med=as.numeric(median(n_sig_settings))),by=src])
cat("all cohorts: n_stable median",as.numeric(median(ok$n_stable)),
    " ; reaching 20 hubs:",round(mean(ok$n_stable>=20),3),"\n")
cat("\ndone\n")
