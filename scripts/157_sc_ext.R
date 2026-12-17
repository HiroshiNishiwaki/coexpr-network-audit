# Extended single-cell validation. Rules: 判定基準_単一細胞拡張_計算前.md (追記1-3)
src <- readLines("./scripts/140_hdwgcna.R"); eval(parse(text=src[seq_len(grep("stage 1 : descriptors",src)-1L)]))
library(parallel); s <- readLines("scripts/151_denoise_merge.R"); eval(parse(text=s[grep("^splitu <- ",s):(grep("^one <- ",s)-1)]))
s2 <- readLines("scripts/138_pathway_targets.R"); grab <- function(a,b) eval(parse(text=s2[grep(a,s2)[1]:(grep(b,s2)[1]-1L)]),envir=globalenv()); NTOP3 <- 3L
grab("^rdgmt <- ","^COL <- list"); grab("^top3 <- ","^jac <- ")
COL <- list(GOBP=rdgmt("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"),KEGG=rdgmt("data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt")); stopifnot(!sapply(COL,is.null))
S <- "./scratch/sc_ext/sel/"; dir.create("results/sc_ext",showWarnings=FALSE); DD <- sub("\\.rds$","",list.files(S,"^GSE.*rds$")); cat("datasets",length(DD),DD,"\n")
lineage <- function(x) sapply(x,function(z){ g <- function(p) grepl(p,z,ignore.case=TRUE)
  if(g("^lymphoid$")) NA_character_ else if(g("endothel|^tec$")) "endo" else if(g("t.?cells?$|t lymph|cd4|cd8|treg|^nk|tnk")&&!g("mast")) "TNK" else if(g("^b|b.?cells?|b lymph|plasma")&&!g("basal")) "B" else
  if(g("myelo|mono|macroph|^tam$|^dc$|dendritic")) "myeloid" else if(g("oligo|astro|^opc|^mg$|microgl")) "glia" else if(g("neuron")) "neuron" else if(g("fibro|^caf|strom|pvl")) "stroma" else
  if(g("epi|malig|cancer|tumou?r|ciliated|^at[12]$|basal|club")) "epi" else NA_character_ },USE.NAMES=FALSE)
stopifnot(length(DD)==10L)
## ---- stage 1: metacells, descriptors, predictions ----
fu <- "results/sc_ext/units_X.rds"
if(!file.exists(fu)){
 R <- mclapply(DD,function(ds){ z <- readRDS(paste0(S,ds,".rds")); out <- list(); msg <- character(0)
  for(k in KS){ mc <- tryCatch(metacells(z$M,z$lab,k),error=function(e){ msg <<- c(msg,paste("metacell FAIL",ds,k,conditionMessage(e))); NULL }); if(is.null(mc)) next
   for(ct in z$types){ cells <- names(mc$grp)[mc$grp==ct]; if(length(cells)<40){ msg <- c(msg,paste("skip",ds,ct,k,length(cells))); next }
    X <- prep(as.matrix(mc$mat[,cells,drop=FALSE])); if(ncol(X)<200) next; N <- nrow(X); p <- ncol(X); set.seed(20261216)
    Z <- zs(X); lam <- pmax(eigen(crossprod(Z)/N,symmetric=TRUE,only.values=TRUE)$values,0); edge <- max((1+sqrt(p/N))^2,shmax(Z,5)); l1 <- lam[1]/sum(lam); ne <- sum(lam>=edge&lam<=1.5*edge)
    out[[length(out)+1L]] <- list(ds=ds,ct=ct,k=k,N=N,p=p,lam1_frac=l1,near_edge=ne,Jhat2=B0+B1*l1+B2*ne,X=X) } }
  list(out=out,msg=msg) },mc.cores=5,mc.preschedule=FALSE)
 ok <- sapply(R,function(r) is.list(r)&&!is.null(r$out)); if(any(!ok)){ print(DD[!ok]); print(R[!ok]) }; cat(unlist(lapply(R[ok],`[[`,"msg")),sep="\n"); UN <- do.call(c,lapply(R[ok],`[[`,"out")); saveRDS(UN,fu) } else UN <- readRDS(fu)
P <- rbindlist(lapply(UN,function(u) as.data.table(u[c("ds","ct","k","N","p","lam1_frac","near_edge","Jhat2")]))); P[,lin:=lineage(ct)]; fwrite(P,"results/sc_ext/predictions.csv"); cat("\n### PREDICTIONS WRITTEN BEFORE ANY J ###\n"); print(P,nrows=200,digits=3)
if(Sys.getenv("STAGE")=="1") quit("no")
## ---- stage 2 ----
pick <- function(Q,pv) tryCatch(pickSoftThreshold.fromSimilarity(Q,powerVector=pv,RsquaredCut=.8,verbose=0)$powerEstimate,error=function(e) NA)
kme <- function(X,ix) as.numeric(cor(X,svd(scale(X[,ix,drop=FALSE]),nu=1,nv=0)$u[,1]))
bigix <- function(l){ t <- table(l[l!=0]); if(!length(t)) integer(0) else which(l==as.integer(names(t)[which.max(t)])) }
one <- function(u){ set.seed(20261216); X <- u$X; gn <- colnames(X); p <- ncol(X); C <- cor(X); dimnames(C) <- NULL; v <- eigen(C,symmetric=TRUE)$vectors[,1]
 ps <- pick((1+C)/2,PWG); pu <- pick(abs(C),c(1:12,14,16,18)); p0 <- if(is.na(ps)) 18L else as.integer(ps); memo <- new.env()
 cc <- function(P,t){ q <- paste(P,t); if(is.null(memo[[q]])) memo[[q]] <- cutx(C,P,t); memo[[q]] }
 HS <- lapply(COL,function(cl){ h <- lapply(cl,intersect,gn); n <- lengths(h); h[n>=5&n<=500] })
 res <- rbindlist(lapply(c("faq","same"),function(m) rbindlist(lapply(c(.25,.45),function(mc){ w <- if(m=="faq") c(12L,6L) else c(p0,p0); ls <- mmerge(cc(w[1],"signed"),X,mc); lu <- mmerge(cc(w[2],"unsigned"),X,mc)
  sg <- integer(p); ks <- setdiff(unique(lu),0); for(k in ks){ ix <- which(lu==k); sg[ix] <- ifelse(kme(X[,ix,drop=FALSE],seq_along(ix))>0,1L,2L) }
  rnd <- mean(replicate(20,{ q <- sg; for(k in ks){ ix <- which(lu==k); q[ix] <- sg[ix][sample.int(length(ix))] }; unname(jnet(ls,splitu(lu,q))["wt"]) }))
  tp <- lapply(HS,function(h) list(top3(gn[bigix(ls)],gn,h),top3(gn[bigix(lu)],gn,h))); nm <- function(z) if(length(z)) z[1] else NA_character_
  data.table(ds=u$ds,ct=u$ct,k=u$k,mode=m,mch=mc,ps=ps,pu=pu,J=unname(jnet(ls,lu)["wt"]),J_split=unname(jnet(ls,splitu(lu,sg))["wt"]),J_rand=rnd,w=abs(sum(v))/sum(abs(v)),
   go_s=nm(tp$GOBP[[1]]),go_u=nm(tp$GOBP[[2]]),kg_s=nm(tp$KEGG[[1]]),kg_u=nm(tp$KEGG[[2]])) }))))
 aux <- NULL
 if(u$k==25){ G <- CJ(type=c("unsigned","signed"),mch=c(.25,.45),dp=c(-2L,0L,2L)); cnt <- integer(p); K <- vector("list",p); base <- NULL
  for(i in 1:nrow(G)){ l <- mmerge(cc(max(1L,p0+G$dp[i]),G$type[i]),X,G$mch[i]); ix <- bigix(l); if(!length(ix)) next; km <- abs(kme(X,ix)[ix]); cnt[ix] <- cnt[ix]+1L; for(a in seq_along(ix)) K[[ix[a]]] <- c(K[[ix[a]]],km[a])
   if(G$type[i]=="signed"&&G$mch[i]==.45&&G$dp[i]==0L) base <- ix }
  if(length(base)){ f <- svd(scale(X[,base,drop=FALSE]),nu=1,nv=0)$u[,1]; f <- f*sign(mean(cor(X[,base,drop=FALSE],f))); sk <- as.numeric(cor(X,f)); r <- rank(sk); ng <- length(base)
   pv <- lapply(HS,function(h){ ii <- lapply(h,match,gn); n <- lengths(ii); q <- sapply(ii,function(i) sum(i%in%base)); W <- sapply(ii,function(i) sum(r[i]))-n*(n+1)/2
    data.table(set=names(h),ora=phyper(q-1,n,p-n,ng,lower.tail=FALSE),con=pnorm((W-n*(p-n)/2-.5)/sqrt(n*(p-n)*(p+1)/12),lower.tail=FALSE),tie=runif(length(h))) })
   aux <- list(gn=gn,single=gn[base][order(-abs(sk[base]))],cont={ sc <- cnt/nrow(G)*sapply(K,function(x) if(length(x)) median(x) else 0); o <- order(-sc); gn[o][sc[o]>0] },pv=pv,nbase=ng) } }
 list(res=res,aux=aux) }
Z <- mclapply(UN,function(u) tryCatch(one(u),error=function(e) paste(u$ds,u$ct,u$k,conditionMessage(e))),mc.cores=14,mc.preschedule=FALSE); saveRDS(Z,"results/sc_ext/stage2.rds")
ok <- sapply(Z,is.list); cat("failed units",sum(!ok),"\n"); if(any(!ok)) print(Z[!ok])
R <- rbindlist(lapply(Z[ok],`[[`,"res")); fwrite(R,"results/sc_ext/sc_ext.csv")
source("scripts/158_sc_ext_stats.R")
