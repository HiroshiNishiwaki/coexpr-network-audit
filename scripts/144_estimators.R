# Does the choice of correlation estimator prevent the collapse? Rules: results/check/判定基準_相関推定量_計算前.md
s136 <- readLines("./scripts/136_multiverse51.R")
eval(parse(text=s136[1:(grep("^## ---- one cohort",s136)-1)]))
dir.create("results/estimators",showWarnings=FALSE)
lw <- function(Z){ n <- nrow(Z); p <- ncol(Z); S <- crossprod(Z)/n; m <- mean(diag(S)); s2 <- sum(S^2)
  d2 <- (s2-p*m^2)/p; b2 <- (sum(rowSums(Z^2)^2)/n^2 - s2/n)/p; b2 <- min(max(b2,0),d2)
  R <- (1-b2/d2)*S; diag(R) <- diag(R)+b2/d2*m; list(C=cov2cor(R),delta=b2/d2) }
tidy <- function(C){ dimnames(C) <- NULL; C[!is.finite(C)] <- 0; C <- pmin(pmax(C,-1),1); diag(C) <- 1; C }
PWU <- c(1:12,14,16,18)
pick <- function(S,pv) tryCatch(pickSoftThreshold.fromSimilarity(S,powerVector=pv,RsquaredCut=.8,verbose=0)$powerEstimate,error=function(e) NA)
one <- function(cn){ z <- getco(cn); X <- z$X; N <- nrow(X); p <- ncol(X)
  Z <- zs5(X); ev <- eigen(crossprod(Z)/N,symmetric=TRUE); ev$values <- pmax(ev$values,0)
  L <- lw(scale(X)*sqrt(N/(N-1)))
  Cs <- list(pearson=clean5(ev,"raw",(1+sqrt(p/N))^2,p,N)$C,
             bicor=WGCNA::bicor(X,maxPOutliers=.1), spearman=cor(apply(X,2,rank)), lw=L$C)
  rbindlist(lapply(names(Cs),function(e){ C <- tidy(Cs[[e]])
    pe <- pick((1+C)/2,PWG); p0 <- if(is.na(pe)) 18L else as.integer(pe)
    pu <- pick(abs(C),PWU); ps <- if(is.na(pe)) 12L else p0; pu2 <- if(is.na(pu)) 6L else as.integer(pu)
    memo <- new.env(); cut1 <- function(P,ty){ k <- paste(P,ty); if(is.null(memo[[k]])) memo[[k]] <- tryCatch(cutx(C,P,ty),error=function(x) integer(p)); memo[[k]] }
    lab <- function(P,ty,mc) tryCatch(mmerge(cut1(P,ty),X,mc),error=function(x) integer(p))
    J <- function(Ps,Pu,mc) unname(jnet(lab(Ps,"signed",mc),lab(Pu,"unsigned",mc))["wt"])
    D <- pmax(1L,p0+c(-2L,0L,2L)); g <- c(.25,.45)
    jt <- unlist(lapply(g,function(mc) sapply(D,function(P) J(P,P,mc))))
    jp <- unlist(lapply(c("signed","unsigned"),function(ty) sapply(g,function(mc) unname(jnet(lab(D[1],ty,mc),lab(D[3],ty,mc))["wt"]))))
    nm1 <- function(ty,P) length(setdiff(unique(lab(P,ty,.45)),0))
    md <- function(v) if(all(is.na(v))) NA_real_ else median(v,na.rm=TRUE)
    data.table(cohort=cn,src=z$src,N=N,est=e,delta=if(e=="lw") L$delta else NA_real_,p0=p0,p0_na=is.na(pe),pu=pu2,pu_na=is.na(pu),
      J_type=md(jt),J_type0=median(fifelse(is.na(jt),0,jt)),na_type=sum(is.na(jt)),J_pow=md(jp),
      J_faq=md(sapply(g,function(mc) J(12L,6L,mc))),J_own=md(sapply(g,function(mc) J(ps,pu2,mc))),
      mod_s=nm1("signed",p0),mod_u=nm1("unsigned",p0),mod_u_own=nm1("unsigned",pu2)) })) }
CO <- c(TY,GEOC,NCC)
RES <- mclapply(CO,function(cc){ cat("==",cc,"\n"); tryCatch(one(cc),error=function(e) data.table(cohort=cc,err=conditionMessage(e))) },mc.cores=8,mc.preschedule=FALSE)
R <- rbindlist(RES,fill=TRUE); if(!"err"%in%names(R)) R[,err:=NA_character_]
fwrite(R,"results/estimators/real51.csv"); print(R[!is.na(err),.(cohort,err)]); R <- R[is.na(err)]
o <- fread("results/multiverse51/summary51.csv"); k <- merge(R[est=="pearson",.(cohort,J_type)],o[,.(cohort,j_type_wt)],by="cohort")
cat("\nPOSITIVE CONTROL: n",nrow(k)," max|diff| from summary51 =",max(abs(k$J_type-k$j_type_wt),na.rm=TRUE)," NA mismatch",sum(is.na(k$J_type)!=is.na(k$j_type_wt)),"\n")
q <- function(x) round(median(x,na.rm=TRUE),3)
cat("\nmedians over cohorts:\n"); print(R[,.(n=sum(!is.na(J_type)),J_type=q(J_type),J_type_NA0=q(J_type0),na_pairs=sum(na_type),J_pow=q(J_pow),J_faq=q(J_faq),n_faq=sum(!is.na(J_faq)),J_own=q(J_own),n_own=sum(!is.na(J_own)),p0=q(p0),pu=q(pu),p0_na=sum(p0_na),pu_na=sum(pu_na),mod_s=q(mod_s),mod_u=q(mod_u),mod_u_own=q(mod_u_own),delta=q(delta)),by=est])
for(v in c("J_type","J_type0","J_pow","J_faq","J_own")){ W <- dcast(R,cohort~est,value.var=v); pv <- c(); dd <- c(); nn <- c()
  for(e in c("bicor","spearman","lw")){ d <- W[[e]]-W$pearson; d <- d[is.finite(d)]; nn[e] <- length(d); dd[e] <- median(d); pv[e] <- wilcox.test(d,exact=FALSE)$p.value }
  cat("\n",v,"vs pearson\n"); print(data.table(est=names(pv),n=nn,med_diff=round(dd,3),p=signif(pv,3),holm=signif(p.adjust(pv,"holm"),3))) }
cat("\ndone\n")
