# Does the soft-power cliff move with the correlation estimator? Rules: results/check/判定基準_相関推定量_計算前.md (B)
s127 <- readLines("./scripts/127_unsigned.R")
eval(parse(text=s127[1:(grep("^one <- function",s127)-1)]))
s144 <- readLines("scripts/144_estimators.R"); eval(parse(text=s144[grep("^lw <- ",s144):(grep("^PWU <- ",s144)-1)]))
dir.create("results/estimators",showWarnings=FALSE)
one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; p <- q$p; N <- q$n
  if(q$cond=="outlier"){ set.seed(q$seed+7L); s <- apply(X,2,sd); H <- matrix(rbinom(N*p,1,.01)*sample(c(-6,6),N*p,TRUE),N,p); X <- X+sweep(H,2,s,"*") }
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0); edge <- max((1+sqrt(p/N))^2,shmax(Z,5))
  Cs <- list(pearson=clean(ee,"raw",edge,p,N)$C,bicor=WGCNA::bicor(X,maxPOutliers=.1),spearman=cor(apply(X,2,rank)),
             lw=lw(scale(X)*sqrt(N/(N-1)))$C,mp_trunc=clean(ee,"trunc",edge,p,N)$C)
  out <- list(); for(e in names(Cs)){ C <- tidy(Cs[[e]]); for(ty in c("signed","unsigned")) for(P in PWS){
    l0 <- tryCatch(cut_t(C,X,P,ty),error=function(z) NULL); if(is.null(l0)) next
    out[[length(out)+1L]] <- cbind(data.table(est=e,type=ty,power=P),ev2(mmerge(l0,X,.45),g$truth)) } }
  rbindlist(out,fill=TRUE) }
G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261215L+900000L+.I]
G <- rbind(cbind(G,cond="normal"),cbind(G,cond="outlier"))
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i],one(G[i])),error=function(z) cbind(G[i],err=conditionMessage(z))),mc.cores=20,mc.preschedule=FALSE),fill=TRUE)
if(!"err"%in%names(R)) R[,err:=NA_character_]; fwrite(R,"results/estimators/cliff_sweep.csv"); print(R[!is.na(err),.N,by=.(cond,err)]); R <- R[is.na(err)]
W <- R[,.(ari=mean(ari)),by=.(cond,est,type,power)]
S <- W[order(power),{ b <- max(ari); pb <- power[which.max(ari)]; z <- power[ari<b/2 & power>=pb]; .(best=round(b,3),at=pb,Pstar=if(length(z)) as.integer(min(z)) else NA_integer_,
  ari_FAQ=round(ari[power==(if(type=="signed") 12L else 6L)],3)) },by=.(cond,type,est)]
print(S[order(cond,type)]); fwrite(S,"results/estimators/cliff_summary.csv"); cat("\nPOSITIVE CONTROL expects normal/pearson: signed 14, unsigned 6\n")
for(cc in c("normal","outlier")) for(ty in c("signed","unsigned")){ cat("\n",cc,ty,"\n"); print(dcast(W[cond==cc&type==ty],power~est,value.var="ari"),digits=2) }
cat("\ndone\n")
