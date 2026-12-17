# Figure: where each module's eigenvalue sits relative to the Marchenko-Pastur edge (BBP picture),
# and which modules raw WGCNA loses. Uses the realistic generator gen3 and TCGA-HNSC.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax; cut05 <- cut0; mmerge5 <- mmerge
dir.create("results/bbp",showWarnings=FALSE)
REP <- 10L

one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs5(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  mp <- (1+sqrt(p/N))^2; edge <- max(mp, shmax5(Z,5))
  Cr <- clean5(ee,"raw",edge,p,N)$C; Ct <- clean5(ee,"trunc",edge,p,N)$C
  lr <- mmerge5(cut05(Cr,X,12L),X,.45); lt <- mmerge5(cut05(Ct,X,12L),X,.45)
  bj <- function(l,idx){ De <- lapply(setdiff(sort(unique(l)),0),function(k) which(l==k))
    if(!length(De)) 0 else max(sapply(De,jac1,b=idx)) }
  rbindlist(lapply(seq_along(SIZES),function(k){ idx <- which(truth==k)
    v <- rep(0,p); v[idx] <- 1/sqrt(length(idx))
    pr <- abs(as.numeric(crossprod(ee$vectors,v)))            # overlap of each eigenvector with the module
    i <- which.max(pr)
    data.table(n=N,rho=q$rho,rep=q$rep,module=k,size=SIZES[k],lambda=ee$values[i],overlap=pr[i],
      mp=mp,edge=edge,rel=ee$values[i]/edge,
      jac_raw=bj(lr,idx),jac_trunc=bj(lt,idx)) })) }

G <- CJ(n=c(200L,800L),p=2000L,rho=c(.15,.30),rep=1:REP); G[,seed:=20261216L+800000L+.I]
cat("runs:",nrow(G),"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(cbind(G[i,.(cond=.I)],one(G[i])),
  error=function(z) NULL),mc.cores=min(nc,20)),fill=TRUE)
fwrite(R,"results/bbp/bbp_modules.csv")
cat("\n== module eigenvalue relative to the noise edge, and recovery ==\n")
print(R[,.(runs=.N,lambda=round(mean(lambda),1),edge=round(mean(edge),2),rel=round(mean(rel),2),
  jac_raw=round(mean(jac_raw),3),jac_trunc=round(mean(jac_trunc),3)),by=.(n,size)][order(n,-size)])
cat("\n== correlation between (lambda/edge) and recovery ==\n")
cat(sprintf("raw   : Spearman rho = %.3f\n",cor(R$rel,R$jac_raw,method="spearman")))
cat(sprintf("trunc : Spearman rho = %.3f\n",cor(R$rel,R$jac_trunc,method="spearman")))
cat("\n== modules sitting within 2x the edge (the BBP danger zone) ==\n")
print(R[,.(frac_below_2x=round(mean(rel<2),3),jac_raw=round(mean(jac_raw),3),
  jac_trunc=round(mean(jac_trunc),3)),by=.(size)][order(-size)])

## ---- one representative spectrum, plus TCGA-HNSC --------------------------
q <- G[n==200&rho==.30][1]; g <- gen3(q$n,q$p,q$rho,q$seed)
Zq <- zs5(g$X); eq <- eigen(crossprod(Zq)/q$n,symmetric=TRUE); eq$values <- pmax(eq$values,0)
mpq <- (1+sqrt(q$p/q$n))^2
SP <- data.table(i=seq_along(eq$values),lambda=eq$values)
fwrite(SP,"results/bbp/spectrum_sim.csv")
hn <- tryCatch({ s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
  e41 <- new.env(); eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]),envir=e41)
  s50 <- readLines("scripts/50_strategy.R")
  eval(parse(text=paste(s50[grep("^loadT <-",s50):(grep("^wg <- function",s50)-1)],collapse="\n")),envir=e41)
  Xh <- e41$loadT("HNSC",2000); Zh <- zs5(Xh); eh <- eigen(crossprod(Zh)/nrow(Zh),symmetric=TRUE)
  list(v=pmax(eh$values,0),mp=(1+sqrt(ncol(Xh)/nrow(Xh)))^2,edge=max((1+sqrt(ncol(Xh)/nrow(Xh)))^2,shmax5(Zh,5)),
       n=nrow(Xh),p=ncol(Xh)) },error=function(z){ cat("HNSC panel failed:",conditionMessage(z),"\n"); NULL })
if(!is.null(hn)) fwrite(data.table(i=seq_along(hn$v),lambda=hn$v),"results/bbp/spectrum_hnsc.csv")

png("results/bbp/fig_bbp.png",width=1800,height=600,res=130)
par(mfrow=c(1,3),mar=c(4.5,4.5,3,1))
# A: simulated spectrum
plot(SP$i[1:60],SP$lambda[1:60],log="y",pch=19,cex=.8,xlab="eigenvalue rank",ylab="eigenvalue",
     main=sprintf("A. simulated spectrum (n=%d, p=%d)",q$n,q$p))
abline(h=mpq,col="red",lty=2,lwd=2)
md <- R[n==200&rho==.30,.(lam=mean(lambda)),by=.(size)][order(-lam)]
text(45,mpq*1.15,sprintf("MP edge = %.1f",mpq),col="red",cex=.9)
for(j in seq_len(nrow(md))) points(j,md$lam[j],col="blue",pch=1,cex=2)
legend("topright",c("eigenvalues","MP noise edge","true modules"),col=c("black","red","blue"),
       pch=c(19,NA,1),lty=c(NA,2,NA),bty="n",cex=.85)
# B: eigenvalue relative to edge vs recovery
rb <- R[,.(rel=mean(rel),jr=mean(jac_raw),jt=mean(jac_trunc)),by=.(n,size)]
plot(rb$rel,rb$jr,log="x",pch=19,col="darkorange",ylim=c(0,1),xlab="module eigenvalue / noise edge",
     ylab="best Jaccard with the true module",main="B. modules near the edge are the ones lost")
points(rb$rel,rb$jt,pch=17,col="steelblue")
abline(v=2,col="grey60",lty=3); abline(h=.5,col="grey60",lty=3)
text(rb$rel,rb$jr,labels=rb$size,pos=1,cex=.7,col="darkorange")
legend("bottomright",c("raw correlation","MP-truncated"),col=c("darkorange","steelblue"),pch=c(19,17),bty="n",cex=.85)
# C: real data
if(!is.null(hn)){ plot(1:60,hn$v[1:60],log="y",pch=19,cex=.8,xlab="eigenvalue rank",ylab="eigenvalue",
    main=sprintf("C. TCGA-HNSC (n=%d, p=%d)",hn$n,hn$p))
  abline(h=hn$mp,col="red",lty=2,lwd=2); abline(h=hn$edge,col="purple",lty=4,lwd=2)
  legend("topright",c(sprintf("MP edge = %.2f",hn$mp),sprintf("shuffle edge = %.2f",hn$edge),
    sprintf("%d eigenvalues above",sum(hn$v>hn$edge))),col=c("red","purple","black"),
    lty=c(2,4,NA),bty="n",cex=.85)
} else plot.new()
dev.off()
cat("\nwrote results/bbp/fig_bbp.png\n\ndone 115_bbp\n")
