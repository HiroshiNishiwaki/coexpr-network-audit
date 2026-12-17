# Mechanism figure: how residual noise eigenvalues distort the scale-free R^2 curve
# and push pickSoftThreshold past the power where module recovery peaks.
setwd(".")
s2 <- readLines("scripts/102_sim2.R")
eval(parse(text=s2[1:(grep("^runone <- function",s2)-1)]))   # helpers, gen3, ev2, SIZES, SMALL, LARGE
dir.create("results/mech",showWarnings=FALSE)
PWA <- c(1:10,seq(12,30,2)); PWF <- c(4:12,14,16,18)

# scale-free fit table for a correlation matrix, exactly as pickSoftThreshold reports it
sft <- function(C,mat,n,rep){ S <- (1+C)/2
  f <- pickSoftThreshold.fromSimilarity(S,powerVector=PWA,RsquaredCut=.8,verbose=0,blockSize=ncol(C))
  d <- as.data.table(f$fitIndices); setnames(d,make.names(names(d)))
  d[,`:=`(mat=mat,n=n,rep=rep,auto=f$powerEstimate)][] }

## ---- Part A: simulation, where we also know the truth ----
one <- function(q){ g <- gen3(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/N))^2, shmax(Z,5)); Kc <- sum(ee$values>edge)
  CM <- list(raw=clean(ee,"raw",edge,p,N)$C, trunc=clean(ee,"trunc",edge,p,N)$C)
  fit <- rbindlist(lapply(names(CM),function(m) sft(CM[[m]],m,q$n,q$rep)),fill=TRUE)
  perf <- rbindlist(lapply(names(CM),function(m) rbindlist(lapply(PWF,function(pw){
    f <- tryCatch(fromcor(CM[[m]],X,pw),error=function(z) NULL); if(is.null(f)) return(NULL)
    cbind(data.table(mat=m,n=q$n,rep=q$rep,power=pw),ev2(f$l,truth)) }))),fill=TRUE)
  list(fit=cbind(fit,K=Kc,edge=edge),perf=perf) }
G <- CJ(n=c(200,800),p=2000,rho=.3,rep=1:10); G[,seed:=20261215L+200000L+.I]
cat("sim runs:",nrow(G),"cores:",nc,"\n"); flush.console()
RL <- mclapply(seq_len(nrow(G)),function(i) tryCatch(one(G[i]),error=function(z) NULL),mc.cores=nc,mc.preschedule=FALSE)
RL <- RL[!sapply(RL,is.null)]
FIT <- rbindlist(lapply(RL,`[[`,"fit"),fill=TRUE); PERF <- rbindlist(lapply(RL,`[[`,"perf"),fill=TRUE)
fwrite(FIT,"results/mech/sim_sft.csv"); fwrite(PERF,"results/mech/sim_perf.csv")
r2c <- grep("SFT.R.sq|SFT\\.R\\.sq",names(FIT),value=TRUE)[1]
cat("\n== scale-free R^2 by power (simulation, mean over reps)\n")
print(dcast(FIT,Power~mat+n,value.var=r2c,fun.aggregate=function(x) round(mean(x),3)))
cat("\n== ARI by power (same runs)\n")
print(dcast(PERF,power~mat+n,value.var="ari",fun.aggregate=function(x) round(mean(x),3)))
cat("\n== auto-selected power vs power where ARI peaks\n")
ap <- unique(FIT[,.(mat,n,rep,auto)])
bp <- PERF[,.(best=power[which.max(ari)]),by=.(mat,n,rep)]
m <- merge(ap,bp,by=c("mat","n","rep"))
print(m[,.(runs=.N,auto=round(mean(auto,na.rm=TRUE),1),best_ARI_power=round(mean(best),1),
  gap=round(mean(auto-best,na.rm=TRUE),1)),by=.(mat,n)])
fwrite(m,"results/mech/sim_auto_vs_best.csv")

## ---- Part B: real data, TCGA-HNSC ----
clean5 <- clean; sft5 <- sft; zs5 <- zs; shmax5 <- shmax   # 41_rie.R redefines some of these
s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC",PGENES="2000")
ok <- tryCatch({ eval(parse(text=s41[1:(grep("^E0 <- eig\\(X\\)",s41)-1)])); TRUE },error=function(e){cat("real-data load failed:",conditionMessage(e),"\n");FALSE})
if(ok){ Xr <- X; p <<- ncol(Xr); N <<- nrow(Xr)
  er <- eigen(crossprod(zs5(Xr))/N,symmetric=TRUE); er$values <- pmax(er$values,0)
  edger <- max((1+sqrt(p/N))^2, shmax5(zs5(Xr),5)); Kr <- sum(er$values>edger)
  cat("\nTCGA-HNSC: N",N,"p",p,"edge",round(edger,2),"K",Kr,"\n")
  CMr <- list(raw=clean5(er,"raw",edger,p,N)$C, trunc=clean5(er,"trunc",edger,p,N)$C)
  FR2 <- rbindlist(lapply(names(CMr),function(m) sft5(CMr[[m]],m,N,1L)),fill=TRUE)
  fwrite(FR2,"results/mech/hnsc_sft.csv")
  cat("\n== scale-free R^2 by power (TCGA-HNSC)\n")
  print(dcast(FR2,Power~mat,value.var=r2c,fun.aggregate=function(x) round(mean(x),3)))
  cat("auto-selected power:\n"); print(unique(FR2[,.(mat,auto)])) }

## ---- figure ----
png("results/mech/fig_mechanism.png",width=1700,height=1300,res=150)
par(mfrow=c(2,2),mar=c(4.2,4.4,2.6,1.2))
pl <- function(d,vc,ylab,main,hl=NULL){ w <- dcast(d,Power~mat,value.var=vc,fun.aggregate=function(x) mean(x))
  matplot(w$Power,as.matrix(w[,-1]),type="o",pch=16,lty=1,lwd=2,col=c("#C0392B","#2471A3"),
    xlab="soft-thresholding power",ylab=ylab,main=main); if(!is.null(hl)) abline(h=hl,lty=3,col="grey40")
  legend("topright",legend=names(w)[-1],col=c("#C0392B","#2471A3"),lty=1,lwd=2,pch=16,bty="n") }
pl(FIT[n==200],r2c,expression(scale-free~R^2),"a  Simulation (n=200): scale-free fit",0.8)
w <- dcast(PERF[n==200],power~mat,value.var="ari",fun.aggregate=mean)
matplot(w$power,as.matrix(w[,-1]),type="o",pch=16,lty=1,lwd=2,col=c("#C0392B","#2471A3"),
  xlab="soft-thresholding power",ylab="ARI vs known modules",main="b  Simulation (n=200): actual recovery")
legend("topright",legend=names(w)[-1],col=c("#C0392B","#2471A3"),lty=1,lwd=2,pch=16,bty="n")
ap2 <- unique(FIT[n==200,.(mat,rep,auto)]); for(i in seq_len(nrow(ap2))) if(is.finite(ap2$auto[i]))
  abline(v=ap2$auto[i],col=ifelse(ap2$mat[i]=="raw","#C0392B","#2471A3"),lty=2)
if(exists("FR2")){ pl(FR2,r2c,expression(scale-free~R^2),"c  TCGA-HNSC: scale-free fit",0.8) } else plot.new()
pl(FIT[n==800],r2c,expression(scale-free~R^2),"d  Simulation (n=800): scale-free fit",0.8)
dev.off()
cat("\nfigure written: results/mech/fig_mechanism.png\n")
cat("\ndone 106_mechanism\n")
