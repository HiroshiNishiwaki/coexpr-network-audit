# Two feasibility probes for automatic parameter selection.
# (1) raw gene-wise-shuffled matrices: at which soft power does module count fall to zero?
# (2) k = eigenvalues above the MP / shuffle edge, plus a parallel-analysis count.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
dir.create("results/probe",showWarnings=FALSE)
PW <- 1:18

# module count from a correlation matrix, reported before and after the kME cleanup
nmods <- function(C,X,P){ A <- ((1+C)/2)^P; dimnames(A) <- NULL
  TM <- TOMsimilarity(A,TOMType="signed",verbose=0); d <- 1-TM; rm(TM,A); gc()
  h <- fastcluster::hclust(as.dist(d),"average")
  l0 <- as.integer(dynamicTreeCut::cutreeDynamic(h,distM=d,deepSplit=2,minClusterSize=30,
          cutHeight=.995,pamRespectsDendro=TRUE,verbose=0)); rm(d); gc()
  pre <- nm(l0); l <- l0
  if(any(l>0)) for(k in setdiff(unique(l),0)){ i <- which(l==k)
    sv <- svd(scale(X[,i]),nu=1,nv=0)$u[,1]; r <- as.numeric(cor(X[,i],sv)); if(mean(r)<0) r <- -r
    if(sum(r>.5)<10) l[i] <- 0L else { l[i[r<.3]] <- 0L; if(sum(l==k)<30) l[l==k] <- 0L } }
  c(pre=pre,post=nm(l)) }

# k and parallel analysis
spec <- function(X){ Z <- zs5(X); n <- nrow(Z); p <- ncol(Z)
  ev <- pmax(eigen(crossprod(Z)/n,symmetric=TRUE,only.values=TRUE)$values,0)
  SH <- sapply(1:5,function(b){ Zs <- apply(Z,2,sample)
    pmax(eigen(crossprod(Zs)/n,symmetric=TRUE,only.values=TRUE)$values,0) })
  mp <- (1+sqrt(p/n))^2; shm <- max(SH[1,]); edge <- max(mp,shm)
  pa <- sum(ev > rowMeans(SH))                       # parallel analysis, order statistic by order statistic
  data.table(n=n,p=p,mp=round(mp,3),shuffle_max=round(shm,3),edge=round(edge,3),
    k_mp=sum(ev>mp),k_edge=sum(ev>edge),k_parallel=pa,lam1=round(ev[1],1)) }

## ---- simulation -----------------------------------------------------------
SIM <- rbindlist(lapply(c(200L,800L),function(nn) rbindlist(lapply(1:3,function(r){
  g <- gen3(nn,2000L,.30,20261216L+700000L+nn*10+r)
  Zs <- apply(zs5(g$X),2,sample); Cs <- crossprod(Zs)/nn      # RAW shuffled correlation (no truncation)
  Xs <- Zs
  mm <- t(sapply(PW,function(pw) tryCatch(nmods(Cs,Xs,pw),error=function(z) c(pre=NA,post=NA))))
  cbind(data.table(data=sprintf("sim_n%d_r%d",nn,r),power=PW),as.data.table(mm)) }))))
fwrite(SIM,"results/probe/shuffle_modules_sim.csv")
cat("== (1) modules found in RAW SHUFFLED simulated data, by soft power ==\n")
print(dcast(SIM,power~data,value.var="post"))
cat("--- before the kME cleanup ---\n"); print(dcast(SIM,power~data,value.var="pre"))
cat("\nsmallest power giving 0 modules (after cleanup):\n")
print(SIM[,.(first_zero=if(any(post==0,na.rm=TRUE)) min(power[post==0]) else NA_integer_),by=data])

SIMK <- rbindlist(lapply(c(200L,800L),function(nn) rbindlist(lapply(c(.15,.30),function(rh)
  cbind(data.table(data=sprintf("sim_n%d_rho%.2f",nn,rh),truth=length(SIZES)),
        spec(gen3(nn,2000L,rh,20261216L+700000L+nn)$X))))))
cat("\n== (2) k on simulated data (truth = 8 modules) ==\n"); print(SIMK)
fwrite(SIMK,"results/probe/k_sim.csv")

## ---- TCGA ------------------------------------------------------------------
tc <- tryCatch({
  s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
  e41 <- new.env(); eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1]),envir=e41)
  s50 <- readLines("scripts/50_strategy.R")
  eval(parse(text=paste(s50[grep("^loadT <-",s50):(grep("^wg <- function",s50)-1)],collapse="\n")),envir=e41)
  e41$loadT },error=function(z){ cat("loadT unavailable:",conditionMessage(z),"\n"); NULL })

if(!is.null(tc)){
  ty <- c("HNSC",readLines("data/types.txt")); ty <- unique(ty)
  K <- rbindlist(mclapply(ty,function(t) tryCatch(cbind(data.table(type=t),spec(tc(t,2000))),
    error=function(z) data.table(type=t,n=NA_integer_)),mc.cores=min(nc,8)),fill=TRUE)
  fwrite(K,"results/probe/k_tcga.csv")
  cat("\n== (2) k across TCGA cancers ==\n"); print(K[order(-n)])
  cat("\nsummary of k_edge:\n"); print(K[!is.na(n),.(min=min(k_edge),q25=quantile(k_edge,.25),median=median(k_edge),
    q75=quantile(k_edge,.75),max=max(k_edge))])
  # four cancers spanning the sample-size range, chosen by quartile of N (rule fixed before looking at k)
  KK <- K[!is.na(n)][order(n)]; pick <- KK$type[unique(pmax(1,round(c(.1,.4,.7,1)*nrow(KK))))]
  cat("\ncancers probed for check (1):",paste(pick,collapse=", "),"\n"); flush.console()
  TS <- rbindlist(mclapply(pick,function(t){ X <- tc(t,2000); Zs <- apply(zs5(X),2,sample)
    Cs <- crossprod(Zs)/nrow(Zs)
    mm <- t(sapply(PW,function(pw) tryCatch(nmods(Cs,Zs,pw),error=function(z) c(pre=NA,post=NA))))
    cbind(data.table(data=t,power=PW),as.data.table(mm)) },mc.cores=min(nc,4)),fill=TRUE)
  fwrite(TS,"results/probe/shuffle_modules_tcga.csv")
  cat("\n== (1) modules in RAW SHUFFLED TCGA data, by soft power (after cleanup) ==\n")
  print(dcast(TS,power~data,value.var="post"))
  cat("--- before cleanup ---\n"); print(dcast(TS,power~data,value.var="pre"))
  cat("\nsmallest power giving 0 modules:\n")
  print(TS[,.(first_zero=if(any(post==0,na.rm=TRUE)) min(power[post==0]) else NA_integer_),by=data])
}
cat("\ndone 116_probe\n")
