# Is there a spectral gap in real data? Rules frozen in results/check/判定基準_連続スペクトル_計算前.md.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
clean5 <- clean; zs5 <- zs; shmax5 <- shmax
dir.create("results/spectrum",showWarnings=FALSE)
NTOP <- 2000L

spec1 <- function(X,src,co){ n <- nrow(X); p <- ncol(X)
  Z <- zs5(X); ee <- eigen(crossprod(Z)/n,symmetric=TRUE); v <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/n))^2, shmax5(Z,5)); k <- sum(v>edge)
  above <- v[v>edge]
  near <- sum(v>=edge & v<=1.5*edge)                       # eigenvalues sitting just above the edge
  gap <- if(k>=1 && k<p) v[k]/v[k+1] else NA_real_
  sl <- NA_real_; r2 <- NA_real_
  if(k>=5){ y <- log(above); x <- log(seq_along(above)); f <- lm(y~x); sl <- coef(f)[2]; r2 <- summary(f)$r.squared }
  bulk <- v[v<=edge]
  ks <- if(length(bulk)>20){ q <- p/n; a <- (1-sqrt(q))^2; b <- (1+sqrt(q))^2
    gr <- seq(max(a,1e-6),b,length.out=2000)
    dens <- sqrt(pmax(b-gr,0)*pmax(gr-a,0))/(2*pi*q*gr); cdf <- cumsum(dens)/sum(dens)
    max(abs(approx(gr,cdf,xout=sort(bulk),rule=2)$y - seq_along(bulk)/length(bulk)))
  } else NA_real_
  data.table(source=src,cohort=co,n=n,p=p,edge=edge,k=k,
    near_edge=near, near_frac=near/p, gap_ratio=gap, lam_k_over_edge=if(k>=1) min(above)/edge else NA_real_,
    tail_slope=sl, tail_r2=r2, mp_ks=ks, lam1_frac=v[1]/sum(v)) }

OUT <- list()
## artificial data, the same generator used throughout
for(nn in c(200L,800L)) for(rr in c(.15,.30)) for(rep in 1:3){
  g <- gen3(nn,2000L,rr,20261215L+900000L+nn+rep)
  OUT[[length(OUT)+1L]] <- spec1(g$X,"artificial",sprintf("gen3_n%d_rho%.2f_%d",nn,rr,rep)) }
cat("artificial done\n"); flush.console()
## TCGA
s13 <- readLines("scripts/113_tcga_auto.R")
e13 <- new.env(); eval(parse(text=paste(s13[1:(grep("^## ---- the frozen rule",s13)-1)],collapse="\n")),e13)
ty <- c("HNSC",readLines("data/types.txt"))
OUT <- c(OUT,mclapply(ty,function(t) tryCatch(spec1(e13$loadT(t,NTOP),"TCGA",t),
  error=function(e) data.table(source="TCGA",cohort=t,n=NA_integer_)),mc.cores=6))
cat("TCGA done\n"); flush.console()
## external GEO
s14 <- readLines("scripts/114_ext_auto.R")
e14 <- new.env(); eval(parse(text=paste(s14[1:(grep("^gl <- strsplit",s14)-1)],collapse="\n")),e14)
OUT <- c(OUT,mclapply(e14$COH,function(co) tryCatch(spec1(e14$prep(co),"GEO_ext",co),
  error=function(e) data.table(source="GEO_ext",cohort=co,n=NA_integer_)),mc.cores=6))
## non-cancer
s128 <- readLines("scripts/128_noncancer.R")
e28 <- new.env(); eval(parse(text=paste(s128[1:(grep("^cmats <- function",s128)-1)],collapse="\n")),e28)
OUT <- c(OUT,lapply(names(e28$LOAD),function(co) tryCatch(spec1(e28$prep(co),"non_cancer",co),
  error=function(e) data.table(source="non_cancer",cohort=co,n=NA_integer_))))
cat("all done\n"); flush.console()

S <- rbindlist(OUT,fill=TRUE)
fwrite(S,"results/spectrum/spectra.csv")
D <- S[!is.na(n)]
cat("\n== per cohort ==\n")
print(D[,.(source,cohort,n,k,near_edge,near_frac=round(near_frac,4),gap=round(gap_ratio,3),
  tail_slope=round(tail_slope,3),tail_r2=round(tail_r2,3),mp_ks=round(mp_ks,3))][order(source,-near_edge)])
cat("\n== group medians ==\n")
M <- D[,.(cohorts=.N,n=as.numeric(round(median(n))),k=as.numeric(median(k)),near_edge=as.numeric(median(near_edge)),
  near_frac=round(median(near_frac),4),gap=round(median(gap_ratio,na.rm=TRUE),3),
  tail_slope=round(median(tail_slope,na.rm=TRUE),3),tail_r2=round(median(tail_r2,na.rm=TRUE),3),
  mp_ks=round(median(mp_ks,na.rm=TRUE),3)),by=source]
print(M)
a <- M[source=="artificial",near_edge]
cat("\nPRIMARY: eigenvalues in [edge, 1.5*edge], real vs artificial (medians)\n")
for(s in setdiff(M$source,"artificial")) cat(sprintf("  %-11s %.1f vs %.1f  ratio %.2f\n",s,
  M[source==s,near_edge],a,M[source==s,near_edge]/a))
cat("  >=3x -> no spectral gap in real data ; 1.5-3x -> indecisive ; <1.5x -> hypothesis rejected\n")
## secondary: does the gap predict where the prescription helped?
if(file.exists("results/phase/phase.csv")){ P <- fread("results/phase/phase.csv")[!is.na(gain),.(source,cohort,gain)]
  Q <- merge(D,P,by=c("source","cohort"))
  for(s in unique(Q$source)){ z <- Q[source==s & is.finite(gap_ratio)]
    if(nrow(z)>4) cat(sprintf("\n%s (n=%d): Spearman(gain, gap_ratio)=%.3f  (gain, near_edge)=%.3f\n",s,nrow(z),
      cor(z$gain,z$gap_ratio,method="spearman"),cor(z$gain,z$near_edge,method="spearman"))) } }
