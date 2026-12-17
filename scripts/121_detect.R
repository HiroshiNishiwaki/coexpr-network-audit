# Idea A: a detectability limit for co-expression modules.
# Compares the naive module eigenvalue 1+rho*(m-1) with the exact BBP/spike mapping
# lambda = l*(1 + gamma/(l-1)), gamma = p/n, and estimates the recovery threshold c
# (lambda / noise edge at which recovery crosses Jaccard 0.5) for raw and MP-truncated matrices.
setwd(".")
s9 <- readLines("scripts/109_auto.R")
eval(parse(text=s9[1:(grep("^## ---- one run",s9)-1)]))
dir.create("results/detect",showWarnings=FALSE)

# generator as gen3 but with module sizes scaled to p, and the realised within-module
# correlation of every gene returned so that l can be computed exactly
gen4 <- function(n,p,rho,seed){ set.seed(seed)
  sz <- pmax(10L,as.integer(round(SIZES*p/2000)))
  truth <- integer(p); i0 <- 0L
  for(k in seq_along(sz)){ j <- (i0+1):min(p,i0+sz[k]); if(i0>=p) break
    truth[j] <- k; i0 <- i0+sz[k] }
  E <- matrix(rt(n*p,df=3)/sqrt(3),n,p)
  Fm <- matrix(rnorm(n*length(sz)),n,length(sz))
  rv <- pmin(.9,pmax(.02,runif(p,rho*.5,rho*1.5)))
  for(k in seq_along(sz)){ i <- which(truth==k); for(j in i) E[,j] <- sqrt(rv[j])*Fm[,k]+sqrt(1-rv[j])*E[,j] }
  g1 <- scale(rnorm(n))[,1]; l1 <- rnorm(p,0,.35)
  g2 <- scale(as.numeric(factor(sample(1:3,n,TRUE))))[,1]; l2 <- ifelse(runif(p)<.5,.25,0)
  E <- E + outer(g1,l1) + outer(g2,l2)
  colnames(E) <- paste0("g",seq_len(p)); list(X=E,truth=truth,rv=rv) }

one <- function(q){ g <- gen4(q$n,q$p,q$rho,q$seed); X <- g$X; truth <- g$truth; p <- q$p; N <- q$n
  Z <- zs(X); ee <- eigen(crossprod(Z)/N,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  mp <- (1+sqrt(p/N))^2; edge <- max(mp, shmax(Z,5)); gam <- p/N
  Cr <- clean(ee,"raw",edge,p,N)$C; Ct <- clean(ee,"trunc",edge,p,N)$C
  lr <- mmerge(cut0(Cr,X,12L),X,.45); lt <- mmerge(cut0(Ct,X,12L),X,.45)
  bj <- function(l,idx){ De <- lapply(setdiff(sort(unique(l)),0),function(k) which(l==k))
    if(!length(De)) 0 else max(sapply(De,jac1,b=idx)) }
  ks <- setdiff(sort(unique(truth)),0)
  rbindlist(lapply(ks,function(k){ idx <- which(truth==k); m <- length(idx)
    rb <- mean(g$rv[idx])                                   # realised within-module correlation
    l_pop <- 1 + rb*(m-1)                                   # naive population module eigenvalue
    l_bbp <- if(l_pop>1+sqrt(gam)) l_pop*(1+gam/(l_pop-1)) else (1+sqrt(gam))^2   # exact spike mapping
    v <- rep(0,p); v[idx] <- 1/sqrt(m)
    pr <- abs(as.numeric(crossprod(ee$vectors,v))); i <- which.max(pr)
    data.table(n=N,p=p,rho=q$rho,rep=q$rep,module=k,size=m,rho_bar=rb,gamma=gam,
      l_naive=l_pop,l_bbp=l_bbp,lambda_obs=ee$values[i],overlap=pr[i],mp=mp,edge=edge,
      rel_obs=ee$values[i]/edge,rel_bbp=l_bbp/edge,
      jac_raw=bj(lr,idx),jac_trunc=bj(lt,idx)) })) }

G <- CJ(n=c(100L,200L,400L,800L),p=c(1000L,2000L,4000L),rho=c(.15,.30),rep=1:5)
G[,seed:=20261216L+500000L+.I]; G <- G[order(-p,-n)]
cat("runs:",nrow(G),"cores:",nc,"\n"); flush.console()
R <- rbindlist(mclapply(seq_len(nrow(G)),function(i) tryCatch(one(G[i]),error=function(z) NULL),
  mc.cores=min(nc,24)),fill=TRUE)
fwrite(R,"results/detect/detect_modules.csv")
cat("rows:",nrow(R),"\n")

cat("\n== how well do the two formulas predict the observed module eigenvalue? ==\n")
R[,`:=`(err_naive=lambda_obs-l_naive, err_bbp=lambda_obs-l_bbp)]
print(R[,.(runs=.N,obs=round(mean(lambda_obs),1),naive=round(mean(l_naive),1),bbp=round(mean(l_bbp),1),
  mae_naive=round(mean(abs(err_naive)),2),mae_bbp=round(mean(abs(err_bbp)),2)),by=.(p,n)][order(p,n)])
cat("\ncorrelation with the observed eigenvalue (all modules):\n")
cat(sprintf("  naive 1+rho*(m-1)        : Pearson %.4f, median relative error %+.3f\n",
  cor(R$l_naive,R$lambda_obs),median((R$l_naive-R$lambda_obs)/R$lambda_obs)))
cat(sprintf("  exact BBP l*(1+gamma/(l-1)): Pearson %.4f, median relative error %+.3f\n",
  cor(R$l_bbp,R$lambda_obs),median((R$l_bbp-R$lambda_obs)/R$lambda_obs)))
cat("\n-- by gamma = p/n (where the naive form is expected to break) --\n")
R[,gbin:=cut(gamma,c(0,2,5,10,50),labels=c("<2","2-5","5-10",">10"))]
print(R[,.(runs=.N,mae_naive=round(mean(abs(err_naive)),2),mae_bbp=round(mean(abs(err_bbp)),2),
  rel_naive=round(median((l_naive-lambda_obs)/lambda_obs),3),
  rel_bbp=round(median((l_bbp-lambda_obs)/lambda_obs),3)),by=gbin][order(gbin)])

cat("\n== recovery threshold c: lambda/edge at which Jaccard crosses 0.5 ==\n")
thr <- function(d,col){ y <- as.integer(d[[col]]>=.5); x <- log(d$rel_obs)
  if(length(unique(y))<2) return(NA_real_)
  f <- suppressWarnings(glm(y~x,family=binomial))
  exp(-coef(f)[1]/coef(f)[2]) }
cat(sprintf("all data: raw c = %.2f, truncated c = %.2f\n",thr(R,"jac_raw"),thr(R,"jac_trunc")))
cat("\n-- is c constant across n and p? --\n")
print(R[,.(modules=.N,c_raw=round(thr(.SD,"jac_raw"),2),c_trunc=round(thr(.SD,"jac_trunc"),2)),
  by=.(p,n),.SDcols=c("rel_obs","jac_raw","jac_trunc")][order(p,n)])
cat("\n-- by gamma --\n")
print(R[,.(modules=.N,c_raw=round(thr(.SD,"jac_raw"),2),c_trunc=round(thr(.SD,"jac_trunc"),2)),
  by=gbin,.SDcols=c("rel_obs","jac_raw","jac_trunc")][order(gbin)])
cat("\n== recovery vs lambda/edge, binned ==\n")
R[,rbin:=cut(rel_obs,c(0,1,1.3,2,3,5,10,1e6),labels=c("<1","1-1.3","1.3-2","2-3","3-5","5-10",">10"))]
print(R[,.(modules=.N,size=round(mean(size)),jac_raw=round(mean(jac_raw),3),
  jac_trunc=round(mean(jac_trunc),3),det_raw=round(mean(jac_raw>=.5),3),
  det_trunc=round(mean(jac_trunc>=.5),3)),by=rbin][order(rbin)])
cat("\ndone 121_detect\n")
