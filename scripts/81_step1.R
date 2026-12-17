# Step 1: per-cancer geometry (n, p/n, MP edge, K) + module structure at the auto power, raw vs trunc.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
dir.create("results/pancan_rw",showWarnings=FALSE); ty <- c("HNSC",readLines("data/types.txt")); set.seed(20261223)
desc <- function(l){ k <- setdiff(sort(unique(l)),0); sz <- sapply(k,function(j) sum(l==j))
  list(modules=length(k), maxsize=if(length(sz)) max(sz) else 0L, maxfrac=if(length(sz)) max(sz)/length(l) else 0,
       assigned=mean(l>0), medsize=if(length(sz)) as.numeric(median(sz)) else NA_real_) }
one <- function(t){ X <- loadT(t,2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); CT <<- t
  e <- eig(X); s <- svdv(X); mp <- (1+sqrt(p/N))^2; sh <- shmax(s$Z,5); edge <- max(mp,sh); Kc <- sum(e$values>edge)
  ## communality after truncation, before any renormalization
  Ct <- e$vectors[,seq_len(max(Kc,1)),drop=FALSE]; h <- as.numeric((Ct^2)%*%e$values[seq_len(max(Kc,1))])
  h0 <- sum(e$values[seq_len(max(Kc,1))])/p                       # noise-level communality
  of <- official(X); pa <- if(is.na(of$P)) 12 else of$P
  CM <- list(raw=clean(e,"raw")$C, trunc=clean(e,"trunc",edge)$C)
  d <- rbindlist(lapply(names(CM),function(m){ l <- fromcor(CM[[m]],X,pa)$l; as.data.table(c(list(method=m),desc(l))) }))
  cbind(data.table(type=t,N=N,p=p,pn=p/N,mp=mp,shuffle=sh,edge=edge,K=Kc,ev1=e$values[1],
    auto_power=pa,auto_est=isTRUE(of$est),h_noise=h0,h_med=median(h),h_lowfrac=mean(h<h0)),d) }
R <- mclapply(ty,function(t) tryCatch(one(t),error=function(e) data.table(type=t,method="ERR",err=conditionMessage(e))),mc.cores=6,mc.preschedule=FALSE)
G <- rbindlist(R,fill=TRUE); fwrite(G,"results/pancan_rw/step1_geom.csv"); print(G[method=="ERR"])
print(G[method!="ERR"][order(N)],nrows=70); cat("done step1\n")
