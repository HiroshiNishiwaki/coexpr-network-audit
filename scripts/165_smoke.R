source("./scripts/164_methods.R"); set.seed(1); n <- 200; p <- 2000; tr <- rep(0,p); tr[1:800] <- rep(1:8,each=100); F <- matrix(rnorm(n*8),n); X <- matrix(rnorm(n*p),n); for(i in 1:800) X[,i] <- sqrt(.4)*F[,tr[i]]+sqrt(.6)*X[,i]; colnames(X) <- paste0("G",1:p)
tg <- function(k) c(sample(which(tr==k),40),sample(p,60)); T_chip <- c(lapply(1:40,function(i) paste0("G",unique(tg((i-1)%%8+1)))),lapply(1:40,function(i) paste0("G",sample(p,100)))); names(T_chip) <- paste0("T",1:80); T_per <- T_chip
t0 <- Sys.time(); O <- runall(X); print(attr(O,"k")); print(Sys.time()-t0); for(m in names(O)) cat(m,"modules",sapply(O[[m]],function(o) length(o$mods)),"\n")
M <- tmat(T_chip,colnames(X)); R <- curve(M); cat("curveball margins kept",all(rowSums(R)==rowSums(M)),all(colSums(R)==colSums(M)),"cells changed",mean(R[M>0]==0),"\n")
for(m in names(O)){ s <- sigset(hyp(O[[m]][[3]]$mods,M)); cat(m,"true hit",sum(s<=40),"/40 false",sum(s>40),"/40\n") }
S <- score(O,X); print(S[,.(turn=mean(turn,na.rm=TRUE),net=mean((net_a+net_b)/2),hit=mean(hit_a)),by=.(mode,method)]); print(Sys.time()-t0)
