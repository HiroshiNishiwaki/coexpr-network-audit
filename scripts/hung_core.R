# Hungarian algorithm (linear assignment, minimisation) for rectangular cost matrices.
# clue / lpSolve / RcppHungarian are not installed on this cluster, so this is a
# self-contained implementation. Pre-registered in
# results/check/判定基準_NC強化4点_計算前.md : it must agree with brute force for n<=7.
# Shortest-augmenting-path form with potentials (e-maxx), shifted to 1-based indexing:
# row 0 of the classic formulation is stored at U[1], row i at U[i+1].

hung_min <- function(cost){
  cost <- as.matrix(cost); n <- nrow(cost); m <- ncol(cost)
  if(n > m) { a <- hung_min(t(cost)); r <- integer(n); r[a] <- seq_along(a); return(r) }
  INF <- .Machine$double.xmax/8
  U <- numeric(n+1)            # U[i+1] = potential of row i ; U[1] = virtual row 0
  V <- numeric(m+1)            # V[j]   = potential of column j ; V[m+1] = virtual column
  P <- integer(m+1)            # P[j]   = row matched to column j (0 = none)
  W <- integer(m+1)            # W[j]   = previous column on the augmenting path
  for(i in 1:n){
    P[m+1] <- i; j0 <- m+1L
    minv <- rep(INF, m+1); used <- rep(FALSE, m+1)
    repeat{
      used[j0] <- TRUE; i0 <- P[j0]; delta <- INF; j1 <- -1L
      for(j in 1:m) if(!used[j]){
        cur <- cost[i0,j] - U[i0+1L] - V[j]
        if(cur < minv[j]){ minv[j] <- cur; W[j] <- j0 }
        if(minv[j] < delta){ delta <- minv[j]; j1 <- j }
      }
      for(j in 1:(m+1)){
        if(used[j]){ U[P[j]+1L] <- U[P[j]+1L] + delta; V[j] <- V[j] - delta }
        else minv[j] <- minv[j] - delta
      }
      j0 <- j1
      if(P[j0] == 0L) break
    }
    repeat{ j1 <- W[j0]; P[j0] <- P[j1]; j0 <- j1; if(j0 == (m+1L)) break }
  }
  ans <- integer(n)
  for(j in 1:m) if(P[j] > 0L) ans[P[j]] <- j
  ans                                   # ans[i] = column assigned to row i
}

hung_max <- function(gain) hung_min(-as.matrix(gain))

## ---- unit test against brute force (pre-registered) ------------------------
hung_test <- function(seed=20261216L, reps=300L){
  set.seed(seed); bad <- 0L
  for(r in 1:reps){
    n <- sample(1:7,1); m <- n + sample(0:(7-n),1)
    C <- matrix(round(runif(n*m)*20,2), n, m)
    a <- hung_min(C); got <- sum(C[cbind(1:n,a)])
    best <- Inf
    cmb <- utils::combn(m,n)
    for(cc in seq_len(ncol(cmb))){
      s <- cmb[,cc]
      pr <- if(n==1) matrix(s,1,1) else {
        pp <- matrix(s[1],1,1)
        for(k in 2:n){ out <- NULL
          for(z in 1:nrow(pp)) for(pos in 0:ncol(pp)){
            v <- append(pp[z,], s[k], after=pos); out <- rbind(out, v) }
          pp <- unique(out) }
        pp }
      for(z in 1:nrow(pr)) best <- min(best, sum(C[cbind(1:n, pr[z,])]))
    }
    if(abs(got-best) > 1e-9){ bad <- bad+1L
      cat("MISMATCH n",n,"m",m," got",got," brute",best,"\n") }
  }
  cat("hung_test:",reps,"random matrices (n,m <= 7), mismatches =",bad,"\n")
  invisible(bad)
}
