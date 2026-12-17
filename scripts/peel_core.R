## Iterative spectral peeling, self-contained (no dependence on clean()/zs()/shmax()).
## Used by 124 (simulation, 100 runs) and by 125/126 (real data).
pk_zs    <- function(X){ Z <- scale(X); Z[is.na(Z)] <- 0; Z }
pk_shmax <- function(Z,k=5L) max(sapply(1:k,function(i)
  eigen(tcrossprod(apply(Z,2,sample))/nrow(Z),TRUE,only.values=TRUE)$values[1]))
pk_trunc <- function(ee,edge,p){ v <- ee$values; k <- sum(v>edge); if(k<p) v[(k+1):p] <- 0
  C <- ee$vectors%*%(v*t(ee$vectors)); d <- sqrt(pmax(diag(C),1e-12)); C <- C/tcrossprod(d)
  diag(C) <- 1; pmin(pmax(C,-1),1) }
pk_ME1 <- function(Xs,idx){ sv <- svd(scale(Xs[,idx,drop=FALSE]),nu=1,nv=0)$u[,1]
  if(mean(as.numeric(cor(Xs[,idx,drop=FALSE],sv)))<0) sv <- -sv; sv }
pk_resid <- function(X0,MEs){ if(!length(MEs)) return(X0)
  M <- cbind(1,do.call(cbind,MEs)); M %*% qr.coef(qr(M),X0) -> fit; X0 - fit }

## detector: MP/shuffle edge -> MP truncation -> cut0(power) -> mmerge(mch).
## cut0f and mmergef are supplied by the calling script so the recipe is identical to its other arms.
pk_detect <- function(Xs,cut0f,mmergef,PW,MCH,PMIN=60L){
  p <- ncol(Xs); n <- nrow(Xs); if(p < PMIN) return(NULL)
  Z <- pk_zs(Xs); ee <- eigen(crossprod(Z)/n,symmetric=TRUE); ee$values <- pmax(ee$values,0)
  edge <- max((1+sqrt(p/n))^2, pk_shmax(Z,5))
  k <- sum(ee$values>edge); if(k<1) return(NULL)
  C <- pk_trunc(ee,edge,p); if(max(abs(C[upper.tri(C)]))<1e-8) return(NULL)
  l <- mmergef(cut0f(C,Xs,PW),Xs,MCH)
  if(length(setdiff(unique(l),0))<1) return(NULL)
  list(l=l,edge=edge,k=k) }

## variant "Y" (residual): all genes kept and residualised; exclusive assignment, max |kME| wins,
##   so a later round overwrites an earlier one only when its eigengene correlates more strongly.
## variant "X" (exclude): detected genes are dropped and p shrinks.
pk_peel <- function(X,cut0f,mmergef,PW,MCH,variant="Y",MAXR=6L){
  p0 <- ncol(X); lab <- integer(p0); nxt <- 1L; keep <- seq_len(p0)
  Xw <- X; MEs <- list(); rounds <- 0L; trace <- list(); kme <- rep(-Inf,p0)
  for(rr in 1:MAXR){ d <- pk_detect(Xw,cut0f,mmergef,PW,MCH); if(is.null(d)) break
    ks <- setdiff(sort(unique(d$l)),0); if(!length(ks)) break
    newg <- 0L
    for(k in ks){ i_local <- which(d$l==k)
      i_glob <- if(variant=="X") keep[i_local] else i_local
      me <- pk_ME1(Xw,i_local); MEs[[length(MEs)+1L]] <- me
      r <- abs(as.numeric(cor(Xw[,i_local,drop=FALSE],me)))
      if(variant=="X"){ lab[i_glob] <- nxt; newg <- newg+length(i_glob) }
      else { upd <- i_glob[r>kme[i_glob]]; kme[i_glob] <- pmax(kme[i_glob],r)
             lab[upd] <- nxt; newg <- newg+length(upd) }
      nxt <- nxt+1L }
    rounds <- rr
    trace[[rr]] <- data.table(round=rr,p_in=ncol(Xw),edge=d$edge,k=d$k,
                              modules=length(ks),new_genes=newg)
    if(newg==0L) break
    if(variant=="X"){ drop <- which(d$l>0); keep <- keep[-drop]
      Xw <- Xw[,-drop,drop=FALSE]; if(ncol(Xw)<60) break
    } else Xw <- pk_resid(X,MEs) }
  ## relabel 1..K after exclusive assignment (empty modules disappear)
  ks <- setdiff(sort(unique(lab)),0); out <- integer(p0)
  if(length(ks)) for(j in seq_along(ks)) out[lab==ks[j]] <- j
  list(l=out,rounds=rounds,trace=if(length(trace)) rbindlist(trace) else NULL) }
