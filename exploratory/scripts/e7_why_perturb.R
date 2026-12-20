# Why do Hotspot and cNMF gain perturbation recovery? Descriptive, post hoc. Rules: exploratory/事前記録_摂動での増加の理由.md
S0 <- readLines("./exploratory/scripts/e3_score.R"); eval(parse(text=S0[1:grep("^tolist0 <- ",S0)]))
setwd("."); U <- list.dirs(paste0(B0,"hs"),recursive=FALSE); O <- "exploratory/out/"; ME <- c("hs","hsL","hsH","cnmf")
G <- mclapply(U,mc.cores=8,mc.preschedule=FALSE,function(d) tryCatch({ u <- basename(d); id <- readLines(paste0(d,"/id.txt")); F <- readRDS(sprintf("%sfin_%s.rds",B0,u)); gn <- F$gn; a <- F$a
 TM <- list(perturb=tmat(T_per,gn),chip=tmat(T_chip,gn)); TM <- TM[sapply(TM,ncol)>=50]
 H <- list(); for(m in ME) H[[m]] <- local({ m <- m; f <- if(m=="hs") paste0(d,"/hs.csv") else sprintf("%s%s_%s.csv",O,u,m); h <- if(file.exists(f)) tryCatch(fread(f),error=function(e) NULL) else NULL
  function(v){ if(is.null(h)) return(NULL); if(m=="cnmf"){ q <- h[split==v]; if(!nrow(q)) NULL else unname(lapply(split(match(q$gene,gn),q$prog),function(x) x[!is.na(x)])) } else if(v%in%names(h)){ l <- h[[v]][match(gn,h$gene)]; l[is.na(l)] <- 0L; as.integer(l) } else NULL } })
 desc <- function(l){ L <- tolist(l); g <- unique(unlist(L)); c(nmod=length(L),ngenes=length(g),medsize=if(length(L)) median(lengths(L)) else NA) }
 rec <- function(l,M) if(!length(tolist(l))) integer(0) else sigset(hyp(tolist(l),M))
 D <- list(); S <- list()
 for(i in 1:3) for(s in c("a","b")){ v <- paste0("D",i,s); b <- a[[v]]$base; if(is.null(b)) next; b <- b[[1]]
  L <- c(list(base=b),Filter(Negate(is.null),lapply(setNames(ME,ME),function(m) H[[m]](v)))); RB <- lapply(TM,function(M) rec(b,M))
  for(m in names(L)){ ds_ <- desc(L[[m]]); R <- lapply(TM,function(M) rec(L[[m]],M))
   D[[length(D)+1]] <- data.table(u=u,ds=id[1],ct=id[2],half=v,me=m,nmod=ds_[1],ngenes=ds_[2],medsize=ds_[3],rec_perturb=length(R$perturb),rec_chip=if(is.null(R$chip)) NA_integer_ else length(R$chip))
   if(m!="base") for(tn in names(TM)){ M <- TM[[tn]]; gi <- setdiff(R[[tn]],RB[[tn]]); lo <- setdiff(RB[[tn]],R[[tn]])
    if(length(gi)+length(lo)) S[[length(S)+1]] <- data.table(u=u,ds=id[1],half=v,me=m,truth=tn,set=colnames(M)[c(gi,lo)],size=colSums(M)[c(gi,lo)],dir=rep(c("gained","lost"),c(length(gi),length(lo)))) } } }
 sz <- rbindlist(lapply(names(TM),function(tn) data.table(u=u,truth=tn,set=colnames(TM[[tn]]),size=colSums(TM[[tn]]))))
 list(d=rbindlist(D),s=rbindlist(S),z=sz) },error=function(e){ cat("FAIL",d,conditionMessage(e),"\n"); NULL }))
dir.create("exploratory/results/why_perturb",FALSE)
fwrite(rbindlist(lapply(G,`[[`,"d")),"exploratory/results/why_perturb/halves.csv"); fwrite(rbindlist(lapply(G,`[[`,"s")),"exploratory/results/why_perturb/sets_changed.csv"); fwrite(rbindlist(lapply(G,`[[`,"z")),"exploratory/results/why_perturb/set_sizes.csv"); cat("DONE\n")
