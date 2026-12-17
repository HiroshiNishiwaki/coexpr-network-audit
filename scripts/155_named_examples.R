# Named examples. Rules: 判定基準_トップ誌再解析_計算前.md 追記1. args: A-D for papers, or "cohorts"
id <- commandArgs(TRUE)[1]
kme <- function(X,ix,lab,n) { r <- cor(X[,ix,drop=FALSE],svd(scale(X[,ix,drop=FALSE]),nu=1,nv=0)$u[,1])[,1]; head(lab[ix][order(-abs(r))],n) }
gm <- function(f,bg){ g <- strsplit(readLines(f),"\t"); H <- lapply(g,function(x) intersect(x[-(1:2)],bg)); names(H) <- sapply(g,`[`,1); H[lengths(H)>=5&lengths(H)<=500] }
t1 <- function(m,H,bg){ m <- intersect(m,bg); n <- lengths(H); x <- vapply(H,function(h) sum(h %in% m),0); q <- p.adjust(phyper(x-1,n,length(bg)-n,length(m),lower.tail=FALSE),"BH"); i <- which.min(q); if(q[i]<.05) sprintf("%s (q=%.1e)",names(H)[i],q[i]) else "none" }
GO <- "data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"; KG <- "data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"
if(id %in% LETTERS[1:4]){ s <- readLines("./scripts/154_topjournal.R"); s <- s[1:(grep('^cat\\(id,"samples"|^storage.mode',s)[1])]; eval(parse(text=s))
  R <- readRDS(sprintf("results/topjournal/%s.rds",id)); stopifnot(identical(R$sy,sy)); bg <- unique(sy[!is.na(sy)&sy!=""]); H <- gm(GO,bg); a <- R$L$author; b <- R$L$main
  ks <- setdiff(sort(unique(a)),0); kb <- setdiff(sort(unique(b)),0); tb <- sapply(kb,function(k) t1(sy[b==k],H,bg))
  O <- rbindlist(lapply(ks,function(k){ j <- sapply(kb,function(q) sum(a==k&b==q)/sum(a==k|b==q)); i <- which.max(j); ha <- kme(X,which(a==k),sy,5); hb <- kme(X,which(b==kb[i]),sy,5)
    data.table(id=id,module=k,size=sum(a==k),go_author=t1(sy[a==k],H,bg),hubs_author=paste(ha,collapse=","),match=kb[i],size2=sum(b==kb[i]),jac=round(j[i],3),go_switched=tb[i],hubs_switched=paste(hb,collapse=",")) }))
  fwrite(O,sprintf("results/topjournal/%s_named.csv",id)); cat("annotated",sum(O$go_author!="none"),"same top term",O[go_author!="none",sum(sub(" .*","",go_author)==sub(" .*","",go_switched))],"of",nrow(O),"\n"); print(head(O[order(-size),.(size,size2,jac,go_author,go_switched,hubs_author,hubs_switched)],14),nrows=20)
} else { s <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=s[seq_len(grep("^## ---- one cohort",s)-1L)]))
  f <- function(X,tag){ C <- cor(X); dimnames(C) <- NULL; gn <- colnames(X); L <- list(signed12=mmerge(cutx(C,12L,"signed"),X,.25),unsigned6=mmerge(cutx(C,6L,"unsigned"),X,.25)); G <- gm(GO,gn); K <- gm(KG,gn)
    rbindlist(lapply(names(L),function(n){ l <- L[[n]]; t <- table(l[l!=0]); ix <- which(l==as.integer(names(t)[which.max(t)])); data.table(tag=tag,net=n,size=length(ix),GO=t1(gn[ix],G,gn),KEGG=t1(gn[ix],K,gn),hubs=paste(kme(X,ix,gn,10),collapse=",")) })) }
  r <- fread("results/estimators/real51.csv")[est=="pearson"&is.finite(J_faq)][order(J_faq)]; r <- r[round(1+c(.1,.5,.9)*(.N-1))]; print(r[,.(cohort,J_faq)])
  U <- readRDS("results/sc/rds_metacell_X.rds"); m <- unique(fread("results/sc/sc_fair.csv")[mode=="faq"&k==25,.(ds,ct,mch,J)])[,.(J=median(J,na.rm=TRUE)),by=.(ds,ct)][is.finite(J)][order(J)]; m <- m[c(1,ceiling(.N/2),.N)]; print(m)
  O <- rbind(rbindlist(lapply(r$cohort,function(cc) f(getco(cc)$X,cc))),rbindlist(lapply(1:3,function(i){ u <- Filter(function(u) u$k==25&&u$ds==m$ds[i]&&u$ct==m$ct[i],U)[[1]]; f(u$X,paste(m$ds[i],m$ct[i])) })))
  fwrite(O,"results/pathway/named_examples.csv"); for(i in seq_len(nrow(O))) cat(paste(unlist(O[i]),collapse=" | "),"\n") }
