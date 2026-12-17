# Freeze the TCGA-HNSC laminin module (truncated correlation, auto power) BEFORE touching CPTAC data.
setwd("."); s41 <- readLines("scripts/41_rie.R"); Sys.setenv(CT="HNSC")
eval(parse(text=s41[1:grep("^E0 <- eig\\(X\\)",s41)-1])); s50 <- readLines("scripts/50_strategy.R"); i0 <- grep("^loadT <-",s50)
eval(parse(text=paste(s50[i0:(grep("^wg <- function",s50)-1)],collapse="\n")))
set.seed(20261223); X <- loadT("HNSC",2000); N <<- nrow(X); p <<- ncol(X); N <- nrow(X); p <- ncol(X); g <- colnames(X); CT <<- "HNSC"
e <- eig(X); s <- svdv(X); edge <- max((1+sqrt(p/N))^2, shmax(s$Z,5)); pa <- { o <- official(X); if(is.na(o$P)) 12 else o$P }
Ctr <- clean(e,"trunc",edge)$C; l <- fromcor(Ctr,X,pa)$l
LAM <- c("LAMC2","LAMB3","ITGA2","LAMA3"); ks <- l[match(LAM,g)]; cat("edge",round(edge,3),"K",sum(e$values>edge),"auto power",pa,"\nmodule of each laminin gene:",ks,"\n")
k <- as.integer(names(sort(table(ks[ks>0]),decreasing=TRUE))[1]); idx <- which(l==k)
M <- ME(X,l); j <- match(paste0("M",k),colnames(M$E)); E1 <- M$E[,j]
kme <- as.numeric(cor(X[,idx],E1)); if(mean(kme)<0) kme <- -kme
o <- data.table(gene=g[idx],kME=round(kme,4))[order(-kME)]
cx <- cox(M$E,rownames(X),"adj"); print(cx[module==paste0("M",k)])
fwrite(o,"results/cptac/laminin_module_TCGA.csv"); cat("frozen genes:",nrow(o),"| laminin genes inside:",sum(LAM %in% o$gene),"\n"); print(head(o,12))
