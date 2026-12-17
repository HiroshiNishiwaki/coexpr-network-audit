# Pseudobulk (donor x cell type) from ALL cells. Rules: 判定基準_pseudobulkとHotspot_計算前.md
L0 <- readLines("./scripts/156b_load_rest.R"); i <- grep("^ON <- ",L0); s <- L0[1:(i-1)]
s <- gsub("MAXCELL <- 3000L","MAXCELL <- 100000000L",s,fixed=TRUE); s <- gsub('"sel/"','"pb/"',s,fixed=TRUE); s <- gsub("head(ty,3)","head(ty,6)",s,fixed=TRUE)
s <- gsub('M <- as(as.matrix(M[,names(s)]),"dgCMatrix")','M <- do.call(cbind,lapply(split(seq_along(s),ceiling(seq_along(s)/5000)),function(q) as(as.matrix(M[,names(s)[q]])*1,"dgCMatrix")))',s,fixed=TRUE); eval(parse(text=s))
D <- readLines("scripts/182_sc_final.R"); eval(parse(text=D[grep("^zc <- ",D)])); a <- grep("^donor <- ",D); b <- grep("^norm <- ",D); B0 <- B; eval(parse(text=D[a:(b-1)]))
save1 <- function(ds,M,sel){ sel <- sel[colnames(M)]; d <- donor(ds,colnames(M)); g <- paste(sel,d,sep="||"); f <- factor(g); P <- as.matrix(M%*%sparseMatrix(i=seq_along(f),j=as.integer(f),x=1)); colnames(P) <- levels(f); stopifnot(sum(P)==sum(M)); saveRDS(list(P=P,n=table(f)),paste0(O,ds,".rds")); cat(ds,"cells",ncol(M),"pseudobulks",ncol(P),"with>=20 cells:\n"); k <- table(f)>=20; print(table(sub("\\|\\|.*","",levels(f))[k])) }
L[[commandArgs(TRUE)[1]]](); cat("ALLDONE\n")
