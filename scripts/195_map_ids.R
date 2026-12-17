# Map Ensembl IDs to gene symbols in the two bulk cohorts that were left with Ensembl IDs (GSE193677, GSE141910).
# Rules: results/check/判定基準_遺伝子ID変換と再計算_計算前.md. Only column names change; genes and values are untouched.
# data/ensembl_symbol_gtex_v8.tsv (columns ensembl, symbol): from the GTEx v8 gene TPM .gct file, columns Name (version suffix ".N" removed) and Description (each Ensembl ID once; checked below).
setwd(".")
f <- "results/truth/bulk_X.rds"; v1 <- "results/truth/bulk_X_v1_ensembl.rds"
if (!file.exists(v1)) file.copy(f, v1)
B <- readRDS(v1); m <- read.delim("data/ensembl_symbol_gtex_v8.tsv", stringsAsFactors = FALSE); stopifnot(!anyDuplicated(m$ensembl))
for (i in seq_along(B)) if (B[[i]]$ds %in% c("GSE193677", "GSE141910")) {
  g <- colnames(B[[i]]$X); s <- m$symbol[match(g, m$ensembl)]; new <- ifelse(is.na(s), g, s); stopifnot(!anyDuplicated(new))
  colnames(B[[i]]$X) <- new; cat(B[[i]]$ds, "mapped", sum(!is.na(s)), "of", length(g), "\n") }
saveRDS(B, f)
A <- readRDS(v1); stopifnot(length(A) == length(B), all(mapply(function(a, b) identical(unname(a$X), unname(b$X)), A, B)))
cat("values identical: TRUE; other cohorts' names unchanged:", all(mapply(function(a, b) a$ds %in% c("GSE193677","GSE141910") || identical(colnames(a$X), colnames(b$X)), A, B)), "\n")
