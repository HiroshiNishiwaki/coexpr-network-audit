# Final single-cell comparison, cells split at random (post hoc). Rules: results/check/判定基準_最終条件の細胞分け_計算前.md
# Reuses the set-up of 182_sc_final.R and its saved full-data networks (fin_*.rds); only the cell halves are new.
# usage: 198_sc_final_cells.R <k>   (k = data set index as in 182)   or   198_sc_final_cells.R check
setwd(".")
L182 <- readLines("scripts/182_sc_final.R"); eval(parse(text = L182[1:(grep("^k <- as.integer", L182) - 1)]))
SDC <- 20261217L
# pooled metacells only, as the pool branch of mc2 in 182
mcP <- function(M, lab) { so <- CreateSeuratObject(counts = as(M, "dgCMatrix"), min.cells = 3, min.features = 100); so$celltype <- lab[colnames(so)]
  so <- NormalizeData(so, verbose = FALSE); so <- FindVariableFeatures(so, nfeatures = 3000, verbose = FALSE); so <- ScaleData(so, features = VariableFeatures(so), verbose = FALSE)
  so <- RunPCA(so, features = VariableFeatures(so), npcs = 30, verbose = FALSE); so <- SetupForWGCNA(so, gene_select = "fraction", fraction = 0.05, wgcna_name = "x")
  tryCatch({ s <- MetacellsByGroups(so, group.by = "celltype", k = 25, max_shared = 10, min_cells = 100, ident.group = "celltype", reduction = "pca", verbose = FALSE)
    mo <- GetMetacellObject(NormalizeMetacells(s)); A <- GetAssayData(mo, layer = "counts"); ct <- as.character(mo$celltype)
    lapply(split(seq_along(ct), ct), function(i) if (length(i) >= 40) list(M = as.matrix(A[, i])) else NULL) }, error = function(e) { cat("mc FAIL", conditionMessage(e), "\n"); list() }) }
load_ds <- function(k) { f <- FF[k]; z <- readRDS(f); M <- z$M; lab <- z$lab; names(lab) <- colnames(M); ds <- sub("\\.rds$", "", basename(f))
  dn <- paste0("d", as.integer(factor(donor(ds, colnames(M))))); list(M = M, lab = lab, ds = ds, dn = dn) }
cache <- function(ds) { f <- list.files(B0, paste0("^fin_", ds, "_.*rds$"), full.names = TRUE); f }
ctname <- function(f, ds, cts) { key <- sub(paste0("^fin_", ds, "_"), "", sub("\\.rds$", "", basename(f))); cts[gsub("[^A-Za-z0-9]", "_", cts) == key] }
keep <- c("base", "poolL")

if (commandArgs(TRUE)[1] == "check") {
  # check 2: one donor half rebuilt with mcP, compared with the saved base modules
  k <- grep("sel/GSE125449", FF); D <- load_ds(k); M <- D$M; lab <- D$lab; dn <- D$dn
  set.seed(SD0); ix <- list(); for (i in 1:3) { t <- table(dn); t <- t[sample.int(length(t))]; s <- c(0, 0); w <- integer(length(t)); for (j in seq_along(t)) { q <- which.min(s); w[j] <- q; s[q] <- s[q] + t[j] }; a <- dn %in% names(t)[w == 1]; ix[[paste0("D", i, "a")]] <- a; ix[[paste0("D", i, "b")]] <- !a }
  I <- mcP(M[, ix$D1a], lab[ix$D1a])
  for (f in cache(D$ds)) { C <- readRDS(f); ct <- ctname(f, D$ds, names(I)); if (!length(ct) || is.null(I[[ct]])) next
    z <- arms(sub2(I[[ct]]$M, C$gn), NULL, FALSE); cat(ct, "base modules identical to saved:", identical(z$base, C$a$D1a$base), " ARI", round(ari(z$base[[1]], C$a$D1a$base[[1]]), 3), "\n") }
  q("no") }

k <- as.integer(commandArgs(TRUE)[1]); D <- load_ds(k); M <- D$M; lab <- D$lab; ds <- D$ds; t0 <- proc.time()[3]
set.seed(SDC); ix <- list(); for (i in 1:3) { a <- seq_len(ncol(M)) %in% sample.int(ncol(M), floor(ncol(M) / 2)); ix[[paste0("C", i, "a")]] <- a; ix[[paste0("C", i, "b")]] <- !a }
I <- mclapply(ix, function(i) tryCatch(mcP(M[, i], lab[i]), error = function(e) { cat("in FAIL", conditionMessage(e), "\n"); NULL }), mc.cores = 6, mc.preschedule = FALSE)
cat(ds, "halves", round(proc.time()[3] - t0), "s\n")
cts <- unique(lab)
R <- rbindlist(lapply(cache(ds), function(f) tryCatch({ C <- readRDS(f); ct <- ctname(f, ds, cts); gn <- C$gn; F0 <- C$a$full[keep]
  H <- lapply(names(I), function(v) { p <- I[[v]][[ct]]; if (is.null(p)) NULL else arms(sub2(p$M, gn), NULL, FALSE) }); names(H) <- names(I)
  rc <- score2(F0, lapply(1:3, function(i) H[paste0("C", i, c("a", "b"))]), list(), gn, c(ds, ct)); rc <- rc[axis == "D"][, axis := "C"]
  # check 1: saved donor halves rescored with the same function
  rd_ <- score2(F0, lapply(1:3, function(i) lapply(C$a[paste0("D", i, c("a", "b"))], function(z) z[keep])), list(), gn, c(ds, ct))
  cat("unit", ds, ct, round(proc.time()[3] - t0), "s\n"); rbind(rc, rd_[axis %in% c("A", "D")][, axis := paste0(axis, "_rescored")], fill = TRUE) },
  error = function(e) { cat("FAIL", ds, ct, conditionMessage(e), "\n"); NULL })), fill = TRUE)
dir.create("results/truth/sc_final_cells", FALSE); fwrite(R, sprintf("results/truth/sc_final_cells/%02d.csv", k)); cat("ALLDONE", ds, nrow(R), "\n")
