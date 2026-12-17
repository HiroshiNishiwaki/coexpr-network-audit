# Post hoc: the blockwiseModules default (unsigned network + signed TOM, beta 6) in the 51 bulk cohorts.
# Rules: results/check/判定基準_一括関数の既定_計算前.md (written before this ran)
source("scripts/164_methods.R")
OUT <- "results/truth/blockwise_default"; dir.create(OUT, showWarnings = FALSE)
B <- readRDS("results/truth/bulk_X.rds"); names(B) <- sapply(B, `[[`, "ds")
P0 <- fread("results/truth/pairs.csv")[src == "bulk" & method == "wgcna" & mode == "set" & a == 2 & b == 5]
turn <- function(s1, s2){ u <- length(union(s1, s2)); if (u < 5) NA_real_ else 1 - length(intersect(s1, s2)) / u }
sig <- function(mods, M) sigset(hyp(mods, M))
TL <- list(chip = T_chip, perturb = T_per); MIN <- c(chip = 50, perturb = 20)
clus <- function(TM, X){ d <- 1 - TM; dimnames(d) <- NULL; h <- fastcluster::hclust(as.dist(d), "average")
  l <- as.integer(dynamicTreeCut::cutreeDynamic(h, distM = d, deepSplit = 2L, minClusterSize = 30L, cutHeight = .995, pamRespectsDendro = TRUE, verbose = 0))
  tolist(mmerge(l, X, .25)) }

## check 1: re-score saved S12 and U6 and match pairs.csv exactly
c1 <- rbindlist(lapply(names(B), function(ds){ z <- readRDS(sprintf("results/truth/mods_%s_bulk.rds", ds)); w <- z$O$wgcna
  rbindlist(lapply(names(TL), function(tn){ M <- tmat(TL[[tn]], z$gn); if (ncol(M) < MIN[tn]) return(NULL)
    data.table(ds = ds, truth = tn, mine = turn(sig(w[[2]], M), sig(w[[5]], M))) })) }))
c1 <- merge(c1, P0[, .(ds, truth, turn)], by = c("ds", "truth"), all = TRUE)
ok1 <- nrow(c1) == nrow(P0) && all(is.na(c1$mine) == is.na(c1$turn)) && max(abs(c1$mine - c1$turn), na.rm = TRUE) < 1e-12
cat("check 1 (re-scoring matches pairs.csv):", ok1, " rows", nrow(c1), "\n"); stopifnot(ok1)

## check 2: TOMsimilarityFromExpr (unsigned, unsigned TOM, beta 6) reproduces saved U6 in one cohort
X <- B[["ACC"]]$X; storage.mode(X) <- "double"
m2 <- clus(TOMsimilarityFromExpr(X, corType = "pearson", networkType = "unsigned", TOMType = "unsigned", power = 6, verbose = 0), X)
s2 <- readRDS("results/truth/mods_ACC_bulk.rds")$O$wgcna[[5]]
key <- function(L) sort(sapply(L, function(i) paste(sort(i), collapse = ",")))
ok2 <- identical(key(m2), key(s2)); cat("check 2 (TOMsimilarityFromExpr reproduces saved U6 in ACC):", ok2, "\n"); stopifnot(ok2)

## main: H6 = unsigned network, signed TOM, beta 6
R <- mclapply(names(B), function(ds){ X <- B[[ds]]$X; storage.mode(X) <- "double"
  TM <- TOMsimilarityFromExpr(X, corType = "pearson", networkType = "unsigned", TOMType = "signed", power = 6, verbose = 0)
  h6 <- clus(TM, X); rm(TM); gc()
  z <- readRDS(sprintf("results/truth/mods_%s_bulk.rds", ds)); w <- z$O$wgcna; stopifnot(identical(z$gn, colnames(X)))
  e <- match("ESR1", z$gn); inm <- function(L) if (is.na(e)) NA else e %in% unlist(L)
  t <- rbindlist(lapply(names(TL), function(tn){ M <- tmat(TL[[tn]], z$gn); if (ncol(M) < MIN[tn]) return(NULL); sH <- sig(h6, M)
    data.table(ds = ds, truth = tn, turn_H6_S12 = turn(sH, sig(w[[2]], M)), turn_H6_U6 = turn(sH, sig(w[[5]], M)), turn_U6_S12 = turn(sig(w[[5]], M), sig(w[[2]], M)),
               hits_H6 = length(sH), hits_S12 = length(sig(w[[2]], M))) }))
  list(t = t, g = data.table(ds = ds, n_modules_H6 = length(h6), genes_H6 = length(unique(unlist(h6))), genes_S12 = length(unique(unlist(w[[2]]))),
                             genes_U6 = length(unique(unlist(w[[5]]))), ESR1_H6 = inm(h6), ESR1_S12 = inm(w[[2]]), ESR1_U6 = inm(w[[5]])), mods = h6)
}, mc.cores = 12, mc.preschedule = FALSE)
bad <- sapply(R, inherits, "try-error"); if (any(bad)) stop("failed: ", paste(names(B)[bad], collapse = " "))
TT <- rbindlist(lapply(R, `[[`, "t")); GG <- rbindlist(lapply(R, `[[`, "g")); saveRDS(setNames(lapply(R, `[[`, "mods"), names(B)), file.path(OUT, "mods_H6.rds"))
fwrite(TT, file.path(OUT, "turnover.csv")); fwrite(GG, file.path(OUT, "genes.csv"))
S <- rbindlist(lapply(c("turn_H6_S12", "turn_U6_S12", "turn_H6_U6"), function(v) TT[is.finite(get(v)), { set.seed(20261216); x <- get(v)
  q <- quantile(replicate(10000, median(sample(x, replace = TRUE))), c(.025, .975)); .(comparison = v, n = .N, median = median(x), ci_low = q[1], ci_high = q[2]) }, by = truth]))
fwrite(S, file.path(OUT, "summary.csv")); print(S)
cat("genes in modules, median: S12", median(GG$genes_S12), " U6", median(GG$genes_U6), " H6", median(GG$genes_H6), "\n"); print(GG[ds == "BRCA"])
