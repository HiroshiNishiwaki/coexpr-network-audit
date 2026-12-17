# Check that tools/coexpr_score.R reproduces the saved single-cell scores (results/truth/sc_final),
# from the saved module outputs of the donor halves. No new analysis: same partitions, same benchmarks.
# Usage: Rscript scripts/191_check_score_tool.R [number of units, default 6]
setwd("."); source("tools/coexpr_score.R")
B0 <- "./scratch/sc_ext/"
S <- do.call(rbind, lapply(list.files("results/truth/sc_final", "\\.csv$", full.names = TRUE), utils::read.csv))
S <- S[S$axis == "D", ]
T_chip <- cs_read_sets("data/tftruth/chip.txt"); T_per <- cs_read_sets("data/tftruth/perturb.txt"); T_per <- T_per[grepl(" HUMAN ", names(T_per))]
ff <- sort(list.files(B0, "^fin_.*\\.rds$", full.names = TRUE))
n <- as.integer(commandArgs(TRUE)[1]); if (is.na(n)) n <- 6L
set.seed(1); ff <- ff[sort(sample.int(length(ff), min(n, length(ff))))]
out <- list()
for (f in ff) {
  z <- readRDS(f); a <- z$a; gn <- z$gn; key <- sub("^fin_", "", sub("\\.rds$", "", basename(f)))
  for (tn in c("chip", "perturb")) {
    B <- suppressWarnings(cs_prepare(if (tn == "chip") T_chip else T_per, gn))
    if (ncol(B$M) < 50) next
    for (me in names(a$full)) {
      pr <- lapply(1:3, function(i) list(a[[paste0("D", i, "a")]][[me]], a[[paste0("D", i, "b")]][[me]]))
      pr <- Filter(function(q) !is.null(q[[1]]) && !is.null(q[[2]]), pr)
      if (!length(pr)) next
      pr <- lapply(pr, function(q) list(q[[1]][[1]], q[[2]][[1]]))
      r <- cs_evaluate(pr, B)
      s <- S[S$truth == tn & S$me == me & paste(S$ds, gsub("[^A-Za-z0-9]", "_", S$ct), sep = "_") == key, ]
      if (nrow(s) != 1) next
      out[[length(out) + 1]] <- data.frame(unit = key, truth = tn, method = me,
        t_sig = r[["sig"]], s_sig = s$sig, t_top20 = r[["top20"]], s_top20 = s$top20, t_top20n = r[["top20_random"]], s_top20n = s$top20n,
        t_net = r[["net"]], s_net = s$net, t_hits = r[["hits"]], s_hits = s$hits, t_ARI = r[["ARI"]], s_ARI = s$ARI)
    }
  }
  cat("done", key, "\n")
}
D <- do.call(rbind, out); options(width = 200)
cat("rows compared:", nrow(D), "\n")
k <- c("sig", "top20", "top20n", "net", "hits", "ARI")
m <- sapply(k, function(v) { x <- D[[paste0("t_", v)]]; y <- D[[paste0("s_", v)]]; if (any(is.na(x) != is.na(y))) Inf else max(c(0, abs(x - y)), na.rm = TRUE) })
print(signif(m, 3)); cat("kappa (tool) median:", round(stats::median((D$t_top20n - D$t_top20) / D$t_top20n, na.rm = TRUE), 3), "\n")
cat(if (all(m < 1e-9)) "IDENTICAL: the tool reproduces the saved scores\n" else "DIFFERENCES FOUND\n")
