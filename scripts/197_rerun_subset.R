# Re-run one bulk-scoring script for the two ID-mapped cohorts, after checking that ACC reproduces the saved rows exactly.
# Usage: 197_rerun_subset.R <script> <mode> <saved csv>. Rules: results/check/判定基準_遺伝子ID変換と再計算_計算前.md
a <- commandArgs(TRUE); scr <- a[1]; mode <- a[2]; out <- a[3]; setwd(".")
L <- readLines(scr); k <- grep("^R <- mclapply", L)[1]; stopifnot(!is.na(k))
txt <- gsub("commandArgs(TRUE)", sprintf('c("%s")', mode), L[1:(k - 1)], fixed = TRUE); eval(parse(text = txt), envir = globalenv())
NEW <- c("GSE193677", "GSE141910"); CHK <- "ACC"
U <- Filter(function(u) identical(u$src, "bulk") && u$ds %in% c(NEW, CHK), U); stopifnot(length(U) == 3)
R <- mclapply(U, function(u) tryCatch(one(u), error = function(e) paste(u$ds, conditionMessage(e))), mc.cores = 3, mc.preschedule = FALSE)
stopifnot(all(sapply(R, is.data.frame))); D <- rbindlist(R)
v1 <- sub("\\.csv$", "_v1.csv", out); if (!file.exists(v1)) file.copy(out, v1); old <- fread(v1)
a0 <- old[src == "bulk" & ds == CHK]; b0 <- D[ds == CHK]; setcolorder(b0, names(a0))
num <- setdiff(names(a0)[sapply(a0, is.numeric)], "sec"); same <- nrow(a0) == nrow(b0) && all(sapply(num, function(v) isTRUE(all.equal(a0[[v]], as.numeric(b0[[v]]), tolerance = 1e-10))))
cat(scr, mode, ": ACC reproduced exactly:", same, "\n"); stopifnot(same, !any(old$ds %in% NEW))
N <- D[ds %in% NEW]; setcolorder(N, names(old)); P <- rbind(old, N, fill = TRUE); fwrite(P, out)
cat("new rows", nrow(N), "; bulk data sets now", uniqueN(P[src == "bulk"]$ds), "\n")
