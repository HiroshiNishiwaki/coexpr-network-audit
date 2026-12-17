# 探索的・post hoc：signed β=12 でモジュールに入っていた遺伝子のうち、他の設定でどのモジュールにも入らない割合
# 入力：results/truth/mods_*_bulk.rds（scripts/166_truth_main.R が保存）
# O$wgcna の順番は scripts/164_methods.R の runall と同じ：1=S10, 2=S12, 3=S14, 4=U5, 5=U6, 6=U7
setwd(Sys.getenv("RMT_ROOT", "."))
f <- Sys.glob("results/truth/mods_*_bulk.rds")
r <- do.call(rbind, lapply(f, function(p){
  x <- readRDS(p); w <- x$O$wgcna
  a <- function(i) sort(unique(unlist(w[[i]])))      # どれかのモジュールに入った遺伝子
  s12 <- a(2); lost <- function(i) length(setdiff(s12, a(i))) / length(s12)
  e <- match("ESR1", x$gn)
  data.frame(cohort = sub("^mods_(.*)_bulk\\.rds$", "\\1", basename(p)), n_S12 = length(s12),
             U6 = lost(5), S14 = lost(3), U5 = lost(4), U7 = lost(6),
             esr1_S12 = if (is.na(e)) NA else e %in% s12,
             esr1_U6  = if (is.na(e)) NA else e %in% a(5))
}))
write.csv(r, "exploratory/results/lost_genes.csv", row.names = FALSE)
b <- r[r$cohort == "BRCA", ]; print(b)

# 追記：設定ごとにモジュールに入った遺伝子の数と、6設定の間の差（最大 − 最小）
n <- do.call(rbind, lapply(f, function(p){ w <- readRDS(p)$O$wgcna
  v <- sapply(w, function(z) length(unique(unlist(z)))); names(v) <- c("S10","S12","S14","U5","U6","U7")
  data.frame(cohort = sub("^mods_(.*)_bulk\\.rds$", "\\1", basename(p)), t(v), range = max(v) - min(v)) }))
n$rank <- rank(-n$range, ties.method = "min")
write.csv(n, "exploratory/results/genes_in_modules.csv", row.names = FALSE)
cat("median range", median(n$range), "; >=500:", sum(n$range >= 500), "of", nrow(n), "\n"); print(n[n$cohort == "BRCA", ])
