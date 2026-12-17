# coexpr_design.R: plan donors (N) and cells per donor (M) for single-cell co-expression studies.
# Base R only. Same calculations as tools/coexpr_design.py and scripts/189_variance.R (Fig. 6).
#
#   V(N, M) = sigma_d2 / N + sigma_c2 / (N * M)
#
# V is the variance of a within-donor gene-gene correlation (Fisher z) averaged over N donors with
# M cells each. sigma_d2: variance between donors; sigma_c2: variance from sampling cells;
# tau2: variance of true correlations across gene pairs.
#
#   M0      = sigma_c2 / sigma_d2                      cells per donor at which the two terms are equal
#   share   = M / (M + M0)                             share of V due to donors
#   R(N, M) = tau2 / (tau2 + V)                        reproducibility of gene-gene correlations
#   N(R, M) = R/(1-R) * (sigma_d2 + sigma_c2/M) / tau2 donors needed for reproducibility R
#   M*(r)   = sqrt(r * sigma_c2 / sigma_d2)            cost-optimal cells per donor, r = donor cost / cell cost
#
# Use from R:
#   source("tools/coexpr_design.R")
#   e <- cd_estimate(counts, donor)      # counts: cells x genes (matrix or dgCMatrix), donor: one id per cell
#   cd_report(e$sigma_d2, e$sigma_c2, e$tau2)
#   cd_compare(e$sigma_d2, e$sigma_c2, e$tau2, designs = list(c(20, 5000), c(50, 2000)))
# From the shell:
#   Rscript tools/coexpr_design.R --sigma-d2 0.002 --sigma-c2 4.5 --tau2 0.004
#   Rscript tools/coexpr_design.R --check-fig6 results/truth/variance.csv
#
# Estimation (as in the paper): one cell type at a time; the 300 most widely detected genes;
# log1p(counts / cell total x 1e4); donors with >= 100 cells (>= 4 donors); per donor two disjoint
# halves of m cells (m = 50, and m = 25 as a check), 20 repeats; with >= 8 donors, a hold-out check.
# Random numbers differ from the Python version, so estimates from data agree only within
# resampling error; the design formulas and --check-fig6 agree exactly.
#
# Limitations (read before use)
#  * Correlations within donors only; differences in mean expression between donors are not modelled.
#  * sigma_d2 mixes biological, disease and technical differences between donors.
#  * Concerns the reproducibility of gene-gene correlations, not of modules or recovered targets.
#  * Values beyond the cells per donor in the pilot are extrapolations; few pilot donors give
#    imprecise estimates, and pilot donors should resemble the planned study.
#  * A planning aid, not a guarantee: no number of cells or donors is safe in general.

CD_SEED <- 20261216L

cd_fz <- function(Y, up) { C <- suppressWarnings(stats::cor(Y)); z <- C[up]; z[!is.finite(z)] <- 0; atanh(pmin(pmax(z, -.99), .99)) }

cd_comp <- function(Ys, m, up, B = 20) {
  a <- replicate(B, {
    H <- lapply(Ys, function(Y) { i <- sample.int(nrow(Y), 2 * m); list(cd_fz(Y[i[1:m], , drop = FALSE], up), cd_fz(Y[i[m + 1:m], , drop = FALSE], up)) })
    Z1 <- sapply(H, `[[`, 1); Z2 <- sapply(H, `[[`, 2); n <- ncol(Z1)
    d1 <- Z1 - rowMeans(Z1); d2 <- Z2 - rowMeans(Z2)
    c1 <- rowSums(d1 * d2) / (n - 1); v <- (rowSums(d1^2) + rowSums(d2^2)) / (2 * (n - 1))
    cv <- mean(c1); tv <- mean(v); tau <- stats::cov(rowMeans(Z1), rowMeans(Z2)) - cv / n
    c(cv, (tv - cv) * m, tau) })
  rowMeans(a)
}

cd_estimate <- function(counts, donor, ngenes = 300, min_cells = 100, seed = CD_SEED) {
  if (nrow(counts) != length(donor)) stop("counts must be cells x genes, with one donor id per cell")
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  donor <- as.character(donor); t <- table(donor); u <- names(t)[t >= min_cells]
  if (length(u) < 4) stop("only ", length(u), " donors have >= ", min_cells, " cells; at least 4 are needed")
  k <- donor %in% u; X <- counts[k, , drop = FALSE]; donor <- donor[k]
  s <- rowSums(X); s[s == 0] <- 1
  det <- colMeans(X > 0); g <- order(-det)[seq_len(min(ngenes, ncol(X)))]
  Y <- as.matrix(log1p(X[, g, drop = FALSE] / s * 1e4)); up <- upper.tri(diag(length(g)))
  Ys <- lapply(u, function(q) Y[donor == q, , drop = FALSE])
  a <- cd_comp(Ys, 50, up); b <- cd_comp(Ys, 25, up)
  res <- list(donors = length(u), genes = length(g), detection = mean(as.matrix(X[, g]) > 0),
              sigma_d2 = a[1], sigma_c2 = a[2], tau2 = a[3], sigma_d2_m25 = b[1], sigma_c2_m25 = b[2])
  if (length(u) >= 8) {
    q <- t(replicate(10, {
      kk <- sample.int(length(u)); h <- floor(length(u) / 2); p <- cd_comp(Ys[kk[1:h]], 25, up, 5)
      r <- Ys[kk[-(1:h)]]; n <- floor(length(r) / 2)
      mz <- function(w) rowMeans(sapply(w, function(Q) cd_fz(Q[sample.int(nrow(Q), 100), , drop = FALSE], up)))
      c(p[1] / n + p[2] / (n * 100), mean((mz(r[1:n]) - mz(r[n + 1:n]))^2) / 2) }))
    res$holdout_predicted <- mean(q[, 1]); res$holdout_observed <- mean(q[, 2])
  }
  res
}

# ---------------------------------------------------------------- design quantities (Fig. 6)
cd_m0 <- function(sd2, sc2) sc2 / sd2
cd_share <- function(sd2, sc2, M) M / (M + cd_m0(sd2, sc2))
cd_var <- function(sd2, sc2, N, M) sd2 / N + sc2 / (N * M)
cd_repro <- function(sd2, sc2, tau2, N, M) tau2 / (tau2 + cd_var(sd2, sc2, N, M))
cd_donors <- function(sd2, sc2, tau2, M, R = .8) R / (1 - R) * (sd2 + sc2 / M) / tau2
cd_mopt <- function(sd2, sc2, r) sqrt(r * sc2 / sd2)

cd_check <- function(sd2, sc2, tau2) if (!(sd2 > 0 && tau2 > 0)) stop("sigma_d2 and tau2 must be positive (estimates <= 0 were excluded in the paper)")

cd_report <- function(sd2, sc2, tau2, cells = c(50, 100, 500, 1000, 5000), R = c(.7, .8, .9), ratios = c(100, 1000, 10000)) {
  cd_check(sd2, sc2, tau2)
  cat(sprintf("\nsigma_d2 = %.4g   sigma_c2 = %.4g   tau2 = %.4g\n", sd2, sc2, tau2))
  cat(sprintf("Equal point M0 = sigma_c2/sigma_d2 = %s cells per donor\n", format(round(cd_m0(sd2, sc2)), big.mark = ",")))
  cat("  (below M0, cell sampling adds more variance than donors; in the paper's 11 data sets the median was ~2,400, range 267 to ~30,000)\n")
  cat("\nCells per donor | donor share of V | donors needed for reproducibility ", paste(R, collapse = " / "), "\n", sep = "")
  for (M in cells) cat(sprintf("%15s | %15.0f%% | %s\n", format(M, big.mark = ","), 100 * cd_share(sd2, sc2, M),
                               paste(format(ceiling(cd_donors(sd2, sc2, tau2, M, R)), big.mark = ",", trim = TRUE), collapse = " / ")))
  cat("\nCost of one donor / cost of one cell -> cost-optimal cells per donor M*\n")
  for (r in ratios) cat(sprintf("%10s -> %s\n", format(r, big.mark = ","), format(round(cd_mopt(sd2, sc2, r)), big.mark = ",")))
  cat("\nSee the limitations at the top of this file: correlations only, within donors, extrapolated beyond the pilot.\n")
  invisible(NULL)
}

# Compare designs (N donors x M cells per donor) under one set of components.
cd_compare <- function(sd2, sc2, tau2, designs) {
  cd_check(sd2, sc2, tau2)
  d <- do.call(rbind, lapply(designs, function(x) data.frame(donors = x[1], cells_per_donor = x[2])))
  d$total_cells <- d$donors * d$cells_per_donor
  d$variance <- cd_var(sd2, sc2, d$donors, d$cells_per_donor)
  d$donor_share <- cd_share(sd2, sc2, d$cells_per_donor)
  d$reproducibility <- cd_repro(sd2, sc2, tau2, d$donors, d$cells_per_donor)
  d
}

# Recompute Fig. 6 medians from the saved components (cell types -> data-set median -> median over data sets).
cd_check_fig6 <- function(path, print = TRUE) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE)
  x <- x[!is.na(x$sd2) & x$sd2 > 0 & x$tau2 > 0, ]
  ds <- sort(unique(x$ds))
  by <- function(v) vapply(ds, function(d) stats::median(v[x$ds == d]), 0)
  med <- function(v) stats::median(by(v))
  m0 <- cd_m0(x$sd2, x$sc2); m0d <- by(m0)
  out <- list(cell_types = nrow(x), data_sets = length(ds), M0 = med(m0),
              donor_share = vapply(c(100, 500, 1000), function(M) stats::median(M / (M + m0d)), 0),
              N80 = vapply(c(100, 500, 1000), function(M) med(cd_donors(x$sd2, x$sc2, x$tau2, M)), 0),
              Mopt = vapply(c(100, 1000, 10000), function(r) med(cd_mopt(x$sd2, x$sc2, r)), 0))
  if (print) {
    cat(out$cell_types, "cell types,", out$data_sets, "data sets\n")
    cat("M0 median", round(out$M0), "\n")
    cat("donor share % at 100/500/1000:", round(100 * out$donor_share), "\n")
    cat("N for R=0.8 at 100/500/1000:", round(out$N80), "\n")
    cat("M* at cost ratio 100/1000/10000:", round(out$Mopt), "\n")
  }
  invisible(out)
}

# Illustration for the paper (Supplementary Table 7): compare designs in every saved cell type, then take
# the data-set median and the median over data sets, as for Fig. 6. The variance ratio is computed per cell
# type against the first design. Cost is in units of one cell, with a donor costing `cost_ratio` cells.
# Illustration only: it applies the formulas to saved components and is not a new analysis.
cd_budget_fig6 <- function(path, designs = list(c(20, 5000), c(10, 10000), c(50, 2000), c(100, 1000)), cost_ratio = 1000) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE)
  x <- x[!is.na(x$sd2) & x$sd2 > 0 & x$tau2 > 0, ]
  ds <- sort(unique(x$ds)); bym <- function(v) vapply(ds, function(d) stats::median(v[x$ds == d]), 0)
  v0 <- cd_var(x$sd2, x$sc2, designs[[1]][1], designs[[1]][2])
  do.call(rbind, lapply(designs, function(z) {
    N <- z[1]; M <- z[2]; v <- cd_var(x$sd2, x$sc2, N, M); rat <- bym(v / v0); rep <- bym(cd_repro(x$sd2, x$sc2, x$tau2, N, M))
    data.frame(donors = N, cells_per_donor = M, total_cells = N * M, cost = N * (cost_ratio + M),
               variance_ratio = stats::median(rat), ratio_min = min(rat), ratio_max = max(rat),
               reproducibility = stats::median(rep), repro_min = min(rep), repro_max = max(rep),
               donor_share = stats::median(bym(cd_share(x$sd2, x$sc2, M)))) }))
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  arg <- function(k) { i <- match(k, a); if (is.na(i)) NULL else a[i + 1] }
  if (!is.null(arg("--check-fig6"))) {
    invisible(cd_check_fig6(arg("--check-fig6")))
    if ("--budget" %in% a) print(cd_budget_fig6(arg("--check-fig6")), digits = 3, row.names = FALSE)
  } else if (!is.null(arg("--sigma-d2")) && !is.null(arg("--sigma-c2")) && !is.null(arg("--tau2"))) {
    cd_report(as.numeric(arg("--sigma-d2")), as.numeric(arg("--sigma-c2")), as.numeric(arg("--tau2")))
  } else {
    cat("Usage:\n  Rscript tools/coexpr_design.R --sigma-d2 <x> --sigma-c2 <x> --tau2 <x>\n",
        " Rscript tools/coexpr_design.R --check-fig6 results/truth/variance.csv [--budget]\n",
        " or source() it and call cd_estimate(counts, donor) on one cell type.\n")
  }
}
