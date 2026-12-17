# coexpr_score.R: score any gene-module output against known regulator targets, and its
# reproducibility between donor halves, as in the paper (Figs. 4 and 5).
# Base R only. Works for any method that assigns genes to modules (WGCNA, Leiden, cNMF, Hotspot,
# GRN programmes, ...): the input is one module label per gene (0 = unassigned), or a list of gene vectors.
#
# Steps (same calculations and random-number order as scripts/164_methods.R and 182_sc_final.R):
#  1. cs_prepare(): target matrix of the benchmark (sets with 10-1,000 genes among the scored genes),
#     20 degree-preserving randomizations of it (curveball) and a fixed random tie-break.
#  2. cs_hits(): factors whose targets are enriched in any module (hypergeometric, BH over factor x module,
#     q < 0.05), and net recovery = significant factors minus the mean number with randomized targets.
#  3. cs_compare(): between two module outputs (e.g. two donor halves): turnover of significant factors
#     (1 - Jaccard; NA if fewer than 5 in the union), turnover of the 20 top-ranked factors (ranked by
#     smallest P), the same turnover with randomized targets (mean over the first 5), and
#     kappa = (T_rand - T_obs) / T_rand, the share of chance turnover that the method removes.
#  4. cs_donor_halves(): split donors into two halves of similar cell number (greedy, random order).
#  5. cs_ratio() and cs_pass(): turnover relative to a reference method on the same splits, and the
#     paper's prespecified rule (ratio <= 0.85 and net recovery not lower than the reference on any benchmark).
#
#   source("tools/coexpr_score.R")
#   sets <- cs_read_sets("chip.txt")                # Enrichr library text, or a GMT file
#   B <- cs_prepare(sets, genes)                    # genes = the genes your method scored
#   h <- cs_donor_halves(donor_of_each_cell)        # 3 splits; run your method on each half
#   r <- cs_evaluate(list(split1 = list(labA, labB), split2 = ..., split3 = ...), B)
#
# Limitations: known targets from ChIP-seq or perturbations are incomplete and partly indirect, so
# recovery is a proxy for biology. With randomized targets, top-20 turnover near T_rand means that the
# ranking between halves is no more stable than chance. Rankings with few significant factors are
# dominated by ties and noise; report the number of significant factors with every turnover.

CS_SEED <- 20261216L

cs_read_sets <- function(path) {
  g <- strsplit(readLines(path, warn = FALSE), "\t")
  # Enrichr text: name, blank, genes (genes may carry ",weight"); GMT: name, description, genes
  n <- vapply(g, `[`, "", 1)
  s <- lapply(g, function(x) unique(toupper(sub(",.*", "", x[-(1:2)]))))
  names(s) <- n; s
}

cs_target_matrix <- function(sets, genes, min_size = 10, max_size = 1000) {
  gn <- toupper(genes); M <- vapply(sets, function(s) gn %in% s, logical(length(gn)))
  if (is.null(dim(M))) M <- matrix(M, nrow = length(gn), dimnames = list(NULL, names(sets)))
  M <- M[, colSums(M) >= min_size & colSums(M) <= max_size, drop = FALSE]; M * 1
}

# Curveball randomization: keeps the number of targets of each factor and of each gene.
cs_curveball <- function(M, tr = 5L) {
  L <- lapply(seq_len(ncol(M)), function(j) which(M[, j] > 0)); n <- length(L)
  for (z in seq_len(tr * n)) {
    q <- sample.int(n, 2); a <- L[[q[1]]]; b <- L[[q[2]]]; co <- a %in% b
    u <- c(a[!co], b[!(b %in% a)]); na <- sum(!co); if (na == 0 || length(u) == na) next
    u <- u[sample.int(length(u))]; L[[q[1]]] <- c(a[co], u[seq_len(na)]); L[[q[2]]] <- c(b[b %in% a], u[-seq_len(na)])
  }
  R <- M * 0; for (j in seq_len(n)) R[L[[j]], j] <- 1; R
}

cs_prepare <- function(sets, genes, n_null = 20L, min_factors = 50L, seed = CS_SEED) {
  M <- cs_target_matrix(sets, genes)
  if (ncol(M) < min_factors) warning(sprintf("only %d factors have 10-1,000 targets among these genes (the paper required %d)", ncol(M), min_factors))
  set.seed(seed); N0 <- lapply(seq_len(n_null), function(i) cs_curveball(M)); tie <- stats::runif(ncol(M))
  list(M = M, N0 = N0, tie = tie, genes = genes)
}

cs_modules <- function(x) {   # integer labels (0 = unassigned) or a list of gene indices / names
  if (is.list(x)) return(x)
  lapply(setdiff(sort(unique(x)), 0), function(k) which(x == k))
}
cs_as_index <- function(mods, genes) lapply(mods, function(m) if (is.character(m)) match(m, genes)[!is.na(match(m, genes))] else m)

cs_hyp <- function(mods, M) {
  if (!length(mods)) return(matrix(1, ncol(M), 0))
  B <- matrix(0, nrow(M), length(mods)); for (j in seq_along(mods)) B[mods[[j]], j] <- 1
  q <- crossprod(M, B); n <- colSums(M); m <- colSums(B)
  stats::phyper(q - 1, n, nrow(M) - n, matrix(m, nrow(q), ncol(q), byrow = TRUE), lower.tail = FALSE)
}
cs_sig <- function(P) { if (!ncol(P)) return(integer(0)); q <- matrix(stats::p.adjust(P, "BH"), nrow(P)); which(rowSums(q < .05) > 0) }
cs_bestp <- function(mods, M) { P <- cs_hyp(mods, M); if (ncol(P)) apply(P, 1, min) else rep(1, ncol(M)) }

cs_hits <- function(x, B) {
  m <- cs_as_index(cs_modules(x), B$genes); s <- cs_sig(cs_hyp(m, B$M))
  list(factors = colnames(B$M)[s], n_sig = length(s), net = length(s) - mean(vapply(B$N0, function(z) length(cs_sig(cs_hyp(m, z))), 0)), n_modules = length(m))
}

cs_turnover <- function(a, b) { u <- length(union(a, b)); if (u < 5) NA_real_ else 1 - length(intersect(a, b)) / u }
cs_ari <- function(a, b) { t <- table(a, b); c2 <- function(x) sum(x * (x - 1) / 2); n <- c2(length(a)); e <- c2(rowSums(t)) * c2(colSums(t)) / n; (c2(t) - e) / ((c2(rowSums(t)) + c2(colSums(t))) / 2 - e) }

cs_compare <- function(a, b, B, top = 20L, n_null_top = 5L) {
  ma <- cs_as_index(cs_modules(a), B$genes); mb <- cs_as_index(cs_modules(b), B$genes)
  tk <- function(p) order(p, B$tie)[seq_len(top)]
  tu <- function(x, y) 1 - length(intersect(x, y)) / length(union(x, y))
  sa <- cs_sig(cs_hyp(ma, B$M)); sb <- cs_sig(cs_hyp(mb, B$M))
  t_obs <- tu(tk(cs_bestp(ma, B$M)), tk(cs_bestp(mb, B$M)))
  t_rand <- mean(vapply(B$N0[seq_len(n_null_top)], function(m) tu(tk(cs_bestp(ma, m)), tk(cs_bestp(mb, m))), 0))
  c(ARI = if (!is.list(a) && !is.list(b)) cs_ari(a, b) else NA_real_, sig = cs_turnover(sa, sb),
    top20 = t_obs, top20_random = t_rand, kappa = (t_rand - t_obs) / t_rand, common = length(intersect(sa, sb)))
}

# Evaluate one method over several splits; `pairs` is a list of list(labels_half_a, labels_half_b).
cs_evaluate <- function(pairs, B) {
  mn <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  cm <- do.call(rbind, lapply(pairs, function(p) cs_compare(p[[1]], p[[2]], B)))
  hs <- lapply(unlist(pairs, recursive = FALSE), cs_hits, B = B)
  c(apply(cm, 2, mn), net = mean(vapply(hs, `[[`, 0, "net")), hits = mean(vapply(hs, `[[`, 0, "n_sig")),
    n_modules = mean(vapply(hs, `[[`, 0, "n_modules")), n_splits = length(pairs))
}

# Donor halves of similar cell number: donors in random order, each to the half with fewer cells.
cs_donor_halves <- function(donor, n_splits = 3L, seed = CS_SEED) {
  set.seed(seed); out <- list()
  for (i in seq_len(n_splits)) {
    t <- table(donor); t <- t[sample.int(length(t))]; s <- c(0, 0); w <- integer(length(t))
    for (j in seq_along(t)) { q <- which.min(s); w[j] <- q; s[q] <- s[q] + t[j] }
    out[[paste0("split", i)]] <- donor %in% names(t)[w == 1]   # TRUE = half a, FALSE = half b
  }
  out
}

# Ratio of turnover to a reference method on the same splits, and the paper's prespecified rule.
cs_ratio <- function(alt, ref, what = c("sig", "top20")) mean(vapply(what, function(k) alt[[k]] / ref[[k]], 0), na.rm = TRUE)
cs_pass <- function(ratio, net_change, threshold = 0.85) isTRUE(ratio <= threshold) && all(net_change >= 0)
