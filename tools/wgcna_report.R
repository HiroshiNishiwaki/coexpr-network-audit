# wgcna_report.R: write the Methods paragraph for a WGCNA / hdWGCNA network from the settings that
# were actually used, and warn where a setting was left to a default.
# Base R only; reads the installed package's defaults when WGCNA or hdWGCNA is installed.
#
#   source("tools/wgcna_report.R")
#   args <- list(power = 12, networkType = "signed", TOMType = "signed", minModuleSize = 30,
#                mergeCutHeight = 0.25, deepSplit = 2)
#   net <- do.call(WGCNA::blockwiseModules, c(list(datExpr), args))   # your own call
#   r <- wgcna_report("blockwiseModules", args, n_samples = nrow(datExpr), n_genes = ncol(datExpr),
#                     data_note = "log2(TPM + 1), 2,000 most variable genes",
#                     power_note = "chosen with pickSoftThreshold (networkType = 'signed', R^2 >= 0.85)")
#   cat(r$text)        # paste into Methods; r$warnings lists what to fix or state
#
# Pass the same list of arguments that you passed to the function. Anything not in the list is
# reported with the default of the installed version and flagged as a default.

WR_DEFAULTS <- list(   # checked against WGCNA 1.73 and hdWGCNA 0.4.13 with formals()
  blockwiseModules = list(pkg = "WGCNA", networkType = "unsigned", TOMType = "signed", corType = "pearson", power = 6,
                          deepSplit = 2, minModuleSize = "min(20, n_genes/2)", mergeCutHeight = 0.15, detectCutHeight = 0.995,
                          pamRespectsDendro = TRUE, maxBlockSize = 5000, maxPOutliers = 1, TOMDenom = "min"),
  TOMsimilarityFromExpr = list(pkg = "WGCNA", networkType = "unsigned", TOMType = "signed", corType = "pearson", power = 6,
                               maxPOutliers = 1, TOMDenom = "min"),
  TOMsimilarity = list(pkg = "WGCNA", TOMType = "unsigned", TOMDenom = "min"),
  ConstructNetwork = list(pkg = "hdWGCNA", networkType = "signed", TOMType = "signed", corType = "pearson",
                          soft_power = "lowest power with scale-free fit >= 0.8", deepSplit = 4, minModuleSize = 50,
                          mergeCutHeight = 0.2, detectCutHeight = 0.995, pamStage = FALSE, maxBlockSize = 30000, TOMDenom = "min"))
WR_KEYS <- c("networkType", "TOMType", "corType", "power", "soft_power", "deepSplit", "minModuleSize", "mergeCutHeight",
             "detectCutHeight", "pamRespectsDendro", "pamStage", "maxBlockSize", "maxPOutliers", "TOMDenom")

wr_live_defaults <- function(fun, pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NULL)
  f <- tryCatch(formals(getExportedValue(pkg, fun)), error = function(e) NULL); if (is.null(f)) return(NULL)
  out <- list()
  for (k in intersect(WR_KEYS, names(f))) {
    v <- f[[k]]; out[[k]] <- if (is.atomic(v) && length(v) == 1) v else paste(deparse(v), collapse = "")
  }
  list(version = as.character(utils::packageVersion(pkg)), defaults = out)
}

wgcna_report <- function(fun = c("blockwiseModules", "ConstructNetwork", "TOMsimilarityFromExpr", "TOMsimilarity"),
                         args = list(), n_samples = NULL, n_genes = NULL, data_note = NULL, power_note = NULL,
                         adjacency_type = NULL, extra_note = NULL) {
  fun <- match.arg(fun); tab <- WR_DEFAULTS[[fun]]; pkg <- tab$pkg; tab$pkg <- NULL
  live <- wr_live_defaults(fun, pkg); ver <- if (is.null(live)) NA_character_ else live$version
  warn <- character(0)
  if (is.null(live)) {
    warn <- c(warn, sprintf("%s is not installed here: defaults are taken from the built-in table (WGCNA 1.73 / hdWGCNA 0.4.13); state the version you used", pkg))
  } else {
    d <- live$defaults; tab[names(d)] <- d
  }
  if (fun == "TOMsimilarity") {   # works on an adjacency matrix: the network type is set where the adjacency was built
    if (is.null(adjacency_type)) warn <- c(warn, "TOMsimilarity takes an adjacency matrix: give adjacency_type ('signed', 'unsigned' or 'signed hybrid') so the network type can be reported")
    tab$networkType <- adjacency_type; if (!is.null(adjacency_type)) args$networkType <- adjacency_type
  }
  pw <- if (fun == "ConstructNetwork") "soft_power" else "power"
  used <- tab; used[names(args)] <- args
  if (identical(used$minModuleSize, "min(20, ncol(datExpr)/2)") || identical(used$minModuleSize, "min(20, n_genes/2)"))
    used$minModuleSize <- if (is.null(n_genes)) "min(20, genes/2)" else min(20, n_genes / 2)
  is_def <- function(k) !(k %in% names(args))
  # --- warnings: the defaults that most often change results without being noticed
  nt <- used$networkType; tt <- used$TOMType
  if (fun != "TOMsimilarity" && is_def("networkType"))
    warn <- c(warn, sprintf("networkType was not given: %s %s used its default '%s'. WGCNA's blockwiseModules and TOMsimilarityFromExpr default to 'unsigned'; hdWGCNA's ConstructNetwork defaults to 'signed'", pkg, ver, nt))
  if (is_def("TOMType"))
    warn <- c(warn, sprintf("TOMType was not given: the default here is '%s' (TOMsimilarity defaults to 'unsigned', blockwiseModules to 'signed')", tt))
  if (!is.null(nt) && !is.null(tt) && nt != "signed" && tt == "signed")
    warn <- c(warn, sprintf("network type '%s' with a signed TOM (the blockwiseModules default): a phrase such as 'signed TOM' does not tell readers the network type; report both", nt))
  if (is_def(pw))
    warn <- c(warn, if (fun == "ConstructNetwork") "soft_power was not given: hdWGCNA chose the lowest power with scale-free fit >= 0.8; report the power it printed"
                    else if (fun == "TOMsimilarity") "give the power used to build the adjacency (args$power) so it can be reported"
                    else sprintf("power was not given: %s used %s whatever the data; choose and report it", fun, format(used$power)))
  if (is.null(power_note)) warn <- c(warn, "say how the power was chosen (power_note), and with which network type if pickSoftThreshold was used: its default is 'unsigned'")
  if (fun %in% c("blockwiseModules", "ConstructNetwork")) for (k in c("mergeCutHeight", "minModuleSize", "deepSplit"))
    if (is_def(k)) warn <- c(warn, sprintf("%s was left at its default (%s)", k, format(used[[k]])))
  if (fun %in% c("blockwiseModules", "TOMsimilarityFromExpr") && !is.null(n_genes) && is_def("maxBlockSize") && n_genes > as.numeric(used$maxBlockSize))
    warn <- c(warn, sprintf("%d genes exceed maxBlockSize %s: modules were found in separate blocks; report the blocks or raise maxBlockSize", n_genes, format(used$maxBlockSize)))
  # --- the paragraph
  f <- function(k) { v <- used[[k]]; if (is.null(v)) "not recorded" else paste0(format(v), if (is_def(k)) " (default)" else "") }
  vtxt <- if (is.na(ver)) sprintf("%s (version not recorded)", pkg) else sprintf("%s %s", pkg, ver)
  s <- sprintf("Co-expression networks were built with %s in %s, R %s.", fun, vtxt, paste(R.version$major, R.version$minor, sep = "."))
  if (!is.null(n_samples) || !is.null(n_genes) || !is.null(data_note))
    s <- c(s, sprintf("The input had %s samples and %s genes%s.", if (is.null(n_samples)) "[n]" else format(n_samples, big.mark = ","),
                      if (is.null(n_genes)) "[n]" else format(n_genes, big.mark = ","), if (is.null(data_note)) "" else paste0(" (", data_note, ")")))
  s <- c(s, if (is.null(used$corType)) sprintf("The network type was %s and the TOM type %s.", f("networkType"), f("TOMType"))
            else sprintf("The network type was %s, the TOM type %s and the correlation %s.", f("networkType"), f("TOMType"), f("corType")))
  s <- c(s, sprintf("The soft-thresholding power was %s%s.", f(pw), if (is.null(power_note)) "" else paste0(", ", power_note)))
  if (fun %in% c("blockwiseModules", "ConstructNetwork")) {
    pam <- if ("pamRespectsDendro" %in% names(used)) sprintf("pamRespectsDendro %s", f("pamRespectsDendro")) else sprintf("pamStage %s", f("pamStage"))
    s <- c(s, sprintf("Modules were detected by dynamic tree cutting (deepSplit %s, minimum module size %s, cut height %s, %s) and merged at a module eigengene distance of %s; the maximum block size was %s.",
                      f("deepSplit"), f("minModuleSize"), f("detectCutHeight"), pam, f("mergeCutHeight"), f("maxBlockSize")))
  }
  if (!is.null(extra_note)) s <- c(s, extra_note)
  s <- c(s, "Settings marked (default) were not set explicitly.")
  text <- paste(s, collapse = " ")
  out <- list(text = text, warnings = warn, settings = used, defaults_used = setdiff(intersect(WR_KEYS, names(used)), names(args)),
              package = pkg, version = ver)
  class(out) <- "wgcna_report"; out
}

print.wgcna_report <- function(x, ...) {
  cat("Methods text\n------------\n", paste(strwrap(x$text, 100), collapse = "\n"), "\n\n", sep = "")
  cat("Warnings\n--------\n", if (length(x$warnings)) paste0("- ", x$warnings, collapse = "\n") else "- none", "\n", sep = "")
  invisible(x)
}

if (sys.nframe() == 0L) {   # demonstration: the same intention, written two ways
  cat("== 1. blockwiseModules with only the power given ==\n")
  print(wgcna_report("blockwiseModules", list(power = 6), n_samples = 100, n_genes = 2000))
  cat("\n== 2. settings stated explicitly ==\n")
  print(wgcna_report("blockwiseModules", list(power = 12, networkType = "signed", TOMType = "signed", corType = "pearson",
                     deepSplit = 2, minModuleSize = 30, mergeCutHeight = 0.25, detectCutHeight = 0.995, pamRespectsDendro = TRUE,
                     maxBlockSize = 5000), n_samples = 100, n_genes = 2000, data_note = "log2(TPM + 1), 2,000 most variable genes",
                     power_note = "chosen with pickSoftThreshold (networkType = 'signed') as the lowest power with scale-free fit >= 0.85"))
}
