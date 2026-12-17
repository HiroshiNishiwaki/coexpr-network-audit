# Supplementary Table 7: illustration of designs, from the saved variance components (results/truth/variance.csv).
# Applies the formulas of Fig. 6 with tools/coexpr_design.R; no new estimation. Cost: one donor = 1,000 cells.
setwd("."); source("tools/coexpr_design.R")
f <- "results/truth/variance.csv"
A <- cd_budget_fig6(f, list(c(20, 5000), c(10, 10000), c(50, 2000), c(100, 1000))); A$comparison <- "A. Same number of cells (100,000)"
B <- cd_budget_fig6(f, list(c(20, 5000), c(10, 11000), c(40, 2000), c(60, 1000), c(80, 500))); B$comparison <- "B. Same cost (donor = 1,000 cells)"
X <- rbind(A, B); utils::write.csv(X, "results/truth/budget_illustration.csv", row.names = FALSE); print(X, digits = 3)
