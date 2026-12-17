p <- "./results/truth/unseen_X.rds"; U <- readRDS(p); U <- Filter(function(u) u$ct!="unID",U); print(table(sapply(U,`[[`,"src"))); saveRDS(U,p)
