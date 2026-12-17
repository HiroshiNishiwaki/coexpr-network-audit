src <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
CO <- c(TY,GEOC,NCC); U <- mclapply(CO,function(cn) tryCatch(list(ds=cn,ct="bulk",X=getco(cn)$X),error=function(e) conditionMessage(e)),mc.cores=8); ok <- sapply(U,is.list); print(U[!ok]); cat("ok",sum(ok),"\n"); saveRDS(U[ok],"results/truth/bulk_X.rds")
