src <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
source("tools/wgcna_audit.R"); s <- fread("results/multiverse51/summary51.csv"); w <- fread("results/u1/u1_51.csv"); dir.create("results/audit_tool",showWarnings=FALSE)
for(cn in c("BRCA","GSE68465","THCA")){ X <- getco(cn)$X; d <- wa_diag(X); a <- s[cohort==cn]; cat(cn,"lam1 diff",d$lam1_frac-a$lam1_frac," near_edge",d$near_edge,a$near_edge," w diff",d$sign_balance_w-w[cohort==cn,w],"\n")
 if(cn=="BRCA"){ k <- wgcna_audit(X,"unsigned",6,.25,30,file="results/audit_tool/BRCA_unsigned6"); print(k) } }
e <- function(x) tryCatch({x;"NO ERROR"},error=function(z) conditionMessage(z)); cat("\n",e(wgcna_audit(X,power=6,mergeCutHeight=.25,minModuleSize=30)),"\n",e(wgcna_audit(X,"signed",12,minModuleSize=30)),"\n")
k <- wgcna_audit(X,"signed",12,.25,30,"signed",2,metacell_k=25,cell_type='T "cell"',file="results/audit_tool/t"); stopifnot(abs(wa_rmin(10,"unsigned")-.589)<.001,abs(wa_rmin(10,"signed")-.177)<.001); cat("OK\n")
