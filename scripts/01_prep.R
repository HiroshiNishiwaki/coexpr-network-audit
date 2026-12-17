.libPaths(c("./Rlib",.libPaths())); setwd(".")
library(data.table); library(readxl); library(matrixStats)
cdr <- as.data.table(read_excel("data/TCGA-CDR.xlsx", sheet="TCGA-CDR", guess_max=20000))[, -1]
h <- names(fread("data/pancan_geneExp.tsv", nrows=0)); al <- h[-1]
s <- data.table(aliquot=al, pat=substr(al,1,12), st=substr(al,14,15))
q <- fread("data/merged_sample_quality_annotations.tsv"); bad <- q[tolower(as.character(Do_not_use))=="true", unique(aliquot_barcode)]
s <- s[!aliquot %in% bad]; s <- merge(s, cdr[,.(pat=bcr_patient_barcode,type)], by="pat")
s <- s[st=="01" | (type=="LAML" & st=="03") | (type=="SKCM" & st=="06")]
s <- s[order(pat, st, aliquot)][!duplicated(pat)]
e <- fread("data/pancan_geneExp.tsv", select=c("gene_id", s$aliquot)); g <- e$gene_id; e <- as.matrix(e[,-1])
sym <- sub("\\|.*","",g); ok <- sym!="?" & !duplicated(sym); e <- e[ok,]; rownames(e) <- sym[ok]
e[e<0] <- 0; e <- log2(e+1)
num <- function(x) suppressWarnings(as.numeric(x))
stg <- function(x){ m <- regmatches(x, regexpr("(?<=^Stage )(IV|III|II|I)(?![IVX/S])", x, perl=TRUE)); r <- rep(NA_character_,length(x)); r[grepl("(?<=^Stage )(IV|III|II|I)(?![IVX/S])",x,perl=TRUE)] <- m; match(r,c("I","II","III","IV")) }
cl <- cdr[,.(pat=bcr_patient_barcode,type,age=num(age_at_initial_pathologic_diagnosis),sex=gender,
  stage=fifelse(is.na(stg(ajcc_pathologic_tumor_stage)), stg(clinical_stage), stg(ajcc_pathologic_tumor_stage)),
  OS=num(OS),OS.time=num(OS.time),PFI=num(PFI),PFI.time=num(PFI.time),Redaction)]
ax <- fread("data/hnsc_auxiliary.txt"); cl[, hpv := ax$hpv_status[match(pat, ax$bcr_patient_barcode)]][!hpv %in% c("Positive","Negative"), hpv:=NA]
cl <- cl[is.na(Redaction) | Redaction!="Redacted"]; s <- s[pat %in% cl$pat]
dir.create("data/by_type", showWarnings=FALSE); sm <- list()
for(t in sort(unique(s$type))){ a <- s[type==t]; m <- e[,a$aliquot]; colnames(m) <- a$pat
  m <- m[rowSums(is.na(m))==0,]; m <- m[rowMeans(m>1)>=0.5,]; v <- rowMads(m)
  m <- m[order(-v),][1:5000,]; C <- cl[match(a$pat,pat)]
  saveRDS(list(X=t(m), clin=C, sampletype=a$st), sprintf("data/by_type/%s.rds",t))
  sm[[t]] <- data.table(type=t,n=nrow(C),minMAD=round(sort(v,decreasing=TRUE)[5000],3),OS_ev=sum(C$OS,na.rm=T),PFI_ev=sum(C$PFI,na.rm=T),stage_ok=sum(!is.na(C$stage)),age_ok=sum(!is.na(C$age)),hpv_pos=sum(C$hpv=="Positive",na.rm=T),hpv_neg=sum(C$hpv=="Negative",na.rm=T)) }
sm <- rbindlist(sm); fwrite(sm,"results/cohorts.csv"); print(sm, nrows=50)
