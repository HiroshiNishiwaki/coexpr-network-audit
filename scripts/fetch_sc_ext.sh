#!/bin/bash
# Datasets frozen in 判定基準_単一細胞拡張_計算前.md before download
B=./scratch/sc_ext; mkdir -p $B
get(){ g=$1; f=$2; mkdir -p $B/$g; [ -s $B/$g/$f ] || { curl -sS -f --retry 4 --retry-delay 5 --max-time 5000 -o $B/$g/$f.part https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:$((${#g}-3))}nnn/$g/suppl/$f && mv $B/$g/$f.part $B/$g/$f; }; echo "$(du -h $B/$g/$f 2>/dev/null|cut -f1) $g/$f"; }
get GSE131907 GSE131907_Lung_Cancer_cell_annotation.txt.gz; get GSE131907 GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz &
get GSE125449 GSE125449_Set1_barcodes.tsv.gz; get GSE125449 GSE125449_Set1_genes.tsv.gz; get GSE125449 GSE125449_Set1_matrix.mtx.gz; get GSE125449 GSE125449_Set1_samples.txt.gz
get GSE138852 GSE138852_counts.csv.gz; get GSE138852 GSE138852_covariates.csv.gz
get GSE96583 GSE96583_batch2.total.tsne.df.tsv.gz; get GSE96583 GSE96583_batch2.genes.tsv.gz; get GSE96583 GSE96583_RAW.tar
get GSE123813 GSE123813_bcc_all_metadata.txt.gz; get GSE123813 GSE123813_bcc_scRNA_counts.txt.gz
get GSE176078 GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz &
get GSE135893 GSE135893_IPF_metadata.csv.gz; get GSE135893 GSE135893_barcodes.tsv.gz; get GSE135893 GSE135893_genes.tsv.gz; get GSE135893 GSE135893_matrix.mtx.gz &
get GSE164378 GSE164378_sc.meta.data_3P.csv.gz; get GSE164378 GSE164378_RAW.tar &
get GSE178341 GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz; get GSE178341 GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz; get GSE178341 GSE178341_crc10x_full_c295v4_submit.h5 &
for f in AllCells.GeneIDs.txt.gz AllCells.Samples.CellType.MetadataTable.txt.gz AllCells.cellBarcodes.txt.gz RawCounts_Sparse.mtx.gz; do get GSE136831 GSE136831_$f; done
wait; echo ALL DONE
