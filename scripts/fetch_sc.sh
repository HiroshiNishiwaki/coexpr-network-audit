#!/bin/bash
# Card 1 data: public processed matrices + author cell-type annotations only.
# Datasets frozen in results/check/判定基準_NC本気3枚_計算前.md before download.
set -u
B=./data/sc
mkdir -p $B
get(){ d=$1; u=$2; mkdir -p "$B/$d"; f="$B/$d/$(basename "$u")"
  [ -s "$f" ] || curl -sS --retry 4 --retry-delay 5 --max-time 3600 -o "$f" "$u"
  echo "$(du -h "$f" 2>/dev/null | cut -f1)  $f"; }

get GSE115978 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/GSE115978_counts.csv.gz
get GSE115978 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/GSE115978_cell.annotations.csv.gz
get GSE132465 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz
get GSE132465 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz
get GSE144735 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144735/suppl/GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz
get GSE144735 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144735/suppl/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz
get GSE174367 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5
get GSE174367 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_cell_meta.csv.gz
echo "ALL DONE"
