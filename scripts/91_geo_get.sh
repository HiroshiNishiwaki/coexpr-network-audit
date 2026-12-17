#!/bin/bash
# Download public GEO series matrices + their platform annotation files (anonymous FTP, no login).
D=./data/geo
for g in "$@"; do
  s=${g%%-*}; nn=${s#GSE}; [ ${#nn} -le 3 ] && d="GSEnnn" || d="GSE${nn:0:${#nn}-3}nnn"
  f="$D/${g}_series_matrix.txt.gz"
  if [ ! -s "$f" ]; then
    for k in 1 2 3 4 5; do
      curl -sS --max-time 1200 -o "$f" "https://ftp.ncbi.nlm.nih.gov/geo/series/$d/$s/matrix/${g}_series_matrix.txt.gz" && [ -s "$f" ] && break
      echo "retry $g $k"; sleep $((5*k))
    done
  fi
  p=$(zcat "$f" 2>/dev/null | sed -n '1,80p' | grep -m1 '^!Series_platform_id' | cut -f2 | tr -d '"')
  [ -z "$p" ] && p=$(zcat "$f" 2>/dev/null | sed -n '1,200p' | grep -m1 '^!Sample_platform_id' | cut -f2 | tr -d '"')
  pn=${p#GPL}; [ ${#pn} -le 3 ] && pd="GPLnnn" || pd="GPL${pn:0:${#pn}-3}nnn"
  a="$D/${p}.annot.gz"
  if [ ! -s "$a" ]; then
    curl -sS --max-time 900 -o "$a" "https://ftp.ncbi.nlm.nih.gov/geo/platforms/$pd/$p/annot/${p}.annot.gz" || true
  fi
  echo "$g platform=$p matrix=$(du -h "$f" 2>/dev/null|cut -f1) annot=$(du -h "$a" 2>/dev/null|cut -f1)"
done
