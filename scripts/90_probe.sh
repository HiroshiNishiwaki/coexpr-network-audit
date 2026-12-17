#!/bin/bash
# Probe GEO series-matrix METADATA ONLY (first MBs of the gz) to check n and survival fields.
P=$1; shift
for g in "$@"; do
  n=${g#GSE}; if [ ${#n} -le 3 ]; then d="GSEnnn"; else d="GSE${n:0:${#n}-3}nnn"; fi
  u="https://ftp.ncbi.nlm.nih.gov/geo/series/$d/$g/matrix/${g}_series_matrix.txt.gz"
  code=$(curl -sS --max-time 90 -r 0-4000000 -o "$P/$g.gz" -w '%{http_code}' "$u" 2>/dev/null)
  if [ "$code" != "206" ] && [ "$code" != "200" ]; then echo "$g HTTP=$code"; continue; fi
  hdr=$(zcat "$P/$g.gz" 2>/dev/null | sed -n '1,100p')
  ns=$(echo "$hdr" | grep -m1 '^!Sample_geo_accession' | tr '\t' '\n' | tail -n +2 | wc -l)
  keys=$(echo "$hdr" | grep '^!Sample_characteristics_ch1' | cut -f2 | tr -d '"' | cut -d: -f1 | paste -sd'|' -)
  ttl=$(echo "$hdr" | grep -m1 '^!Series_title' | cut -f2 | tr -d '"' | cut -c1-70)
  echo "$g n=$ns | $ttl | $keys"
done
