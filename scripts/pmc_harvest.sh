#!/bin/bash
# Harvest PMC full texts for the 2015-2025 trend audit.
# Query frozen in results/check/判定基準_10年時系列監査_計算前.md (same as the 145-paper audit, year varied).
set -u
B=./data/pmc_trend
mkdir -p "$B/ids" "$B/xml"
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
for Y in 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025; do
  Q="(WGCNA[TIAB] OR \"weighted gene co-expression network analysis\"[TIAB] OR \"weighted gene correlation network analysis\"[TIAB]) AND (\"${Y}/01/01\"[PDAT]:\"${Y}/12/31\"[PDAT]) AND English[Language] AND \"open access\"[filter]"
  if [ ! -s "$B/ids/$Y.txt" ]; then
    curl -sS --retry 3 --max-time 180 -G "$E/esearch.fcgi" \
      --data-urlencode "db=pmc" --data-urlencode "retmax=5000" --data-urlencode "term=$Q" \
      -o "$B/ids/$Y.xml"
    grep -o "<Id>[0-9]*</Id>" "$B/ids/$Y.xml" | sed 's/<[^>]*>//g' > "$B/ids/$Y.txt"
  fi
  echo "$Y hits=$(grep -o '<Count>[0-9]*</Count>' "$B/ids/$Y.xml" | head -1 | sed 's/<[^>]*>//g') ids=$(wc -l < "$B/ids/$Y.txt")"
done

# fetch full texts in batches of 20 ids
for Y in 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025; do
  mkdir -p "$B/xml/$Y"
  n=0
  while read -r -a batch; do
    ids=$(IFS=,; echo "${batch[*]}")
    first=${batch[0]}
    out="$B/xml/$Y/batch_${first}.xml"
    if [ ! -s "$out" ]; then
      curl -sS --retry 3 --retry-delay 3 --max-time 240 -G "$E/efetch.fcgi" \
        --data-urlencode "db=pmc" --data-urlencode "id=$ids" --data-urlencode "retmode=xml" -o "$out"
      sleep 0.35
    fi
    n=$((n+1))
  done < <(xargs -n 20 < "$B/ids/$Y.txt")
  echo "$Y batches=$n files=$(ls "$B/xml/$Y" | wc -l)"
done
echo "HARVEST DONE"
du -sh "$B/xml"
