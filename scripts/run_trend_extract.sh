#!/bin/bash
cd .
for y in 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025; do
  out=results/pmc_trend/auto_$y.csv
  [ -s "$out" ] && continue
  ls data/pmc_trend/split/$y/*.xml | xargs python3 -I scripts/pmc_auto.py > "$out"
  echo "$y done $(wc -l < "$out")"
done
echo EXTRACT_DONE
