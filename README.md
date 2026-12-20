# Co-expression network findings often fail to hold across settings and donors

Code, records and source data for the paper of the same title (manuscript in preparation).
Archived release: https://doi.org/10.5281/zenodo.25334439 (v1.0.0). Licence: MIT for code; CC BY 4.0 for text and source data.

## What is here

| Folder | Contents |
|---|---|
| `tools/` | Tools for other studies (see below): `coexpr_score.R` scores any module output as in the paper; `wgcna_report.R` writes the Methods paragraph and flags defaults; `coexpr_design.py` and `coexpr_design.R` plan donors and cells per donor |
| `results/check/` | The records written before calculation (`判定基準_*_計算前.md`), each with dated addenda and results. Three more are in `exploratory/` and `exploratory/confirm/`. `results/check/INDEX.md` lists all 48 in English, as in Supplementary Table 2 |
| `scripts/` | All analysis scripts, numbered in the order they were written, including analyses not reported in the paper (Supplementary Table 2, part B) |
| `exploratory/scripts/` | The three exploratory single-cell alternatives (Hotspot + Harmony, Hotspot + Leiden, cNMF) and the analysis of surviving factors |
| `exploratory/confirm/` | Frozen programs, index snapshot and data-set order for the independent test, with `frozen.sha256` |
| `results/` | Small result tables read by the figure and table scripts |
| `manuscript/figures/` | Figs. 1–6, the scripts that draw them and their source data (CSV) |
| `manuscript/supplement/` | Supplementary Figs. 1–10 and Tables 1–9, their scripts and source data |

Expression data are not redistributed. All are public; accessions are in Supplementary Table 8 and the CELLxGENE identifiers in Supplementary Table 5.

## Scoring a module method as in the paper

`tools/coexpr_score.R` (base R) scores the gene modules of any method: one label per gene (0 = unassigned) or a list of gene vectors. It gives significant factors and net recovery against a benchmark, turnover of significant and of top-20 factors between two outputs, the same turnover with randomized targets, κ = (T_rand − T_obs)/T_rand, donor halves of similar cell number and the prespecified rule (ratio ≤ 0.85, net recovery not lower). `scripts/191_check_score_tool.R` shows that it reproduces every saved single-cell score (736 rows).

```r
source("tools/coexpr_score.R")
sets <- cs_read_sets("chip.txt")              # Enrichr library text or GMT
B <- cs_prepare(sets, genes)                  # genes scored by your method
halves <- cs_donor_halves(donor_of_each_cell) # run your method on each half
cs_evaluate(list(list(labels_a1, labels_b1), list(labels_a2, labels_b2), list(labels_a3, labels_b3)), B)
```

## Writing the Methods paragraph

`tools/wgcna_report.R` writes the paragraph of Box 1 (item 1) from the arguments you passed to `blockwiseModules`, `TOMsimilarityFromExpr`, `TOMsimilarity` or hdWGCNA's `ConstructNetwork`. Settings left at their defaults are marked, and it warns where defaults differ between functions (in WGCNA 1.73, `blockwiseModules` builds an unsigned network with a signed TOM; `TOMsimilarity` uses an unsigned TOM; hdWGCNA 0.4.13 builds a signed network). Run `Rscript tools/wgcna_report.R` for an example.

## Planning a single-cell co-expression study

`tools/coexpr_design.py` (and the same calculations in `tools/coexpr_design.R`) estimates the variance of within-donor gene–gene correlations from pilot data, V = σd²/N + σc²/(NM). It returns:
- the cells per donor at which donor and cell noise are equal (M₀);
- the donors needed for a chosen reproducibility at a given number of cells per donor;
- the cost-optimal number of cells per donor M*.

It needs Python 3 and numpy (scipy only for .mtx input).

```bash
# from pilot data: counts (rows = cells, columns = genes, first column = cell id) and cell-to-donor labels
python tools/coexpr_design.py --counts pilot_counts.csv --donors pilot_donors.csv
# from variance components you already have
python tools/coexpr_design.py --sigma-d2 0.002 --sigma-c2 4.5 --tau2 0.004
# reproduce the values in Fig. 6 from the saved components
python tools/coexpr_design.py --check-fig6 manuscript/figures/source_data/variance.csv
```

In R: `Rscript tools/coexpr_design.R --check-fig6 manuscript/figures/source_data/variance.csv --budget` also prints the design comparison of Supplementary Table 6; `cd_estimate()`, `cd_report()` and `cd_compare()` do the rest.

Run it on one cell type at a time; it needs at least four donors with at least 100 cells. Limitations are printed with `--help`:
- The model concerns correlations within donors and does not include differences in mean expression between donors.
- It predicts the reproducibility of correlations, not of modules or recovered factors.
- Values beyond the depth of the pilot are extrapolated.

## Where each result comes from

| Result | Record | Scripts |
|---|---|---|
| Literature audit (Fig. 1a,b; Supplementary Fig. 1; Table 1) | `判定基準_PMC監査`, `判定基準_10年時系列監査` | `pmc_harvest.sh`, `run_trend_extract.sh`, `pmc_auto.py`, `pmc_type_recall.py`, `pmc_type_corrected.py` (article-level tables are not distributed; see below) |
| Blinded human re-reading of the audit sample (Table 1D) | `判定基準_監査の人間ブラインド読み直し` | `pmc_type_human_sheet.py`, `pmc_type_human.py`; answers and output in `results/pmc_trend/blind/` (the unblinding key is not distributed) |
| Turnover after changing type (Fig. 1c,d) | `判定基準_実験正解と別手法` | `164_methods.R`, `166_truth_main.R`, `168_truth_stats.R` |
| Ablation (Fig. 2) | `判定基準_仕組みの検証と患者数` | `167_mechanism.R`, `167b_mech_stats.R`, `188_ablation.R`, `188b_ablation_table.R` |
| TOM rank after switching type (Fig. 2a, *; exploratory, no record) | — | `174_mech_power.R` |
| Bulk alternatives and GTEx evaluation (Fig. 3; Supplementary Figs. 4, 5) | `判定基準_べき乗平均` | `170_avgtom.R`–`179_equalcount.R`, `190_kappa.R` |
| Single-cell alternatives (Fig. 4; Supplementary Figs. 6, 7, 8; Table 4) | `判定基準_単一細胞処方箋_開発`, `判定基準_単一細胞最終比較`, `判定基準_pseudobulkとHotspot`, `事前記録_探索3案`, `事前記録_生き残り標的` | `180_sc_dev.R`–`187_frames_score.R`, `exploratory/scripts/` |
| Independent confirmation (Fig. 5; Supplementary Fig. 9; Table 5) | `確認試験_HotspotHarmony` | `exploratory/confirm/` |
| Variance components (Fig. 6; Supplementary Fig. 10) | `判定基準_仕組みの検証と患者数` | `189_variance.R`, `tools/coexpr_design.py` |
| Design illustration (Supplementary Table 6) | `判定基準_仕組みの検証と患者数` (illustration from saved components) | `192_budget_illustration.R`, `tools/coexpr_design.R` |
| Check of the scoring tool | — | `191_check_score_tool.R`, `tools/coexpr_score.R` |
| Published studies (Supplementary Fig. 3) | `判定基準_トップ誌再解析` | `154_topjournal.R`; `161_topk.R` (top-5 GO terms, post hoc) |

## Reproducing the analyses

Software versions are listed in Supplementary Table 9.
- Main analyses: R 4.3.3, WGCNA 1.73, hdWGCNA 0.4.13 and Seurat 5.3.0.
- Hotspot and Harmony: Python 3.12.4 with hotspotsc 1.1.3 and harmonypy 0.0.10.
- cNMF: cnmf 1.7.1.

The random seed is 20261216 unless stated otherwise. The analyses were run on an HPC cluster. To check the independent test, compare `exploratory/confirm/` with `frozen.sha256`. The programs and the data-set order match. The record does not, because its addendum and results were appended after freezing.

## How to read the records

Each record states its question, data, settings, criteria and predictions before any results were computed. Changes and results are appended below the original text, with dates; nothing was overwritten. The records are dated files, not entries in a public registry. Predictions that turned out wrong are kept and listed in Supplementary Table 2, part C.

## Citation

Nishiwaki, H. Co-expression network findings often fail to hold across settings and donors. Manuscript in preparation (2026). Code: https://doi.org/10.5281/zenodo.25334439.

## Notes on this release

- Paths. Absolute paths and account names in scripts and records were replaced by paths relative to the repository root (`.`) and placeholders such as `YOUR_ACCOUNT`. Run scripts from the repository root. Large intermediate files are written to `./scratch`.
- Frozen files. The files listed in `exploratory/confirm/frozen.sha256` are distributed byte for byte as frozen, so that their checksums can be verified. They may contain the original absolute paths; adjust these in a copy to run them.
- Identifiers withheld. The paper does not name individual studies. In this release, PubMed Central identifiers in the records and the accessions of the four re-analysed published studies are replaced by labels such as `[article 01, ID withheld]` and `[study A data]`. The original identifiers are available to editors and reviewers on request. For the same reason, the article-level tables of the literature audit are not distributed; aggregate counts are in Supplementary Table 1 and `results/pmc_trend/by_year.csv`.
- Data. Expression data and benchmark gene sets are public and are not redistributed. `data/tftruth/chip.txt` and `perturb.txt` are the Enrichr libraries "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X" and "TF_Perturbations_Followed_by_Expression" (download from the Enrichr library page).
- The originals of all records are unchanged; changes made for this release concern only paths and identifiers.
