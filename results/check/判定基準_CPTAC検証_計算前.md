# CPTAC-3 外部検証：計算前に固定する判定基準
記入日時 2026-12-16（CPTACの発現データを1行も読む前に確定）。TCGAでの規則をそのまま使う。

## 0. データ
- GDC api.gdc.cancer.gov、program CPTAC、project CPTAC-3、open access、`STAR - Counts` の `tpm_unstranded`、`primary tumor` のみ、1患者1検体（重複があれば submitter_id の昇順で最初の1つ）。
- 生存は GDC の `demographic.vital_status`、`demographic.days_to_death`、`diagnoses.days_to_last_follow_up`。OS時間 = 死亡なら days_to_death、生存なら days_to_last_follow_up。時間が欠損または0以下の症例は除外。
- 調整変数は TCGA と同じ：年齢（`age_at_diagnosis`／365.25）と StageIV ダミー（`ajcc_pathologic_stage` が Stage IV* なら1）。CPTACにはHPV判定が揃わないため **HPV調整は行わない**（TCGAの「adj（HPVなし）」に相当する比較として報告する）。

## 1. 検証(a)：TCGA-HNSCのラミニンまとまりの移植
- 遺伝子リストは **TCGA-HNSC（STAR TPM、520腫瘍、2000遺伝子）で、MP切り捨て相関＋自動べき乗(10) の signed WGCNA が出したモジュールのうち LAMC2・LAMB3・ITGA2・LAMA3 を含むもの**。CPTACのデータを読む前に `results/cptac/laminin_module_TCGA.csv` に遺伝子名とkME重みを書き出して固定する。以後この一覧は変更しない。
- CPTAC側のスコア = そのリストのうちCPTACに存在する遺伝子だけを使い、log2(TPM+1) を遺伝子ごとにz化した行列の第1主成分。向きは「リスト内遺伝子との平均相関が正」になるよう揃える（TCGAと同じ ME() の規則）。
- 判定：年齢＋StageIV で調整した Cox（OS）で **HR>1 かつ p<0.05 なら再現、p≥0.05 なら非再現**。片側ではなく両側p。副次としてHR・95%CI・C-indexを報告する。
- 遺伝子の照合は gene symbol。リストの70%未満しか一致しない場合は「移植不能」として理由とともに報告する。

## 2. 検証(b)：CPTAC各がん種で 生 対 切り捨て
- TCGAと完全に同じパイプライン：タンパク質コード・平均 log2(TPM+1)>1 を50%以上の検体で満たす遺伝子から分散上位2000、z化。
- MP境目 = max((1+sqrt(p/N))^2, 遺伝子ごと独立シャッフル5回の最大固有値)。切り捨て = 境目以下の固有値を0にし、D^-1/2 で再正規化して対角を1にする。
- WGCNA：signed、((1+C)/2)^β、TOMType="signed"、deepSplit=2、minClusterSize=30、cutHeight=.995、kME整理（<0.3除去、<30で解体、<10で無効）、mergeCloseModules cutHeight=.25。べき乗は `pickSoftThreshold` の自動選択（NA なら12）。
- べき乗頑健性：べき乗 4,5,6,7,8,9,10,11,12,14,16,18 の12点で、生存と有意（q<0.05）なモジュールが1つ以上出た点の数。
- **救出B（主指標）**：切り捨てで q<0.05 のモジュールのうち、(i) 生の相関での対応モジュール（Jaccard最大、灰色が最大なら非有意扱い）の q≥0.05 で、かつ (ii) 細かい設定のWGCNA（deepSplit=4, minModuleSize=10, mergeCutHeight=.05）の対応モジュール（Jaccard≥0.2）が q<0.05 のもの。
- **喪失B**：生で q<0.05 のモジュールのうち、切り捨て側の対応モジュールが q≥0.05 で、かつ細かいWGCNAでは q<0.05 のもの。救出と喪失は必ず両方報告する。
- **偽陽性**：各がん種・各方法について、生存ラベルを200回並べ替えて有意モジュール数を数える。イベント10未満のがん種は並べ替えを行わず0とする。
- 成否の言い方：救出B − 喪失B が正で、並べ替えでの偽陽性率が生と同程度（±2ポイント以内）なら「TCGAと同じ傾向」。

## 3. 事前に分かっている限界（結果に必ず書く）
- CPTAC-3は1がん種あたりの人数が少なく、HNSCCは約110例で、TCGAで決めた適用範囲 **n≥250（p/n≤8）の外側**。したがって(b)で差が出なくても、それは方法の否定ではなく適用範囲の確認になる。n≥250 を満たすがん種があれば、それを主たる比較対象として分けて示す。
- HPV調整ができないため、(a)はTCGAの「HPV陰性のみ」の結果とは直接比較できない。
- 追跡期間がTCGAより短く、イベント数が少ない点も併記する。

## 追記（固定作業の実施記録、CPTACの発現データを読む前）
`scripts/85_freeze.R` を実行して遺伝子リストを確定した（2026-12-16）。
- TCGA-HNSC：境目 8.799、成分26個、自動べき乗 10。
- 4遺伝子の所属モジュール：LAMC2=M3, LAMB3=M3, ITGA2=M1, LAMA3=M3 → 多数決で **M3（232遺伝子）** を採用。**ITGA2 は含まれない**（別モジュール）ので、「ラミニン3遺伝子＋部分EMT」まとまりとして扱う。
- M3のTCGAでの成績：HR 1.332（1.141-1.554）、p=0.00027、q=0.0030（年齢＋StageIV＋HPV調整）。
- 固定ファイル：`results/cptac/laminin_module_TCGA.csv`（232遺伝子、kME付き、kME上位は INHBA, CAV1, LAMC2, LAMA3, SERPINE1, TGFBI, ITGA3, ITGA5）。

## 追記2（生存変数の定義、Coxを1本も当てはめる前）
GDCの項目の揃い具合を確認した結果（発現データ・生存解析は未実施）：vital_status 1866/1866、days_to_death 700、diagnoses.days_to_last_follow_up 1731、age_at_diagnosis 1781、ajcc_pathologic_stage 1818。
`follow_ups.*.days_to_follow_up` にはより長い追跡が入っている症例があるため、
- **主解析**：事前に宣言したとおり diagnoses.days_to_last_follow_up を使う。
- **感度解析**：生存例の打ち切り時間を max(days_to_last_follow_up, follow_ups の最大値) に置き換えた場合も併記する。
どちらを主にするかはここで固定し、結果を見てから入れ替えない。
