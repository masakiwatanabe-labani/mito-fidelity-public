#!/usr/bin/env python3
"""ledger/datasets.tsv と ledger/pairs.tsv を書く。n は ledger/samples.tsv から数えた値と照合する。
使い方: python3 -I scripts/build_datasets_pairs.py"""
import csv, collections
S = list(csv.DictReader(open('ledger/samples.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE))
def n(gse, groups, tissue=None, muscle=None):
    return sum(1 for r in S if r['gse'] == gse and r['group'] in groups and (tissue is None or r['tissue'] == tissue) and (muscle is None or r['muscle_name'] == muscle))
DC = ['gse', 'pmid', 'species', 'platform', 'n_case', 'n_control', 'control_type', 'genotype_per_sample_available', 'processed_matrix_available', 'raw_available', 'superseries_or_overlap', 'usable(yes/no/conditional)', 'reason', 'role']
H, M = 'Homo sapiens', 'Mus musculus'
D = []
def ds(*a): D.append(dict(zip(DC, a)))
# ---- ヒト ミトコンドリア病
ds('GSE1462', '15728662', H, 'GPL96 Affymetrix HG-U133A (1色)', f"{n('GSE1462', ['A3243G-MELAS','A3243G-PEO','mtDNA common deletion'])} (欠失 4; A3243G-PEO 4; A3243G-MELAS 4)", n('GSE1462', ['control']),
   '健常（Series_summary: age-matched healthy individuals）。サンプルごとの年齢・性別は GEO になし', 'yes（Sample_title の群名）', 'yes（series_matrix 719K）', 'yes（CEL, RAW.tar 52M）', 'なし',
   'conditional', '[ヒト・ミト] 対照が 3 例で G1 の基準（≥4）に届かない。筋の種類・性別・年齢が不明。補助（再現の確認）に限る')
ds('GSE43698', '24484525', H, 'GPL13607 Agilent 8x60K (1色 Cy3)', f"11 (TK2 {n('GSE43698', ['TK2 deficiency (mtDNA depletion)'])}; mtDNA 大欠失 {n('GSE43698', ['mtDNA large deletion'])}; SUCLA2 1; 遺伝子型不明 2)", n('GSE43698', ['control']),
   '健常小児（原著: 神経筋疾患のない小児の整形外科手術時の下肢筋）。対照 1・6・13・13 歳、TK2 は 2〜3 歳、欠失は 5〜30 歳で、年齢は一致していない', 'yes（GEO description の患者番号を原著 Table 1 と照合。2 例は対応なし）', 'yes（series_matrix 9.5M）', 'yes（RAW.tar 359M）',
   'SuperSeries ではない。同じシリーズに UCMD 8・CMD 3・DMD 3（非ミトの疾患対照に使える）', 'yes', '[ヒト・ミト] TK2 4 対 対照 4、mtDNA 大欠失 4 対 対照 4。1 色（Cy3）で共通リファレンスではない。筋は大腿四頭筋か三角筋でサンプルごとには不明。「mtDNA depletion」5 例のうち 1 例は SUCLA2')
ds('GSE129811', '31523008（GEO の登録。この PMID は Forsström 2019。ナイアシンの論文は PMID 32640244）', H, 'GPL23227 BGISEQ-500 (RNA-seq)', f"{n('GSE129811', ['patient_0m_untreated'])}（0 か月: TWNK 2; 単一欠失 2）", n('GSE129811', ['control_0m_untreated']),
   '健常、性別・年齢を一致（患者 1 人に対照 2 人、Readme_PatientControlMatching.txt）。0 か月は未投与（treatment: control）', 'yes（genotype: Twinkle mutation / single mtDNA deletion）', 'yes（HTSeq counts 1.4M、DESeq normCounts 3.9M）', 'yes（SRA SRP192572）',
   '同一個体の複数時点（13 人から 29 サンプル）。Patient1 は 0 か月なし', 'yes', '[ヒト・ミト] 0 か月だけを使う（患者 4 対 対照 8）。対照側に未投与サンプルあり。患者 4 人は遺伝子型が 2+2 で混在。性別・年齢はサンプル項目になし')
ds('GSE42986', '23894440', H, 'GPL16240 Affymetrix HuEx-1.0-ST (1色, custom CDF)', '筋: 13 サンプル（個体としては 12 と推定）', '筋: 10 サンプル（個体としては 8 と推定）',
   '混合: 健常成人 3（59〜67 歳）＋疾患対照 5（PDHc 欠損 2、PC 欠損 1、MEF2C 欠失 1、自律神経障害 1、0.75〜10 歳）。年齢は一致していない', 'partial（Sample_title に遺伝子・変異があるのは筋で 5 個体: POLG, MPV17, RRM2B, m.12264C>T, m5537insT）', 'yes（series_matrix 3.1M）', 'yes（RAW.tar 1.1G）',
   '同一個体の FlashFrozen と Isopentane の重複あり。線維芽細胞 24 サンプルは一部が筋と同じ個体（原著）', 'conditional', '[ヒト・ミト] accession は実在し内容も一致。n は足りるが、原因が雑多（遺伝子確定は一部）で対照の半分以上が他疾患。個体 ID がなく重複は記述・性別・年齢からの推定。機能クラスを割り当てられない')
ds('EGAS00001004647 (Hathazi 2020)', '33128823', H, 'RNA-seq（機種は未確認）', '6（本文）／サンプルコードの列挙は 5', '5', 'NA（原著で未確認）', 'yes（RIRCD、m.14674T>C）', 'no（公開の行列なし。EGA は申請制）', 'EGA（申請制）', 'プロテオームは PXD020181',
   'no', '[ヒト・ミト] RNA-seq の登録先は EGA（EGAS00001004647）で、利用には申請が必要。公開データだけでは使えない。筋は外側広筋（原著 Methods）')
ds('GSE18715', 'NA（GEO に登録なし）', H, 'GPL570 Affymetrix HG-U133 Plus 2.0 (1色)', n('GSE18715', ['POLG patient']), n('GSE18715', ['control']),
   '「control subject」。3 つの年齢区分で患者に合わせて選択（overall_design）。健常かどうかは GEO に記載なし', 'partial（全例 POLG。変異の内容はなし）', 'yes（series_matrix 5.5M）', 'yes（RAW.tar 150M）', 'なし',
   'yes', '[ヒト・ミト・追加探索] POLG 患者 6 対 対照 12。対応する論文が GEO に登録されておらず、対照の性質と筋の種類が未確認')
ds('GSE222921', 'NA', H, 'RNA-seq', '6', '3', '健常', 'yes', 'NA', 'NA', 'なし', 'no', '[ヒト・ミト・追加探索] 皮膚線維芽細胞で、筋ではない（除外）')
# ---- ヒト non_primary
ds('GSE115650', '30312408', H, 'GPL16791 HiSeq 2500 (RNA-seq)', n('GSE115650', ['FSHD']), n('GSE115650', ['control']), '非罹患者（quadriceps）。対照の年齢・性別は項目なし', 'NA（overall_design: 募集 36 人は FSHD1 34・FSHD2 2。サンプルごとの区別は GEO になし）', 'yes（genecounts 1.6M）', 'yes（SRA）', 'GSE140261 と個体が重複（対照 8 例は同じ ID）', 'yes', '[ヒト・non_primary] FSHD。GitHub の統合行列にも含まれる')
ds('GSE140261', '32083293', H, 'GPL16791 HiSeq 2500 (RNA-seq)', n('GSE140261', ['FSHD_visitII']), n('GSE140261', ['control_visitI']), 'GSE115650 と同じ対照（visit I）', 'NA', 'yes（genecounts 1.4M）', 'yes（SRA）', 'GSE115650 の 1 年後の再生検。patient_id 34/35 が一致', 'no', '[ヒト・non_primary] GSE115650 と同一個体。両方を独立なコホートとして数えない')
ds('GSE175861', 'NA（GEO に登録なし）', H, 'GPL11154 HiSeq 2000 (RNA-seq)', n('GSE175861', ['DMD', 'BMD', 'Hyper CK / BMD']), n('GSE175861', ['control']), '非罹患 1 例（9 歳）', 'yes（dystrophin 変異）', 'yes（featureCounts 438K）', 'yes（SRA）', 'なし', 'no', '[ヒト・non_primary] 対照が 1 例。単独では比較できない（統合行列の中でなら conditional）')
ds('GSE184951', '35316212', H, 'GPL24676 NovaSeq 6000 (RNA-seq)', f"{n('GSE184951', ['DM1_untreated'])}（運動前）", n('GSE184951', ['control_untreated']), '健常、年齢・体格を一致（overall_design）', 'NA（CTG リピート数は GEO になし）', 'yes（サンプルごとの geneCounts、RAW.tar 16M）', 'yes（SRA）', 'DM1 11 人は運動の前後で 2 サンプル', 'yes', '[ヒト・non_primary] DM1、外側広筋。運動前だけを使う')
ds('GSE201255', '36222125', H, 'GPL21697 NextSeq 550 (total RNA-seq)', f"{n('GSE201255', ['CDM'])} CDM + {n('GSE201255', ['DM1'])} DM1", f"{n('GSE201255', ['PeCo'])} 小児 + {n('GSE201255', ['AdCo'])} 成人", '非罹患（小児・成人）', 'NA', 'yes（raw_counts 4.0M）', 'NA（series の relation に SRA なし）', 'なし', 'yes', '[ヒト・non_primary] 先天性 DM と成人 DM1。筋の種類が複数（外側広筋 40、前脛骨筋 24 ほか）。小児の対照があるので TK2（小児）の特異性の対照に向く')
ds('GSE202745', '35563815', H, 'GPL24676 NovaSeq 6000 (RNA-seq)', f"{n('GSE202745', ['LGMD-R12'])} サンプル（16 人）", f"{n('GSE202745', ['control'])} サンプル（15 人）", '健常、年齢一致、男性のみ（overall_design）', 'NA', 'yes（RawCountsTable 5.7M）', 'NA', '同一個体から 3 筋', 'yes', '[ヒト・non_primary] LGMD-R12（ANO5）。個体を単位にする必要あり')
ds('GitHub Hirriririir/MyoSpectrum（旧 Myopathy_spectrum）', '38600180', H, '統合 RNA-seq', 'NA', 'NA', 'NA', 'NA', 'yes（Integration data/All_muscle_L_raw.csv 51.6M、All_muscle_L_combatseq.csv 51.6M）', 'NA', '上の 6 シリーズ＋GTEx＋Helsinki（GSE151757 を含む）', 'conditional', '[ヒト・non_primary] 統合カウント行列あり（リポジトリは MyoSpectrum に改名、旧 URL は転送）。行列の中身（サンプル数・列名）は未取得。Helsinki と GTEx の利用条件は未確認')
ds('GSE6011', '17264171', H, 'GPL96 Affymetrix HG-U133A (1色)', n('GSE6011', ['DMD']), n('GSE6011', ['control']), '神経筋疾患の診断がつかなかった診断用検体（overall_design）。年齢を合わせてある', 'NA（免疫染色での診断。変異は補足の PDF）', 'yes（series_matrix 4.4M）', 'yes（RAW.tar 129M）', 'なし', 'yes', '[ヒト・non_primary・DMD] 発症前の DMD 小児の大腿四頭筋。第 4 版 A-1 の条件（case≥5、control≥4、行列あり）を満たす。種間射影の陽性対照。本文の n（22）と GEO（23）が 1 例違う')
ds('GSE38417', 'NA（GEO に登録なし）', H, 'GPL570 Affymetrix HG-U133 Plus 2.0 (1色)', n('GSE38417', ['DMD']), n('GSE38417', ['control']), '「CONTROL」。年齢は unknown、健常かどうかの記載なし', 'NA', 'yes（series_matrix 4.2M）', 'yes（RAW.tar 177M）', 'なし', 'yes', '[ヒト・non_primary・DMD] DMD 16（11 か月〜8 歳）対 対照 6。論文の登録がなく対照の素性が不明。種間射影の陽性対照')
ds('GSE109178', '25313409; 32592467', H, 'GPL570 Affymetrix HG-U133 Plus 2.0 (1色)', f"DMD {n('GSE109178', ['DMD'])}; BMD {n('GSE109178', ['BMD'])}; LGMD2I {n('GSE109178', ['FKRP'])}; LGMD2B {n('GSE109178', ['DYS'])}", n('GSE109178', ['CTRL']), '正常対照（overall_design）', 'partial（mutation の項目）', 'yes（series_matrix 11M）', 'yes（RAW.tar 217M）', 'なし', 'yes', '[ヒト・non_primary・DMD ほか] 外側広筋。診断の項目がなく、群はタイトルの符号による。種間射影の陽性対照')
ds('GSE291383', 'NA', H, 'RNA-seq', '12 DMD + 6 BMD', '0', 'なし', 'NA', 'yes', 'NA', 'なし', 'no', '[ヒト・non_primary・DMD] 対照がない（除外）')
ds('GSE47881', 'NA', H, 'GPL570', 'NA', '45（運動前）', '健常 18〜75 歳', 'NA', 'yes', 'yes', 'なし', 'no', '[分散の借り先] GPL570 の健常筋。分散の推定以外には使わない')
ds('GSE9676', 'NA', H, 'GPL96 / GPL97', 'NA', '30 人', '健常（若年・高齢、男女）', 'NA', 'yes', 'yes', 'なし', 'no', '[分散の借り先] GPL96 の健常筋。分散の推定以外には使わない')
ds('GTEx v8 Muscle - Skeletal', 'NA', H, 'RNA-seq', 'NA', '803', '剖検の骨格筋', 'NA', 'yes（組織別 TPM 63 MB）', 'dbGaP', 'なし', 'no', '[分散の借り先] ヒト RNA-seq。分散の推定以外には使わない')
# ---- マウス ミト
ds('GSE224780', '37222423', M, 'GPL19057 NextSeq 500 (RNA-seq)', n('GSE224780', ['Cox10 KO'], 'Muscle'), n('GSE224780', ['Ctrl'], 'Muscle'), '同腹かどうかは GEO になし（genotype: Ctrl）', 'yes', 'yes（サンプルごとの txt、RAW.tar 6.4M）', 'yes（SRA）',
   '筋 12・肝 12・視床下部 8、すべて 200 日齢。同一マウスの複数組織かは不明', 'yes', '[マウス・ミト] Cox10 筋特異的 KO。筋は各群 6（オス 3・メス 3）。事前情報の「オス」と違い、GEO では筋・肝はオスとメスが半々（視床下部はオスのみ）。原著は「特記なければオスのみ」と書いており食い違う。筋はふくらはぎ（腓腹筋＋ヒラメ筋）')
ds('GSE273310', '39379554', M, 'GPL13112 HiSeq 2000 (RNA-seq)', f"腓腹筋 {n('GSE273310', ['Chchd10 G58R/+; Dele1+'], 'skeletal muscle', 'Gastrocnemius')}; 前脛骨筋 {n('GSE273310', ['Chchd10 G58R/+; Dele1+'], 'skeletal muscle', 'Tibialis anterior')}（G58R/+; Dele1+）",
   f"腓腹筋 {n('GSE273310', ['Chchd10+/+; Dele1+'], 'skeletal muscle', 'Gastrocnemius')}; 前脛骨筋 {n('GSE273310', ['Chchd10+/+; Dele1+'], 'skeletal muscle', 'Tibialis anterior')}（+/+; Dele1+）", '同じ交配の Chchd10+/+; Dele1+（Dele1+/- を含む）', 'yes（1 サンプルは GEO の characteristics がタイトルと食い違う）',
   'yes（Lin 2024 の Dataset EV7・EV8・EV9 に length-scaled counts、45,706 遺伝子。GEO には ANCOVA 調整済みの値のみ）', 'yes（SRA、64 ラン、93.6 GB）',
   '心臓 24・腓腹筋 24・前脛骨筋 16。2×2 は腓腹筋 6・6・6・6、前脛骨筋 4・4・4・4、心臓 6・6・6・6。GSE273193 と同じモデル・日齢', 'yes', '[マウス・ミト] Chchd10 G58R × Dele1、P28。性別は Dataset EV にある（腓腹筋: 対照 F4 M2、ほか 3 群 F3 M3。前脛骨筋: G58R;Dele1+ が F3 M1、ほか F2 M2）。GSM8425985 は GEO の genotype が Dele1+ だがタイトルと EV7 は Dele1-/-')
ds('GSE273193', '39379554', M, 'GPL23038 Clariom S Mouse (1色)', n('GSE273193', ['G58R Dele1 +']), n('GSE273193', ['C10WT Dele +']), 'C10WT; Dele1+', 'yes', 'yes（series_matrix 1.6M）', 'yes（CEL, RAW.tar 24M）', 'GSE273310 と同じモデル・組織・日齢。個体の重複は不明。Dele1 KO の群も各 4（G58R Dele1 KO 4、C10WT Dele KO 4）', 'yes', '[マウス・ミト] Chchd10 G58R、P28 腓腹筋、4 遺伝子型 × 4。GSE273310 と独立のモデルとしては数えない')
ds('GSE273192', '39379554', M, 'GPL23038 Clariom S Mouse (1色)', '8（Tfam f/f; Ckmm-cre: Dele1+/- 4、Dele1-/- 4）', '8（Tfam f/+; cre なし: Dele1+/- 4、Dele1-/- 4）', 'Ckmm-cre なし; Tfam f/+', 'yes', 'yes（series_matrix 1.6M）', 'yes（CEL, RAW.tar 23M）', 'なし', 'conditional', '[マウス・ミト・心臓] Tfam 筋・心特異的欠損 × Dele1、P56 の心臓、2×2 各 4。骨格筋ではないので補助')
ds('GSE273187', '39379554', M, 'GPL23038 Clariom S Mouse (1色)', '8（S59L/+: Dele1+/- 4、Dele1-/- 4）', '7（+/+: Dele1+/- 4、Dele1-/- 3）', '同じ交配の Chchd10+/+', 'yes（characteristics。source_name は 1 サンプルで食い違う）', 'yes（series_matrix 1.5M）', 'yes（CEL, RAW.tar 22M）', 'なし', 'conditional', '[マウス・ミト・心臓] Chchd10 S59L × Dele1、P140 の心臓、2×2 は 4・4・4・3。性別は項目なし。補助')
ds('GSE132234', '32463360', M, 'GPL19057 NextSeq 500 (RNA-seq)', 'NA', 'NA', 'DMSO', 'NA', 'yes（mick_counts.txt.gz 3.2M）', 'yes', 'なし', 'conditional', '[培養系] C2C12 の筋芽細胞 45・分化 24 時間 9・筋管 42 に阻害剤（piericidin、antimycin、oligomycin ほか）。96 サンプル。主の対比は、導入遺伝子なしの筋管での piericidin・antimycin・oligomycin 各 3 対 DMSO 3（10 時間）。用量は GEO になく原著（PMID 32463360）による')
ds('CRA022003 (GSA; Bond 2025)', '40057508', M, 'Illumina NovaSeq 6000 (RNA-seq, paired)', '6', '6', 'PolG cont（原著）', 'yes（実験名に cont1〜6、mut1〜6）', 'no（FASTQ のみ）', 'yes（GSA、12 ラン、24 ファイル、44.27 GB）', 'PRJCA034779', 'conditional', '[マウス・ミト] ACTA1-creERT2 誘導型 Polg 変異、前脛骨筋、短期コホート。ラン情報は 2026-12-02 にブラウザで取得できた（curl は不可）。リード長・性別・週齢は GSA のページにない。使うには FASTQ からの定量が必要')
ds('PRJEB73353 (ENA; Pradhan 2025)', '40681476', M, 'NextSeq 500 (RNA-seq, paired)', '大腿四頭筋 6; 外眼筋 5', '大腿四頭筋 6; 外眼筋 6', 'WT 同腹（原著）', 'yes（sample_alias）', 'no（ENA は FASTQ のみ。論文の Table S1 の中身は未確認）', 'yes（ENA）', '大腿四頭筋と外眼筋は同一マウスの可能性。snRNA-seq の登録先は Data Availability に記載なし', 'conditional', '[マウス・ミト] Deletor、22〜24 か月齢のオス（原著）。n は足りるが、使うには FASTQ からの定量が必要')
ds('GSE21961', 'NA（GEO に登録なし）', M, 'GPL1261 Affymetrix Mouse430_2 (1色)', '8', '8', 'WT', 'yes', 'yes', 'yes', 'なし', 'no', '[マウス・ミト] Deletor だが組織は小脳と海馬。骨格筋ではない（除外）')
ds('GSE18119', 'NA（GEO に登録なし）', M, 'GPL1261 Affymetrix Mouse430_2 (1色)', n('GSE18119', ['Deletor']), n('GSE18119', ['WT']), 'WT', 'yes', 'yes（series_matrix 1.3M）', 'yes（RAW.tar 33M）', 'なし', 'conditional', '[マウス・ミト・追加探索] Deletor の骨格筋（大腿四頭筋、21〜26 か月齢）のアレイはこちら。Deletor 3 対 WT 4 で基準（≥4）に 1 例足りない')
ds('GSE199201', '35765148', M, 'GPL13112 HiSeq 2000 (RNA-seq)', n('GSE199201', ['K320E-skm']), n('GSE199201', ['wild-type']), 'wild-type', 'yes', 'conditional（FPKM 920K のみ。カウント表なし）', 'yes（SRA）', 'なし', 'yes', '[マウス・ミト] K320E-Twinkle 筋特異的、24 か月齢の前脛骨筋、4 対 4（オス・メス混在）。accession は原著本文で確認')
ds('GSE38449', '23341978', M, 'GPL11533 Affymetrix MoGene-1.1-ST (1色)', n('GSE38449', ['Tk2 KO'], 'skeletal muscle'), n('GSE38449', ['WT'], 'skeletal muscle'), 'WT', 'yes', 'yes（series_matrix 1.1M）', 'yes（RAW.tar 52M）', '同じシリーズに心臓 3 対 3', 'conditional', '[マウス・ミト・追加探索] Tk2 KO、11 日齢の後肢筋。ヒトの TK2 と同じ遺伝子の唯一のモデルだが 3 対 3 で基準に届かない')
ds('GSE21189', '20628647', M, 'GPL1261 Affymetrix Mouse430_2 (1色)', n('GSE21189', ['Polg D257A/D257A']), n('GSE21189', ['Polg +/+']), 'Polg+/+', 'yes', 'yes（series_matrix 1.8M）', 'yes（RAW.tar 37M）', 'なし', 'yes', '[マウス・ミト・追加探索] mtDNA mutator（Polg D257A、全身）、13 か月齢オスの腓腹筋、5 対 5')
ds('GSE77821 / GSE77822', 'NA（GEO に登録なし）', M, 'GPL10787 Agilent 8x60K', '4 / 4', '4 / 4', 'WT', 'yes', 'yes（series_matrix 各 2.3M）', 'yes（Agilent txt）', 'GSE77823 の SubSeries。M1 と M2 は同一個体の可能性', 'conditional', '[マウス・ミト・追加探索] Pus1 KO。overall_design は two-color、GEO の channel_count は 1 で食い違う。2 色なら logFC の定義が変わるので、使う前に生ファイルの列で確認が必要。筋の解剖学的な名前が不明')
ds('GSE198071', '36598990', M, 'RNA-seq', '14（4・6・8 週 各 4、10 週 2）', '14（4・6・8 週 各 4、10 週 2）', '同腹の wild-type', 'yes', 'conditional（normDESEQ.xlsx のみ。生のカウント表なし）', 'yes（SRA、サンプルごとの relation）', 'なし', 'conditional', '[マウス・ミト・追補の追加検索] Mfn1/Mfn2 二重欠損（Myl1-Cre）、前脛骨筋、4・6・8・10 週齢。骨格筋で同一モデルの複数時点がある唯一の候補。ミトコンドリア融合の欠損で、既存の機能クラスには入らない')
# ---- マウス non_primary
ds('GSE156267', 'NA（GEO に登録なし）', M, 'RNA-seq', n('GSE156267', ['mdx-/-']), n('GSE156267', ['Wild Type']), 'Wild Type', 'yes', 'no（count_table.txt.gz は 830 遺伝子だけで、全遺伝子の表ではない）', 'yes', 'miR-133b KO との 2×2', 'conditional', '[マウス・non_primary] mdx、P30 の前脛骨筋、4 対 4。公開のカウント表が一部の遺伝子だけなので、FASTQ からの再処理が必須')
ds('GSE127929', '32664808', M, 'RNA-seq', n('GSE127929', ['mdx/mTR']), n('GSE127929', ['C57Bl/6']), 'C57Bl/6', 'yes', 'yes（deseq.counts）', 'yes', 'なし', 'conditional', '[マウス・non_primary] mdx/mTR（二重欠損）、4 か月齢オスの前脛骨筋、6 対 6。単純な mdx ではない')
ds('GSE217928', '38424446', M, 'RNA-seq', n('GSE217928', ['DEN_whole']), n('GSE217928', ['sham_whole']), 'sham', 'NA（野生型）', 'yes（counts_RPMs_RPKMs.xls）', 'yes', '同じシリーズに単離筋線維 4 対 4', 'yes', '[マウス・non_primary] 除神経、前脛骨筋（全筋）、4 対 4。除神経後の日数は GEO の項目になし')
ds('GSE198229', '35482926', M, 'RNA-seq', f"{sum(1 for r in S if r['gse'] == 'GSE198229' and r['tissue'] == 'skeletal muscle' and r['treatment'] == 'non-exercised' and r['group'] != 'B6 control')} (CO1V421A 6; ND6P25L 6; ND5S204F 6; ANT1-/- 6)",
   sum(1 for r in S if r['gse'] == 'GSE198229' and r['tissue'] == 'skeletal muscle' and r['treatment'] == 'non-exercised' and r['group'] == 'B6 control'), 'C57BL/6 の非運動群。4 系統で共有', 'yes（系統）。ヘテロプラスミーの個体値はなし', 'yes（counts 1.9M）', 'yes（SRA、ペア 150×2）', 'なし', 'yes',
   '[マウス・ミト] mtDNA 変異 3 系統と ANT1 欠損、ヒラメ筋、非運動の各 6 対 共有対照 6。性別・週齢は GEO になし。4 系統は対照を共有するので、統合では共分散を入れる（第 5 版の決定）')
ds('GSE201133', '36593964', M, 'RNA-seq', '28（除神経後 1〜28 日、各 4）', n('GSE201133', ['denervation_Day0']), 'Day0', 'NA（野生型）', 'conditional（FPKM のみ）', 'NA', 'なし', 'conditional', '[マウス・non_primary] 除神経の時系列、腓腹筋、各時点 4。カウント表がない')
ds('GSE330085', '42463245', M, 'RNA-seq', n('GSE330085', ['C26 pre-cachexia']), n('GSE330085', ['sham']), 'sham、性別一致', 'NA（野生型）', 'yes（gene_counts）', 'yes', 'なし', 'yes', '[マウス・non_primary] がん悪液質（C26）、前脛骨筋、8 対 8（オス 4・メス 4）。悪液質の発症前の段階')
ds('GSE221210', '37697056', M, 'NextSeq 2000 (RNA-seq, single)', '5（steady-state WT-trained。ほかに acute-exercise の WT-trained-ctrl 5）', '5（steady-state WT-untrained。ほかに WT-untrained-ctrl 5）', '非訓練（sedentary）の野生型', 'yes（genotype: wildtype）', 'no（GEO の補足は TPM・log2FC・FDR の xlsx。生のカウント表はない）', 'yes（SRA、対象 20 ラン 23.9 GB）', 'なし', 'conditional', '[マウス・陰性対照（第 7 版で PI が決定）] 健常マウスの持久運動トレーニング（トレッドミル 4 週）、大腿四頭筋。台帳の samples.tsv に 20 行（ランの一覧は pipeline/manifests/GSE221210.tsv、根拠は meta/agent_v6_data/GSE221210_family.soft.gz と runinfo）。性別・週齢・最終運動からの時間は GEO になく原著による。FASTQ から定量')
ds('GSE226898', '39422661', M, 'RNA-seq', n('GSE226898', ['KIC (pancreatic cancer)']), n('GSE226898', ['KI control']), 'Cre なしの KI', 'yes', 'conditional（正規化カウントのみ）', 'yes', 'なし', 'conditional', '[マウス・non_primary] 膵がん悪液質（KIC）、腓腹筋、オス 4 対 4。生のカウント表がない')
# 役割（指示書 第 6 版、2026-12-03。主役の成分を「一次的ミトコンドリア障害の共通成分」に替えた。変更の理由は prereg/CHANGELOG.md）
EST_M = 'estimation_mouse_mito（共通成分の推定。1 つ抜きの単位はグループ）'
ROLE = {'GSE273310': EST_M + '：グループ Chchd10。腓腹筋の Dele1+ 群（+/+ と +/-）で G58R 対 野生型。Dele1-/- は共通成分の推定に使わない（副次解析の 2×2 のみ）。前脛骨筋は記述のみ。心臓は auxiliary',
        'GSE224780': EST_M + '：グループ Cox10', 'GSE199201': EST_M + '：グループ Twinkle', 'GSE18119': EST_M + '：グループ Twinkle',
        'PRJEB73353 (ENA; Pradhan 2025)': EST_M + '：グループ Twinkle。大腿四頭筋 12 本のみ（遺伝子型は提出ファイル名に従う：pipeline/qc/GENOTYPE_PRJEB73353.md）。外眼筋は使わない',
        'CRA022003 (GSA; Bond 2025)': EST_M + '：グループ Polg', 'GSE21189': EST_M + '：グループ Polg',
        'GSE156267': 'estimation_mouse_non_primary（非特異的傷害成分の推定。1 つ抜き）：mdx', 'GSE217928': 'estimation_mouse_non_primary（非特異的傷害成分の推定。1 つ抜き）：除神経', 'GSE330085': 'estimation_mouse_non_primary（非特異的傷害成分の推定。1 つ抜き）：C26 悪液質',
        'GSE198229': 'sensitivity_only_mouse_mito（mtDNA 変異系統のグループとして加えた場合を見る。アダプターを切って再定量。4 系統が対照を共有し、対照と変異系統でシーケンスのバッチが分かれる：pipeline/qc/BATCH_GSE198229.md）',
        'GSE43698': 'heldout_human_mito（ジストロフィー群 14 例は heldout_human_non_primary。内部対比ミト 8 対 ジストロフィー 14 がヒトの特異性の主比較）', 'GSE129811': 'heldout_human_mito（0 か月）', 'GSE18715': 'heldout_human_mito（除いた場合を必ず併記）',
        'GSE115650': 'heldout_human_non_primary', 'GSE201255': 'heldout_human_non_primary', 'GSE184951': 'heldout_human_non_primary（運動前）', 'GSE202745': 'heldout_human_non_primary',
        'GSE6011': 'heldout_human_non_primary（種間射影の陽性対照）', 'GSE38417': 'heldout_human_non_primary（種間射影の陽性対照）', 'GSE109178': 'heldout_human_non_primary（種間射影の陽性対照）',
        'GSE132234': 'validation_positive_control_cell（細胞内在性の陽性対照。筋管への阻害剤処理。対比の定義は prereg）',
        'GSE221210': 'validation_negative_control_exercise（病気ではないミトコンドリア変化の陰性対照。主の対比は steady-state の訓練 5 対 非訓練 5）',
        'GSE47881': 'variance_only', 'GSE9676': 'variance_only', 'GTEx v8 Muscle - Skeletal': 'variance_only', 'GSE291383': 'unused',
        'GSE273187': 'auxiliary', 'GSE273192': 'auxiliary', 'GSE273193': 'auxiliary',
        'GSE1462': 'sensitivity_only', 'GSE42986': 'sensitivity_only',
        'GSE198071': 'unused', 'EGAS00001004647 (Hathazi 2020)': 'descriptive_secondary（プロテオーム PXD020181 だけを記述的な副次解析に使う。RNA-seq は使わない）'}
for d in D: d['role'] = ROLE.get(d['gse'], 'unused（役割の表にない）')
with open('ledger/datasets.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, DC, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(D)

# ---- pairs（機能クラスは 6 分類: 追補で「mtDNA大欠失」を追加）
HUM = [('単一 mtDNA 大欠失（散発性） [GSE1462, GSE43698, GSE129811]', None, 'mtDNA大欠失'),
       ('m.3243A>G (MT-TL1; MELAS/PEO) [GSE1462]', 'MT-TL1', 'mt-tRNA・翻訳'),
       ('TK2 欠損 [GSE43698]', 'TK2', 'ヌクレオチド代謝'),
       ('POLG 変異 [GSE18715]', 'POLG', 'mtDNA維持'),
       ('TWNK 変異 [GSE129811]', 'TWNK', 'mtDNA維持'),
       ('RIRCD m.14674T>C (MT-TE) [EGAS00001004647]', 'MT-TE', 'mt-tRNA・翻訳')]
MOU = [('Cox10 筋特異的 KO [GSE224780]', 'COX10', '複合体組立'),
       ('Chchd10 G58R [GSE273310, GSE273193]', 'CHCHD10', 'タンパク質恒常性'),
       ('Twnk K320E 筋特異的 [GSE199201]', 'TWNK', 'mtDNA維持'),
       ('Twnk Deletor [PRJEB73353, GSE18119]', 'TWNK', 'mtDNA維持'),
       ('Polg D257A mutator [GSE21189]', 'POLG', 'mtDNA維持'),
       ('Polg 誘導型・筋特異的 [CRA022003]', 'POLG', 'mtDNA維持'),
       ('Tk2 KO [GSE38449]', 'TK2', 'ヌクレオチド代謝'),
       ('Pus1 KO [GSE77821, GSE77822]', 'PUS1', 'mt-tRNA・翻訳')]
PC = ['human_group', 'mouse_model', 'same_gene(yes/no)', 'functional_class_human', 'functional_class_mouse', 'same_class(yes/no)']
with open('ledger/pairs.tsv', 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(PC); sg = sc = 0
    for h, hg, hc in HUM:
        for m, mg, mc in MOU:
            a = 'yes' if hg and hg == mg else 'no'; b = 'yes' if hc == mc else 'no'; sg += a == 'yes'; sc += b == 'yes'
            w.writerow([h, m, a, hc, mc, b])
print('datasets:', len(D), '| pairs:', len(HUM) * len(MOU), 'same_gene yes:', sg, 'same_class yes:', sc)
