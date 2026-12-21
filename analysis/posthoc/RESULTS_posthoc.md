# 事後解析の結果（指示書 第 14 版）

2026-12-08。計画は `prereg/POSTHOC_PLAN.md`（タグ `posthoc-plan-v1`、コミット `5ed4795`、実行の前に push 済み）。ここにあるのはすべて**事後解析**（取り置きデータを開け、登録済みの判定を済ませたあとに追加）で、登録済みの判定と凍結した結果は変えていない。判定の基準は足していない。乱数の種、反復数、実行時間は `RUNLOG.tsv`。

## 項目 1：患者の係数が 0.3 以上のときに「意味のある大きさの効果なし」と読む割合

**方法の要点**
- 3 つのシミュレーションは条件ごとの要約しか残っていなかったので、同じ設定ファイル・同じ種・同じ `one_rep` で再実行し、反復ごとの点推定・真値・採用した区間を書き出した（`01_rerun_sim.py`。`sim/` のコードは読み込むだけで書き換えていない）。
- 再現の確認：反復を元の `aggregate` に通し、既存の TSV の全列（`sec` = 実行時間の平均だけ除く）と小数 4 桁で比べた。

| シミュレーション | 種 | 条件 × 反復 | 比べたセル | 合わないセル | 実行時間 |
|---|---|---|---|---|---|
| 実測値に近い 40 条件（`loo_v10`） | 20261264 | 40 × 300 | 28,360 | 0 | 1,082 秒（14 並列） |
| 確認の 500 条件（`loo_final_v7`） | 20261222 | 500 × 300 | 352,000 | 0 | 13,675 秒（14 並列） |
| 1 成分の設計の 500 条件（`one_v9`） | 20261252 | 500 × 300 | 147,500 | 0 | 8,828 秒（14 並列） |

**主な数字**（真値 ≥ 0.3 の反復のうちの割合。「条件ごと」は真値 ≥ 0.3 の反復が 30 以上ある条件での値）

| シミュレーション | 量 | 真値 ≥ 0.3 の反復 | 上限 < 0.3（回数、割合） | 条件ごとの最大 | 条件ごとの中央値 | 上限 < 0 |
|---|---|---|---|---|---|---|
| 40 条件 | 患者での保存（3 コホート） | 3,567 | 0（0.0000） | 0.000（19 条件） | 0 | 0 |
| 40 条件 | 同、GSE18715 なし | 4,226 | 1（0.0002） | 0.022（1/45、25 条件） | 0 | 0 |
| 40 条件 | 筋症 vs ジストロフィー | 2,139 | 2（0.0009） | 0.006（1/173、16 条件） | 0 | 0 |
| 確認の 500 条件 | 患者での保存（3 コホート） | 43,905 | 11（0.0003） | 0.011（1/92、234 条件） | 0 | 0 |
| 確認の 500 条件 | 同、GSE18715 なし | 52,362 | 19（0.0004） | 0.018（1/56、257 条件） | 0 | 0 |
| 確認の 500 条件 | 筋症 vs ジストロフィー | 26,423 | 11（0.0004） | 0.030（2/67、172 条件） | 0 | 0 |
| 1 成分の 500 条件 | 患者での保存（3 コホート） | 78,088 | 14（0.0002） | 0.033（1/30、331 条件） | 0 | 0 |
| 1 成分の 500 条件 | 同、GSE18715 なし | 86,485 | 9（0.0001） | 0.023（1/43、357 条件） | 0 | 0 |
| 1 成分の 500 条件 | 筋症 vs ジストロフィー | 13,727 | 5（0.0004） | 0.025（1/40、86 条件） | 0 | 0 |

「条件ごとの最大」のかっこ内は、その条件での回数／真値 ≥ 0.3 の反復の数と、反復が 30 以上あった条件の数。

最大になった条件のパラメータ（上限 < 0.3）

| シミュレーション | 量 | 条件 | a_sd | specific | rho | conserved | pi_h |
|---|---|---|---|---|---|---|---|
| 40 条件 | GSE18715 なし | 6 | 0.590 | 1.358 | 0.732 | 0.856 | 0.268 |
| 40 条件 | 筋症 vs ジストロフィー | 24 | 0.399 | 1.419 | 0.672 | 0.812 | 0.578 |
| 確認の 500 条件 | 3 コホート | 418 | 0.217 | 1.582 | 0.690 | 0.682 | 0.521 |
| 確認の 500 条件 | GSE18715 なし | 40 | 0.519 | 1.251 | 0.026 | 0.845 | 0.275 |
| 確認の 500 条件 | 筋症 vs ジストロフィー | 428 | 0.207 | 1.441 | 0.632 | 0.871 | 0.486 |
| 1 成分の 500 条件 | 3 コホート／GSE18715 なし | 454 | 0.438 | 1.576 | 0.139 | 0.653 | 0.168 |
| 1 成分の 500 条件 | 筋症 vs ジストロフィー | 181 | 0.491 | 1.244 | 0.004 | 0.661 | 0.347 |

40 条件の「3 コホート」は全条件で 0 なので、最大の条件はない。

- **実測値に近い 40 条件で、真値 ≥ 0.3 のときに上限 < 0.3 と読む割合は 0〜0.0009、条件ごとの最大でも 0.022 で、0.10 を超えない。** 報告の先頭に書く条件（0.10 超）には当たらない。広い範囲の 500 条件、1 成分の 500 条件でも、まとめた割合は 0.0001〜0.0004、条件ごとの最大は 0.033。
- 条件ごとの最大はどれも、真値 ≥ 0.3 の反復が 30〜173 しかない条件での 1〜2 回で、特定のパラメータの領域に集まってはいない（specific が 1.2〜1.6 と大きい条件が多い）。条件ごとの中央値はすべて 0。
- **上限 < 0（実データの患者の結果と同じ読み）は、真値 ≥ 0.3 の反復では 3 つのシミュレーションのどれでも 0 回。** 真値 0.10 以上のどの区切りでも 0 回だった。
- 真値の区切りごとの読み（`01_false_nonconservation.tsv` の `level = bin`、図 S8）：真値 0.10–0.15 では「効果なし」と読む割合が 0.02（3 コホート）、0.05〜0.06（GSE18715 なし）、0.08（筋症 vs ジストロフィー）、0.15–0.20 では 0.004〜0.03、0.20 以上では 0.006 以下（2 成分の 2 本）。1 成分の設計では 0.10–0.15 でも 0.001〜0.02。真値 0.30 未満の区切りでは、多くの反復が「支持。ただし効果は小さい」（下限 > 0 かつ上限 < 0.3）になる（0.10–0.25 で 0.60〜0.999、0.25–0.30 で 0.13〜0.41）。
- 再標本化で係数が出なかった割合は、3 つのシミュレーションとも反復の平均で 0.0000。5% を超えた行（反復 × 量）は 40 条件で 36,000 行中 1、確認の 500 条件で 450,000 行中 7、1 成分で 0 で、止める条件には当たらない。上限が無限大になった反復は 40 条件で 2、確認の 500 条件で 13、1 成分で 0（規則どおり「上限 < 0.3」にはならない）。
- 読むときの限定：これはシミュレーションの生成モデルの中での割合で、生成モデルにない食い違い（たとえば種間で向きが逆になる遺伝子の集まり）があるときの割合ではない。

**計画から外れた点**：なし。

**原稿に入れる場合の文の案**

> *Post hoc.* Because the patient result is read as "no effect of meaningful size", we asked how often this reading arises when the true coefficient is 0.3 or larger. Re-running the three simulations with their original settings and seeds (all cells of the existing summaries were reproduced), the upper limit of the adopted interval fell below 0.3 in 0–0.09% of such replicates in the 40 conditions near the measured values (at most 2.2% in any condition with 30 or more such replicates), and in 0.01–0.04% in the two sets of 500 conditions (at most 3.3% in any condition). In no replicate with a true coefficient of 0.10 or larger was the upper limit below 0, the reading obtained in the patient cohorts.
> These fractions hold within the generating model of the simulations; they do not cover forms of disagreement between species that the model does not contain.

**ファイル**：`01_false_nonconservation.tsv`（条件ごとの値と、真値の区切りごとの読みの割合）、`01_summary.tsv`（上の表）、`01_replicates_*.tsv.gz`（反復ごとの値）、`01_reproduction_*.tsv`（合わなかったセル。空）、図 `figures/out/FigureS8_readings_by_truth`。

## 項目 2・3：回帰に頼らない直接比較と、モデルごと × コホートごとの表

**方法の要点**
- 13 行 × 11 列。各組で、解析の 10,230 遺伝子のうちその列のデータで測られたもの（7,313〜10,228）について、Pearson、Spearman、cosine、精度で重みづけた Pearson、n̂ を除いた偏相関を計算した。範囲は全遺伝子、|c̃| の上位 500、上位 100、中核（Quirós、列ごとに 31〜36 遺伝子）。
- 区間は主解析の再標本化（保存してある 1,000 回）の 2.5・97.5 パーセンタイル。判定はしていない。
- 「4 グループの平均」の行は、統計量をグループ内で平均してから 4 グループで平均した値と定義した（ĉ の行は成分そのものとの統計量）。指示書の「4 グループの平均、ĉ」をこう読んだ。

**主な数字**（Pearson）

| 行 | 範囲 | GSE43698 | GSE129811 | GSE18715 | 筋管 | 運動 |
|---|---|---|---|---|---|---|
| ĉ | 全遺伝子 | 0.06 [−0.06, 0.14] | 0.04 [−0.08, 0.12] | −0.04 [−0.13, 0.04] | 0.20 [0.13, 0.20] | 0.09 [−0.03, 0.15] |
| ĉ | 上位 500 | 0.22 [0.03, 0.33] | 0.19 [0.07, 0.24] | 0.01 [−0.09, 0.09] | 0.39 [0.32, 0.41] | 0.17 [0.04, 0.24] |
| ĉ | 上位 100 | 0.41 [0.20, 0.50] | 0.28 [0.12, 0.35] | 0.07 [−0.09, 0.18] | 0.51 [0.45, 0.54] | 0.19 [−0.01, 0.29] |
| ĉ | 中核 | 0.58 [0.38, 0.66] | 0.73 [0.55, 0.77] | 0.60 [0.33, 0.64] | 0.50 [0.42, 0.57] | 0.09 [−0.07, 0.25] |
| ĉ（n̂ を除いた偏相関） | 全遺伝子 | 0.05 [−0.07, 0.14] | −0.04 [−0.13, 0.08] | −0.10 [−0.16, 0.01] | 0.21 [0.14, 0.21] | 0.18 [0.06, 0.20] |

基準値（Pearson）：

| 基準 | 全遺伝子 | 上位 500 | 上位 100 | 中核 |
|---|---|---|---|---|
| マウスどうし（各グループ 対 そのグループを抜いた ĉ。4 グループの範囲） | 0.36〜0.51 | 0.55〜0.67 | 0.71〜0.76 | 0.87〜0.90 |
| ヒトどうし（患者 3 コホートの 3 つの対の範囲） | 0.14〜0.26 | 0.20〜0.35 | 0.31〜0.45 | 0.50〜0.66 |
| 陽性対照（n̂ 対 DMD 3 コホートの範囲） | 0.21〜0.28 | 0.36〜0.39 | 0.35〜0.42 | −0.07〜0.15 |

- **全遺伝子では、ĉ と患者 3 コホートの相関はほぼ 0**（−0.04〜0.06。3 つとも区間が 0 を含む）。ヒトどうしの 0.14〜0.26、マウスどうしの 0.36〜0.51 より小さい。n̂ を除いても変わらない。Spearman、cosine、重みつきでも同じ（全部 `02_direct_similarity.tsv`）。回帰を使わなくても、主結論（全体としては保存されていない）と同じ向きになる。
- **中核の 36 遺伝子では、ĉ と患者の相関は 0.58〜0.73**で、ヒトどうしの中核での相関（0.50〜0.66）と同じ大きさ。上位 100、上位 500 と範囲を広げるほど小さくなる。
- **モデルごと**（中核、患者 3 コホート）：Chchd10 0.57〜0.74、Cox10 0.51〜0.61、Twinkle K320E 0.44〜0.67、Polg 筋特異 0.55〜0.63 は区間が 0 を含まない。アレイの 2 件は低い（Deletor 0.27〜0.43 で区間が 0 を含む、D257A 0.31〜0.40）。全遺伝子では、6 モデルのどれも患者 3 コホートのどれとも −0.09〜0.10。
- **傷害の側**：全遺伝子で患者 3 コホートに最も近いマウスのモデルは mdx（0.09、0.30、0.17）で、ĉ ではない。n̂ と DMD 3 コホートは 0.21〜0.28（陽性対照）。
- **対照**：筋管は全遺伝子 0.20、中核 0.50。運動は全遺伝子 0.09（偏相関 0.18、重みつき 0.15）、中核 0.09。回帰の係数では不成立だった陰性対照は、生の相関では弱い正にとどまる。
- 注意：区間は再標本化のパーセンタイルで、相関は再標本化で 0 の側に寄るので、点推定が区間の上端に近い（または上端にある）組がある（例：筋管の 0.20 [0.13, 0.20]）。区間は「0 を含むか」を見るためのもので、点推定を中心とした区間ではない。

**計画から外れた点**：なし。

**原稿に入れる場合の文の案**

> Because the two regression coefficients are not separately identified, we also compared effects directly, without regression (post hoc). Over all analysis genes, the Pearson correlation between the common component and the effect in each patient cohort was near zero (−0.04 to 0.06; all three resampling intervals included zero), smaller than the correlations between patient cohorts (0.14 to 0.26) and between each mouse group and the component built without it (0.36 to 0.51). Within the 36 genes of the stress-response core the correlation was 0.58 to 0.73, as large as between patient cohorts for the same genes (0.50 to 0.66), and this held for each of the four RNA-seq models taken alone (0.44 to 0.74).

**ファイル**：`02_direct_similarity.tsv`（長い形。2,592 行）、図 `figures/out/FigureS9_direct_similarity`（Pearson。全遺伝子と中核）。

## 項目 4：ストレス応答の遺伝子とそれ以外の差

**方法の要点**
- 傾きは探索的解析 E1 の式。式の 1 行を写し、患者 3 コホートの中核と「それ以外」の傾きが E1 の値と一致することを確かめた（一致）。
- 差 = セットの傾き − それ以外（6 つのセットのどれにも入らない 9,599 遺伝子）の傾き。区間は再標本化 1,000 回。
- 並べ替え：c̃ の 10 分位と平均発現の 10 分位をそろえて「それ以外」から同数を 10,000 回選んだ（種 20261208）。升目が足りずに c̃ の分位だけでそろえた遺伝子は、どの組でも 0。

**主な数字**

| 対象 | セット（遺伝子数） | セットの傾き | それ以外の傾き | 差 [区間] | 並べ替え：実際の値以上の割合 |
|---|---|---|---|---|---|
| 患者 3 コホートの平均 | 中核（35） | 0.32 | −0.14 | 0.46 [0.29, 0.59] | 0.000（10,000 回中 0） |
| 患者 3 コホートの平均 | ATF4 の標的（21） | 0.09 | −0.14 | 0.23 [0.08, 0.34] | 0.065 |
| 患者 3 コホートの平均 | DELE1 依存・共通（50） | 0.15 | −0.14 | 0.30 [0.14, 0.41] | 0.000 |
| GSE43698 | 中核（36） | 0.30 | −0.03 | 0.32 [0.13, 0.51] || 0.0001 |
| GSE129811 | 中核（33） | 0.50 | −0.17 | 0.67 [0.31, 1.00] | 0.000 |
| GSE18715 | 中核（36） | 0.16 | −0.24 | 0.40 [0.18, 0.55] | 0.015 |
| マウスの 1 つ抜き：Chchd10／Cox10／Twinkle／Polg | 中核（36） | 2.62／1.40／0.30／0.28 | 0.44／0.53／0.10／0.06 | 2.18／0.87／0.20／0.22（区間はどれも 0 より上） | 0.000／0.019／0.001／0.000 |
| 筋管（3 阻害剤の統合） | 中核（34） | 0.46 | 0.20 | 0.26 [0.24, 0.38] | 0.177 |
| DMD 3 コホートの平均 | 中核（34） | 0.03 | −0.29 | 0.32 [0.17, 0.38] | 0.162 |

- **患者では、中核の傾きは正（平均 0.32）で、それ以外は負（−0.14）。差は 0.46 [0.29, 0.59]**。c̃ と発現量をそろえて選んだ 36 遺伝子でこの傾きに達した組は 10,000 回中 0。3 コホートのどれでも差の区間は 0 より上。
- ATF4 の標的は GSE43698 では差が出ない（傾き −0.23、差 −0.21 [−0.44, 0.03]）。GSE129811 と GSE18715 では出る。DELE1 依存遺伝子は、GSE129811 と GSE18715 では差の区間が 0 より上、GSE43698 では 0 を含む（0.08 [−0.09, 0.24]）。平均では 0.30 [0.14, 0.41]。
- **差だけでは読めない**：DMD でも差は 0.32 [0.17, 0.38] になる。ただし DMD では中核の傾きがほぼ 0（0.03）で、差は「それ以外」が負（−0.29）であることから来ており、並べ替えでは 0.162（そろえた遺伝子と変わらない）。筋管は逆に、中核もそれ以外も正で、並べ替えでは 0.177（中核だけが特に応答しているのではなく、負荷量の大きい遺伝子が全体に応答している）。患者だけが「中核の傾きが正」かつ「そろえた遺伝子より大きい」。
- 注：セットの遺伝子数は、対象ごとに測られた数。平均の行は 3 コホートの平均（端数切り捨て）。

**計画から外れた点**：なし。

**原稿に入れる場合の文の案**

> The contrast between the stress-response core and the remaining genes was tested directly (post hoc). In the three patient cohorts the slope of the patient effect on the mouse loading was 0.32 within the core and −0.14 in the 9,599 genes outside all gene sets (difference 0.46, 95% resampling interval 0.29 to 0.59), and none of 10,000 sets of genes matched for loading and expression level reached the slope of the core. In Duchenne muscular dystrophy the same difference (0.32) arose from a negative slope outside the core while the slope within the core was near zero (0.03), and matched gene sets did not differ from the core (fraction at or above, 0.16).

**ファイル**：`04_core_vs_rest.tsv`。

## 項目 5：遺伝子の採否の感度分析

**方法の要点**
- (a) マウスの RNA-seq 7 件の効果を `min.count = 5` で作り直した（`05a_effects_mincount.R`。`04_effects.R` の関数をそのまま読み込み、`filterByExpr` の引数だけを差し替えた）。同じ経路で `min.count = 10` にすると、凍結した 7 件の `fit.tsv` と遺伝子・効果・分散が完全に一致することを先に確かめた（`05a_check_mincount10.tsv`）。
- (b) 「ミトの 4 グループ中 3 つ以上、傷害の 3 モデル中 2 つ以上」。(c) 両方。
- 係数・区間・読みは主解析の関数（`P4.predictions`）。この項目のコードを主解析の効果と集合で動かすと、凍結した `predictions.tsv` と一致した（最大の差 2 × 10⁻¹⁶、読みも同じ）。

**主な数字**（2 成分。[ ] は区間）

| 版 | 遺伝子 | 指標 11 のうち | 患者での保存 | 同、GSE18715 なし | 筋症 vs ジストロフィー | DMD（n̂） | 筋管 | 運動 |
|---|---|---|---|---|---|---|---|---|
| 主解析 | 10,230 | 9 | −0.25 [−0.44, −0.04] 効果なし | −0.15 [−0.37, 0.10] | 0.35 [0.12, 0.58] 支持 | 0.61 [0.37, 0.86] 成立 | 0.58 [0.35, 0.84] 成立 | 0.49 [0.22, 0.76] 不成立 |
| (a) min.count 5 | 11,115 | 9 | −0.25 [−0.43, −0.06] 効果なし | −0.16 [−0.37, 0.05] | 0.27 [0.08, 0.45] 支持 | 0.55 [0.43, 0.66] 成立 | 0.58 [0.36, 0.86] 成立 | 0.48 [0.21, 0.78] 不成立 |
| (b) 規則を緩める | 14,038 | 9 | −0.21 [−0.37, −0.04] 効果なし | −0.15 [−0.34, 0.05] | 0.21 [0.11, 0.32] 支持 | 0.36 [0.31, 0.41] 成立 | 0.54 [0.36, 0.73] 成立 | 0.45 [0.22, 0.67] 不成立 |
| (c) 両方 | 15,196 | 9 | −0.21 [−0.35, −0.05] 効果なし | −0.15 [−0.32, 0.03] | 0.18 [0.09, 0.26] 支持（効果は小さい） | 0.32 [0.27, 0.36] 成立 | 0.55 [0.35, 0.76] 成立 | 0.45 [0.21, 0.71] 不成立 |
| 登録済みの感度分析 16（凍結） | 7,435 | — | −0.28 [−0.50, −0.05] 効果なし | −0.15 [−0.40, 0.11] | 0.40 [0.14, 0.72] 支持 | 0.64 [0.52, 0.76] 成立 | 0.60 [0.36, 0.92] 成立 | 0.52 [0.23, 0.83] 不成立 |

- **5 つの予測の読みは、3 通りのどれでも変わらない**。1 成分の設計でも同じ（`05_filter_sensitivity.tsv`）。
- 動いた値：筋症 vs ジストロフィーの係数は遺伝子を増やすほど小さくなる（0.35 → 0.27 → 0.21 → 0.18）。下限は 0 より上のままだが、(c) では上限が 0.26 で「支持。ただし効果は小さい」になる。DMD の n̂ の係数も小さくなる（0.61 → 0.32）。
- **GDF15 と FGF21 は、3 通りのどれでも解析の集合に入らない**（指標 11 のうち入るのは 9 のまま）。どちらも、傷害の 3 モデルのうち mdx（組み直し）と C26 の 2 つで、`min.count = 5` でも基準を通らない（発現がほとんどない）。FGF21 は Cox10 でも通らない。ミトの側は 3 つ以上で通るので、外れる原因は傷害のモデルの側にある。つまりこの感度分析は「集合を 885〜4,966 遺伝子広げても結論が変わらない」ことは示すが、「GDF15・FGF21 を入れたらどうなるか」には答えていない。答えるには、傷害の側の条件をさらに緩める（3 モデル中 1 つ）か、n̂ を使わない 1 成分の設計で遺伝子を選ぶ必要があり、計画にないので実行していない。
- 再標本化で係数が出なかった割合：新しい 3 通りでは最大 0.011（(a) の DMD）。主解析を再現した行の DMD は 0.061 で 5% を超えるが、これは凍結した主解析の値そのもの（予測 5 は解析的な区間で判定しており、この割合は n̂ の係数の再標本化のもの）で、この項目で新しく生じたものではない。止める条件には当たらないと判断したが、ここに明記する。

**計画から外れた点**：なし。

**原稿に入れる場合の文の案**

> The gene set was defined by expression in all nine mouse datasets, which excludes genes that are nearly silent in control muscle. Lowering the count threshold, requiring presence in only three of four mitochondrial groups and two of three injury models, or both, enlarged the set from 10,230 to between 11,115 and 15,196 genes and changed none of the five readings (post hoc; Supplementary Table S11). *GDF15* and *FGF21* remained outside the set under all three variants because they are not expressed in two of the three injury models; their induction in patients is therefore reported gene by gene (Fig. 5a) and does not enter any coefficient.

**ファイル**：`05_filter_sensitivity.tsv`、`05_indicator_gene_status.tsv`、`05a_check_mincount10.tsv`。作り直した効果は `05_effects_mc5/`（`fit.tsv` と `X.tsv` だけ git に入れる）。

## 項目 6：公開データのラベルの再検証

### GSE156267（mdx）

- **Dmd と mdx で上がる遺伝子**（log2(TPM + 1) の群間差）：

| 遺伝子 | 直したラベル（mdx 7 対 野生型 8） | 登録のラベル（8 対 8） |
|---|---|---|
| Dmd | −1.40（t = −9.4） | 0.04（t = 0.1） |
| Myh3 | 3.96（t = 7.7） | −0.19（t = −0.2） |
| Myh8 | 4.41（t = 8.1） | −0.93（t = −0.8） |
| Spp1 | 3.03（t = 5.2） | 0.29（t = 0.3） |
| Postn | 3.24（t = 10.2） | −0.30（t = −0.3） |
| Lgals3 | 2.89（t = 4.6） | 0.57（t = 0.6） |
| Cd68 | 1.48（t = 6.7） | 0.14（t = 0.3） |

  7 遺伝子とも、直したラベルでは期待どおりの向きで大きく分かれ、登録のラベルでは差がない。変異部位のリードとは独立の証拠になる。
- **主成分**（12,643 遺伝子。第 1 主成分 30%、第 2 主成分 15%）：リードの遺伝子型で色を付けると、野生型 8 本と mdx 7 本は平面の上で分かれる（1 本の軸だけでは分かれない）。登録の遺伝子型で色を付けると混ざる。
- **ずれ方に規則がある**：GEO の登録は「C1、M1、D1、DM1、C2、…」の順（反復ごと）。リードの遺伝子型は、**ファイルがライブラリ番号の順（GRL16017〜16032 ＝ C1〜C4、D1〜D4、M1〜M4、DM1〜DM4）に並んでいたと仮定した場合の遺伝子型と、リードのある 15 本すべてで一致する**。部位にリードがなかった 16 本目は、この仮定では DM4（mdx）で、発現も mdx 型（Dmd 10.3 TPM、Myh3 12.5 TPM）。登録のとき、試料の一覧（反復ごとの順）とファイル（ライブラリ番号の順）が別の順で対応づけられた可能性が高い。ただし miR-133b の遺伝子型は確かめておらず、この仮定は検証していない（`06_GSE156267_samples.tsv`）。
- **登録の取り直し**（2026-12-08 10:42 JST）：GEO の SOFT のシリーズと 16 試料の部分は、保存してあるもの（2026-12-02 取得）と同一（違いはプラットフォーム GPL19057 の欄に他の研究の試料が増えた分だけ）。SRA のラン情報は主要な列（ラン、実験、BioSample、試料名、リード数、ハッシュ）が同一。BioSample 16 件の題名は GEO の題名と一致。**登録は直されていない。**

### GSE43698（性別）

- **プローブ**（Agilent GPL13607。遺伝子ごとに平均が最大のプローブを使う決まり）：XIST A_33_P3341686、RPS4Y1 A_23_P259314、DDX3Y A_24_P130936、KDM5D A_23_P137238、UTY A_23_P160004、EIF1AY A_23_P148629。使ったプローブの値は、品質確認の表（`sex_genes.tsv`）の値と一致。候補は遺伝子ごとに 1〜2 本（`06_GSE43698_sex_probes.tsv`）。
- **5 例の値**（log2）：登録が男性で発現が女性型の 4 例（GSM1068575、GSM1068588、GSM1068590、GSM1068593）は XIST 11.6〜14.0（登録も発現も女性の中央値 13.0、男性 6.1）、RPS4Y1 5.9〜7.5（男性の中央値 11.9）。登録が女性で発現が男性型の 1 例（GSM1068573）は XIST 6.2、RPS4Y1 11.9。6 遺伝子が同じ向きにそろっており、1 本のプローブの異常ではない。
- **GEO の取り直し**：保存してあるものとバイト単位で同一。5 例の最終更新は 2015-01-20。**登録は直されていない。**
- **原著との照合**：GEO の description に原著の患者番号がある（5 例は CMD3、DMD1、P1、P3、P8）。Kalko 2014 の表 1（患者の臨床の要約）には**性別の列がなく**、本文にも性別の記載がない。照合できたのは年齢だけで、P1（発症 2 歳・生検 2 歳、GEO 2 歳）、P3（2 歳・2 歳、GEO 2 歳）、P8（発症 15 歳・生検 31 歳、GEO 15 歳）は表 1 と合う（GEO の年齢は発症時）。P1 と P3 は表 1 が先行の症例報告（Galbiati 2006、Spinazzola 2009）を引いており、そこに性別があるかもしれないが、確認していない。

**計画から外れた点**：なし。ラベルの扱いは変えていない。

**原稿に入れる場合の文の案**

> The regrouping of GSE156267 is supported by evidence independent of the reads at the mutation site: with the genotype from reads, *Dmd* was lower in mdx (log2 difference −1.40) and six genes known to rise in mdx muscle were higher (1.5 to 4.4), whereas with the registered genotype none of the seven differed (−0.9 to 0.6). The genotype from reads agreed in all 15 samples with the genotype expected if the sequence files had been deposited in the order of their library numbers rather than in the order of the sample records. The GEO, SRA and BioSample records were unchanged on 8 December 2026.

**ファイル**：`06_GSE156267_marker_genes.tsv`、`06_GSE156267_samples.tsv`、`06_GSE156267_pca.tsv`、`06_GSE156267_biosample.tsv`、`06_GSE43698_sex_probes.tsv`、`06_GSE43698_geo_records.tsv`、`06_refetch_check.json`、取り直した登録 `06_refetch/`、図 `figures/out/FigureS10_GSE156267_labels`。`06_label_checks.md` はこの節と同じ内容。

## 項目 7：確認（解析ではない）

1. **予測の番号 4**：原稿の記述は記録と合う。第 0.5 版の 9 節では予測 4 は「モジュール構成」（濃縮の指標と合格の線が未決）。`prereg/CHANGELOG.md` の「第 0.5 版 → 第 0.6 版（2026-12-03）」に「予測 4｜副次解析へ（番号は欠番）｜PI の決定」とあり、第 0.6 版以降は副次解析に「モジュール構成（旧 予測 4）」として載る。第 1.0 版のコミット（`05d94b3`、2026-12-04 08:36）より前。補足 2 点：(i) 第 0.5・0.6 版のファイルは第 1.0 版と同じ最初のコミットに入っており、git の上では「第 1.0 版より前」を時刻で示せない（変更履歴の記載が根拠）。(ii) 第 0.4 版には別の内容の「旧予測 4（非特異的傷害成分に差がない）」があり、番号 4 は第 0.5 版で付け直されている。
2. **Chchd10 × Dele1 の交互作用**：符号は「Dele1 欠損での G58R の効果 − Dele1 ありでの G58R の効果」でよい（`analysis/04_effects.R` の計画行列は切片・mut・ko・性別・mut × ko で、対比は mut × ko の係数）。DELE1 に依存する応答なら負になる。区間の作り方は主解析と同じ（`lib_p4.fit_target` と `pooled`：個体の再標本化の区間と解析的な区間を合わせたもの）。値は全グループの ĉ で −0.83 [−1.39, −0.15]、Chchd10 を抜いた ĉ で −0.21 [−0.75, 0.45]。
3. **階層ベイズのマウスの 1 つ抜き**（`analysis/results/bayes_mouse_loo.tsv`）：**mdx のラベルを直す前の結果**（コミット `3b2e5d4`、第 1.1 版。`analysis/07_bayes.py` は登録どおりの `GSE156267` を使う）。**直したあとの 1 つ抜きの結果はない。**直したあとの階層ベイズは、ヒトの予測 2・3 に対するもの（`analysis/p4/real/results/bayes.tsv`）だけ。原稿でマウスの 1 つ抜きのベイズの値を引くなら、「ラベルを直す前」と書く必要がある。
4. **タンパク質の比較の 1,419**：「PXD020181 で測られ、遺伝子記号が 1 つに決まり、解析の 10,230 に入るもの」でよい（`02_phase4.py`：`U.intersection(prot.index)`）。元の表は記号の付いたタンパク質が 1,840。

## 項目 8：GSE156267 の miR-133b の遺伝子型（指示書 第 14 版 追加）

計画は `prereg/POSTHOC_PLAN.md` の「追加（第 1.1 版）」（タグ `posthoc-plan-v1.1`、コミット `f4be6b7`、実行の前に push 済み）。

**先に：止める条件に当たった点と、読みが変わった予測**

- 感度分析 (b)（miR-133b が野生型と割り当てられた 8 本だけ）の**予測 5 で、再標本化で係数が出ない割合が 0.351 になり、止める条件（5% 超）に当たった。** 読みも主解析の「成立」（0.61 [0.37, 0.86]）から「不成立」（1.15 [−4.26, 6.56]）に変わった。8-3 はここで止め、方法は変えていない（下の数字は、計画どおりに 1 回実行した結果そのまま）。
- 原因は 3 つの DMD のコホートのうち GSE38417 の 1 つ。このコホートは主解析でも n̂ の係数の SE が 0.36、失敗の割合が 0.061 で、行列式が 0 に近い。(b) では SE が 8.3 になり、3 コホートの平均の区間を壊した。ほかの 2 コホートの係数は (b) でも主解析とほぼ同じ（GSE6011 0.26 → 0.26、GSE109178 1.20 → 1.09）。`08_prediction5_by_cohort.tsv`（原因を見るための表で、計画の出力には入っていない）。
- 予測 2、3、6、7（2 成分と 1 成分）、マウスの 1 つ抜きの 4 つの係数は、3 通りとも主解析と同じ読み。(a) と (c) では予測 5 も「成立」のまま。

### 8-1. 遺伝子型の割り当て

- **記号の対応**（GEO の試料の題名）：C = Control、D = mdx、M = miR-133b-/-、DM = mdx/miR-133b-/-（例：`Control [GRL16017-C1]`、`mdx [GRL16021-D1]`、`miR-133b-/- [GRL16025-M1]`、`mdx/miR-133b-/- [GRL16029-DM1]`）。原著（Taetzsch ら 2021、J Physiol、PMID 32991751）の本文にはライブラリ名も、RNA-seq の群ごとの本数も、RNA-seq に使った個体の性別も書かれていない（本数は GEO の「各 4」だけ）。記号の対応を原著で確かめることはできなかった。
- **仮定の根拠が 1 つ増えた**：GEO の試料の `description` の欄は、GSM の順に `GRL16017-C1_S1`、`GRL16018-C2_S2`、…、`GRL16032-DM4_S16` と**ライブラリ番号の順**に並ぶ。題名の欄（C1、M1、D1、DM1、C2、…）とは 16 本中 15 本で食い違う。項目 6 の「ファイルがライブラリ番号の順」という仮定は、この `description` の欄と 16 本とも一致する。どちらの欄がファイルに対応するかを登録者に確かめてはいない。
- **内訳**（主解析の 15 本と、16 本目）

| リードによる Dmd | miR-133b 野生型（割り当て） | miR-133b 欠損（割り当て） |
|---|---|---|
| mdx（7） | 4（D1〜D4） | 3（DM1〜DM3） |
| 野生型（8） | 4（C1〜C4） | 4（M1〜M4） |
| 部位にリードなし（16 本目、主解析から除外） | 0 | 1（DM4） |

  主解析の対比は、mdx 側の 7 本中 3 本、野生型側の 8 本中 4 本が miR-133b 欠損（割り当て）で、ほぼ釣り合っている。

### 8-2. miR-133b の遺伝子型の独立な確認

- **欠失した領域**：原著は欠損マウスの出典として Heyer ら 2012（J Neurosci 32:10887、PMID 22875923）を引く。Heyer らの方法に、loxP で挟んだ miR-133b のステムループの配列（251 塩基）が載っており、Cre で切り出して欠損にしている（neo は FLP で除去。MGI:5433550 の記載も「ステムループの全体を除いた」）。この 251 塩基は GRCm39 に 1 か所だけ完全に一致する：**chr1:20752935–20753185（＋鎖）**。注釈の前駆体（Mir133b、20752993–20753111）を含み、Lincmd1 のエクソン（20752937–20753182）とほぼ重なる。原著にも Heyer らにも座標の記載はなく、座標は載っている配列を参照に置いて得た。
- **リード**：16 本の .sra を取り直し（md5 は 16 本とも記録と一致）、領域 ± 60 塩基で数えた。

| ファイル（仮定のライブラリ） | Dmd（リード） | miR-133b（割り当て） | 欠失領域のリード | 両脇だけのリード | Lincmd1（TPM） |
|---|---|---|---|---|---|
| C1 | 野生型 | 野生型 | 0 | 0 | 0.31 |
| C2 | 野生型 | 野生型 | 4 | 2 | 1.29 |
| C3 | 野生型 | 野生型 | 7 | 1 | 1.85 |
| C4 | 野生型 | 野生型 | 0 | 11 | 0.58 |
| D1 | mdx | 野生型 | 17 | 15 | 6.05 |
| D2 | mdx | 野生型 | 16 | 9 | 9.68 |
| D3 | mdx | 野生型 | 10 | 15 | 9.34 |
| D4 | mdx | 野生型 | 19 | 10 | 4.71 |
| M1 | 野生型 | 欠損 | 0 | 0 | 0.29 |
| M2 | 野生型 | 欠損 | 0 | 0 | 0.61 |
| M3 | 野生型 | 欠損 | 0 | 0 | 0.16 |
| M4 | 野生型 | 欠損 | 0 | 1 | 0.17 |
| DM1 | mdx | 欠損 | 0 | 24 | 6.78 |
| DM2 | mdx | 欠損 | 0 | 1 | 3.42 |
| DM3 | mdx | 欠損 | 0 | 7 | 5.79 |
| DM4 | （リードなし） | 欠損 | 0 | 0 | 8.37 |

- **判定（固定した決まり）：「この方法では確かめられない」。** 野生型と割り当てた 8 本の最小値が 0 本（C1、C4）で、3 本に届かない。宿主の転写産物（Lincmd1）は Dmd が野生型の筋ではほとんど出ておらず（0.2〜1.9 TPM）、欠失領域のリードが少なすぎる。合った本数・合わなかった本数は、決まりのうえでは出せない。
- **記述として**（判定ではない）：欠損と割り当てた 8 本は、欠失領域のリードが 8 本とも 0。野生型と割り当てた 8 本は 0〜19 で、Lincmd1 が上がる mdx の 4 本（D1〜D4）は 10〜19 本。同じ mdx で Lincmd1 の量が近い DM1〜DM3 は、両脇のリードが 1〜24 本あるのに欠失領域は 0 本。mdx の 7 本に限れば、割り当てと向きは合っている。Dmd が野生型の 8 本（C と M）は、この方法では区別できない。
- ラベルは直していない。

### 8-3. 感度分析（仮定による割り当て）

8-2 で確かめられなかったので、**仮定による割り当て**として実行した。主解析の再現：R の経路は凍結した `fit.tsv` と同じ 15,069 遺伝子で効果の差 0。Python の経路は `predictions.tsv` との差 2e-16、`prediction1_posthoc.tsv` との差 6e-17、読みは全部同じ。再標本化 1,000 回、種 `[20261240, crc32(タグ)]`、実行 14 秒。

| | 主解析 | (a) 共変量 | (b) miR-133b 野生型だけ（4 対 4） | (c) 欠損だけ（3 対 4） |
|---|---|---|---|---|
| mdx の効果と主解析の相関（遺伝子数） | 1 | 0.976（15,069） | 0.863（14,899） | 0.855（14,850） |
| 解析の遺伝子 | 10,230 | 10,230 | 10,233 | 10,226 |
| n̂ の信頼性 | 0.566 | 0.570 | 0.561 | 0.492 |
| ĉ と n̂ の相関 | 0.453 | 0.452 | 0.462 | 0.418 |
| γ̂ | 0.517 | 0.515 | 0.526 | 0.522 |
| 1 つ抜き：Chchd10 | 1.41 [0.59, 2.07] | 1.41 [0.58, 1.99] | 1.38 [0.56, 1.91] | 1.44 [0.61, 2.08] |
| 1 つ抜き：Cox10 | 1.25 [0.80, 1.99] | 1.26 [0.84, 1.96] | 1.19 [0.75, 1.92] | 1.30 [0.87, 2.05] |
| 1 つ抜き：Twinkle | 0.34 [0.03, 0.62] | 0.35 [0.06, 0.62] | 0.34 [0.03, 0.65] | 0.36 [0.04, 0.65] |
| 1 つ抜き：Polg | 0.19 [0.04, 0.33] | 0.18 [0.05, 0.33] | 0.18 [0.04, 0.34] | 0.19 [0.05, 0.35] |
| 予測 2 | −0.25 [−0.44, −0.04] | −0.25 [−0.45, −0.04] | −0.26 [−0.45, −0.06] | −0.28 [−0.54, −0.04] |
| 予測 2（GSE18715 なし） | −0.15 [−0.37, 0.10] | −0.15 [−0.37, 0.08] | −0.16 [−0.38, 0.07] | −0.17 [−0.43, 0.11] |
| 予測 3 | 0.35 [0.12, 0.58] | 0.34 [0.12, 0.57] | 0.33 [0.11, 0.55] | 0.37 [0.11, 0.70] |
| 予測 5 | 0.61 [0.37, 0.86] 成立 | 0.59 [0.39, 0.79] 成立 | **1.15 [−4.26, 6.56] 不成立** | 0.67 [0.42, 0.92] 成立 |
| 予測 5 の再標本化の失敗 | 0.061 | 0.004 | **0.351** | 0.043 |
| 予測 6 | 0.58 [0.35, 0.84] | 0.58 [0.36, 0.83] | 0.60 [0.36, 0.88] | 0.56 [0.34, 0.88] |
| 予測 7 | 0.49 [0.22, 0.76] | 0.49 [0.22, 0.75] | 0.49 [0.21, 0.78] | 0.52 [0.23, 0.85] |

- (b) と (c) の mdx の効果どうしの相関は 0.498（14,681 遺伝子）。2 つは個体を共有しない独立な推定で、本数は 4 対 4 と 3 対 4。
- 予測 2、3、6、7 の読みは 3 通りとも主解析と同じ（予測 2「意味のある大きさの効果なし」、予測 3「支持」、予測 6「成立」、予測 7「不成立」）。1 成分の設計の係数は 3 通りとも主解析と小数 2 桁まで同じ（1 成分は n̂ を使わない。違いは遺伝子の集合の数個だけ）。
- 予測 5 以外の再標本化の失敗の割合は、3 通りとも 0。マウスの 1 つ抜きも 0。
- 予測 5 の (b) については先頭に書いたとおり。予測 5 は解析的な区間で判定する予測で、(b) の区間が広がったのは GSE38417 の解析的な SE（8.3）による。

**計画から外れた点**
- 止める条件に当たった（上記）。方法は変えていない。8-1 と 8-2 は 8-3 に依存しないので、計画どおりに実行した。
- .sra の取り直しの置き場所を `pipeline/sra/GSE156267_mir133b/` にした（抜き出したあとに消した）。計画の本文には置き場所を書いていなかった。
- 原因を見るための表 `08_prediction5_by_cohort.tsv` と、成分の表 `08_miR133b_components.tsv`、内訳の表 `08_miR133b_crosstab.tsv` を足した。

**原稿に入れる場合の文の案**

> *Post hoc.* The mdx contrast of GSE156267 (7 mdx vs 8 wild type by reads at the mutation site) includes animals lacking miR-133b. Assigning the miR-133b genotype from the library names, under the assumption that the sequence files follow the order of the library numbers (as the description field of the GEO records does), 3 of the 7 mdx and 4 of the 8 wild-type animals were miR-133b knockouts. Reads in the deleted stem-loop region (chr1:20752935–20753185, GRCm39; sequence from Heyer et al., 2012) were absent in all eight files assigned knockout and present (10–19 reads) in the four mdx files assigned wild type, but the host transcript was too weakly expressed in muscle without the mdx mutation for the preset rule to confirm the assignment.
> Estimating the mdx effect with miR-133b as a covariate, or within either assigned miR-133b genotype, left the readings of predictions 2, 3, 6 and 7 unchanged. For prediction 5, the estimate within animals assigned wild-type miR-133b (4 vs 4) was unstable (1.15 [−4.26, 6.56]; 35% of resamples gave no coefficient) because of one of the three DMD cohorts (GSE38417).

**ファイル**：`08_miR133b_genotype.tsv`（試料ごと）、`08_miR133b_crosstab.tsv`、`08_miR133b_sensitivity.tsv`（3 通り × 予測）、`08_miR133b_components.tsv`、`08_prediction5_by_cohort.tsv`、`08a_check_main.tsv`、スクリプト `08a_effects_miR133b.R`、`08_miR133b_sensitivity.py`、`08b_mir133b_reads.sh`、`08c_mir133b_count.py`、抜き出したリードと参照 `08_reads/`、作り直した効果 `08_effects/`。

## 候補の表と図

| 番号 | 内容 | ファイル |
|---|---|---|
| Table S8 | 誤った非保存の判定率（シミュレーション 3 本） | `analysis/posthoc/01_summary.tsv`、`01_false_nonconservation.tsv` |
| Table S9 | 直接比較（全統計量・全範囲） | `analysis/posthoc/02_direct_similarity.tsv` |
| Table S10 | 中核とそれ以外の傾きの差 | `analysis/posthoc/04_core_vs_rest.tsv` |
| Table S11 | 遺伝子の採否の感度分析、指標遺伝子の採否 | `analysis/posthoc/05_filter_sensitivity.tsv`、`05_indicator_gene_status.tsv` |
| Table S12 | ラベルの再検証（GSE156267 の遺伝子と試料、GSE43698 のプローブ） | `analysis/posthoc/06_*.tsv` |
| Table S13 | GSE156267 の miR-133b の遺伝子型（割り当て、欠失領域のリード）と感度分析 3 通り | `analysis/posthoc/08_miR133b_genotype.tsv`、`08_miR133b_sensitivity.tsv`、`08_miR133b_components.tsv` |
| Figure S8 | 真値の区切りごとの読みの割合 | `figures/out/FigureS8_readings_by_truth` |
| Figure S9 | 直接比較の行列（全遺伝子と中核） | `figures/out/FigureS9_direct_similarity` |
| Figure S10 | GSE156267 の主成分と指標の遺伝子 | `figures/out/FigureS10_GSE156267_labels` |

### 番号の確定（指示書 第 15 版、2026-12-09 に追記）

上の表の番号は候補のときのもの。投稿用の番号は、本文で最初に引用される順に次のとおりに決まった（結果と結果のファイル名は変えていない）。

| 候補の番号 | 確定した番号 | 図のファイル |
|---|---|---|
| Table S8（S8b） | Table S7（S7b） | |
| Table S9 | Table S10 | |
| Table S10 | Table S11 | |
| Table S11（S11b） | Table S9（S9b） | |
| Table S12（b、c） | Table S12（b、c） | |
| Table S13（b〜d） | Table S13（b〜d） | |
| Figure S8 | Supplementary Figure S3 | `figures/out/FigureS3_readings_by_truth` |
| Figure S9 | Figure 4（本文） | `figures/out/Figure4_direct_similarity` |
| Figure S10 | Supplementary Figure S9 | `figures/out/FigureS9_GSE156267_labels` |

図は `figures/make_figures.py`（Figure 4）と `figures/make_supp.py`（S3、S9）が、この節の結果のファイルから描く。`01_summarize.py`、`02_figure.py`、`06_label_checks.py` は書き換えていないので、再実行すると旧い名前（FigureS8〜S10）の図を書き出す。

## Item 9: differences between correlations (instruction document version 21; plan version 1.2)

Post hoc, added on 2026-12-18 in response to a comment of a co-author. The plan (`prereg/POSTHOC_PLAN.md`, addition of version 1.2; tag `posthoc-plan-v1.2`, commit `e550d2a`) was pushed at 2026-12-18 17:34 JST; the differences were computed from 2026-12-18 17:35:46 JST. It adds no decision criterion to the registered predictions and changes no registered decision or frozen result.

**Method.** For each of the three patient cohorts and each of two sets of genes (stress-response core of Quirós among the analysis genes measured in the cohort; all analysis genes measured in the cohort), the Pearson correlation across genes of the patient effect with (1) the common component ĉ, (2) the mdx effect (grouping by reads, as in the main analysis) and (3) the injury component n̂, and the differences d1 = r(1) − r(2) and d2 = r(1) − r(3). The stored resamples of the main analysis (`boot.npy`, 1000 resamples; no new resampling) are used: within resample b all three correlations come from the effects of that resample. Script `09_correlation_differences.py`; table `09_correlation_differences.tsv`; check `09_reproduction_check.tsv`.

**Checks before the differences were computed.** The 18 rows of `02_direct_similarity.tsv` (three rows by three cohorts by two sets, Pearson) were reproduced to four decimals for value, lower and upper (18/18 identical; the 18 Spearman rows also, 18/18). Numbers of genes: 36, 33, 36 (core) and 9405, 9195, 9354 (all genes). All datasets have 1000 resamples; the correlation could be computed in every resample (fraction not computable 0.0). The mdx array that enters n̂ (n̂ = column-wise mean of mdx, denervation and C26) is the same array as the one used for r(2) (`numpy.array_equal` true; maximal absolute difference between n̂ and the column-wise mean 0.0), so (2) and (3) use the same resample of mdx. No stopping condition was met.

**Differences of Pearson correlations (reading by the rule fixed in the plan, 9-4).**

| Set | Cohort | Genes | Difference | Point estimate | Median of resamples | 2.5th to 97.5th percentile | Fraction of resamples > 0 | Reading |
|---|---|---|---|---|---|---|---|---|
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 36 | ĉ − mdx | 0.07 | 0.10 | −0.12 to 0.38 | 0.805 | withheld |
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 36 | ĉ − n̂ | 0.25 | 0.24 | 0.06 to 0.42 | 0.997 | common component closer |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 33 | ĉ − mdx | 0.22 | 0.24 | 0.01 to 0.51 | 0.980 | common component closer |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 33 | ĉ − n̂ | 0.35 | 0.32 | 0.19 to 0.50 | 1.000 | common component closer |
| stress-response core | GSE18715 (POLG) | 36 | ĉ − mdx | 0.24 | 0.24 | 0.05 to 0.42 | 0.991 | common component closer |
| stress-response core | GSE18715 (POLG) | 36 | ĉ − n̂ | 0.23 | 0.21 | 0.04 to 0.36 | 0.993 | common component closer |
| all genes | GSE43698 (TK2, mtDNA deletion) | 9405 | ĉ − mdx | −0.04 | −0.03 | −0.25 to 0.20 | 0.403 | withheld |
| all genes | GSE43698 (TK2, mtDNA deletion) | 9405 | ĉ − n̂ | 0.03 | 0.02 | −0.13 to 0.18 | 0.600 | withheld |
| all genes | GSE129811 (TWNK, mtDNA deletion) | 9195 | ĉ − mdx | −0.26 | −0.20 | −0.35 to 0.00 | 0.027 | withheld |
| all genes | GSE129811 (TWNK, mtDNA deletion) | 9195 | ĉ − n̂ | −0.13 | −0.11 | −0.23 to 0.03 | 0.058 | withheld |
| all genes | GSE18715 (POLG) | 9354 | ĉ − mdx | −0.21 | −0.18 | −0.33 to −0.03 | 0.013 | mdx closer |
| all genes | GSE18715 (POLG) | 9354 | ĉ − n̂ | −0.14 | −0.13 | −0.22 to −0.04 | 0.012 | injury component closer |

**Summary** (a reading only when all three cohorts have the same reading other than withheld):

- core, ĉ − mdx: withheld (GSE43698 withheld; GSE129811 and GSE18715 common component closer)
- core, ĉ − n̂: common component closer (all three cohorts)
- all genes, ĉ − mdx: withheld (GSE43698 and GSE129811 withheld; GSE18715 mdx closer)
- all genes, ĉ − n̂: withheld (GSE43698 and GSE129811 withheld; GSE18715 injury component closer)

**The three correlations (Pearson): point estimate, median of the resamples.**

| Set | Cohort | r with ĉ: point, median | r with mdx: point, median | r with n̂: point, median |
|---|---|---|---|---|
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 0.58, 0.57 | 0.52, 0.46 | 0.34, 0.31 |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 0.73, 0.68 | 0.51, 0.43 | 0.39, 0.35 |
| stress-response core | GSE18715 (POLG) | 0.60, 0.52 | 0.35, 0.28 | 0.37, 0.31 |
| all genes | GSE43698 (TK2, mtDNA deletion) | 0.06, 0.04 | 0.09, 0.08 | 0.03, 0.03 |
| all genes | GSE129811 (TWNK, mtDNA deletion) | 0.04, 0.02 | 0.30, 0.23 | 0.16, 0.13 |
| all genes | GSE18715 (POLG) | −0.04, −0.04 | 0.17, 0.14 | 0.10, 0.09 |

**Spearman rank correlations (given alongside; not used for the reading).**

| Set | Cohort | Genes | Difference | Point estimate | Median of resamples | 2.5th to 97.5th percentile | Fraction of resamples > 0 | Reading |
|---|---|---|---|---|---|---|---|---|
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 36 | ĉ − mdx | 0.03 | 0.04 | −0.21 to 0.26 | 0.633 | |
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 36 | ĉ − n̂ | 0.23 | 0.18 | 0.01 to 0.32 | 0.978 | |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 33 | ĉ − mdx | −0.01 | 0.02 | −0.22 to 0.30 | 0.584 | |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 33 | ĉ − n̂ | 0.19 | 0.20 | 0.01 to 0.39 | 0.979 | |
| stress-response core | GSE18715 (POLG) | 36 | ĉ − mdx | −0.08 | −0.04 | −0.26 to 0.20 | 0.384 | |
| stress-response core | GSE18715 (POLG) | 36 | ĉ − n̂ | 0.19 | 0.16 | −0.04 to 0.34 | 0.947 | |
| all genes | GSE43698 (TK2, mtDNA deletion) | 9405 | ĉ − mdx | −0.06 | −0.05 | −0.28 to 0.18 | 0.354 | |
| all genes | GSE43698 (TK2, mtDNA deletion) | 9405 | ĉ − n̂ | −0.01 | −0.01 | −0.17 to 0.16 | 0.444 | |
| all genes | GSE129811 (TWNK, mtDNA deletion) | 9195 | ĉ − mdx | −0.25 | −0.20 | −0.35 to 0.04 | 0.049 | |
| all genes | GSE129811 (TWNK, mtDNA deletion) | 9195 | ĉ − n̂ | −0.17 | −0.13 | −0.26 to 0.04 | 0.066 | |
| all genes | GSE18715 (POLG) | 9354 | ĉ − mdx | −0.24 | −0.20 | −0.38 to −0.02 | 0.020 | |
| all genes | GSE18715 (POLG) | 9354 | ĉ − n̂ | −0.18 | −0.16 | −0.27 to −0.04 | 0.012 | |

| Set | Cohort | r with ĉ: point, median | r with mdx: point, median | r with n̂: point, median |
|---|---|---|---|---|
| stress-response core | GSE43698 (TK2, mtDNA deletion) | 0.41, 0.37 | 0.38, 0.33 | 0.18, 0.18 |
| stress-response core | GSE129811 (TWNK, mtDNA deletion) | 0.35, 0.35 | 0.35, 0.32 | 0.15, 0.14 |
| stress-response core | GSE18715 (POLG) | 0.31, 0.29 | 0.38, 0.32 | 0.11, 0.12 |
| all genes | GSE43698 (TK2, mtDNA deletion) | 0.01, 0.00 | 0.07, 0.06 | 0.02, 0.02 |
| all genes | GSE129811 (TWNK, mtDNA deletion) | −0.05, −0.04 | 0.21, 0.16 | 0.13, 0.09 |
| all genes | GSE18715 (POLG) | −0.09, −0.08 | 0.16, 0.13 | 0.10, 0.08 |

**Notes for reading.** (i) As stated in the plan (9-5), the correlations in the resamples are lower than the point estimates (medians below the point estimates in most cells), and this attenuation is larger for mdx (one dataset) than for ĉ; the resample distribution of ĉ − mdx is therefore shifted towards the common component. In the core set the resample medians of ĉ − mdx are above the point estimates in two of three cohorts (GSE43698, GSE129811), and in all genes they are closer to 0 than the point estimates in the two cohorts with a clearly negative difference. (ii) The interval expresses the sampling of animals and patients with the genes fixed, not the choice of the 33 to 36 core genes. (iii) ĉ is a mean over six datasets and mdx is one dataset, so ĉ − mdx is not a comparison of one mitochondrial model with mdx. (iv) With Spearman correlations the core differences ĉ − mdx are near 0 (point estimates 0.03, −0.01, −0.08); the reading fixed in the plan uses Pearson only, and for ĉ − mdx in the core the two statistics do not agree. (v) No correction for multiplicity; all 12 differences are reported.

**Figure.** Supplementary Figure S10 (`figures/out/FigureS10_correlation_differences`, drawn by `figures/make_supp.py` from `09_correlation_differences.tsv`).

**Departures from the plan.** None in the method or the reading. One file not named in the plan was written: `09_reproduction_check.tsv` (the record of the check of reproduction).

## Item 10: robustness of the correlation in the stress-response core (instruction document version 23; plan version 1.3)

Post hoc, added on 2026-12-19 in response to external comments on the manuscript. The plan (`prereg/POSTHOC_PLAN.md`, addition of version 1.3; tag `posthoc-plan-v1.3`, commit `6570455`) was pushed at 2026-12-19 08:41:06 JST; the calculation started at 2026-12-19 08:41:51 JST. It adds no decision criterion to the registered predictions. Script `10_core_robustness.py`; result `10_core_robustness.tsv`; Supplementary Table S16.

**Method.** Cohorts, core genes (36, 33, 36), ĉ, patient effects, unweighted Pearson correlation and the 1000 stored resamples are those of item 9; nothing was resampled anew. (a) one core gene left out at a time (point estimates for every gene; resamples for the gene whose removal gives the lowest point estimate); (b) the k core genes with the largest |ĉ| left out (k = 1, 3, 5; chosen by the point estimate of ĉ, patient data not used); (c) the k genes with the largest absolute patient effect of the cohort left out (k = 1, 3; chosen with the patient data); (d) fraction of genes for which ĉ and the patient effect have the same sign. Intervals are the 2.5th to 97.5th percentiles of the resamples with the genes fixed.

**Check before the calculation.** r over all core genes reproduced `r_c` of `09_correlation_differences.tsv` to four decimals for the point estimate and both limits in the three cohorts (0.5847, 0.3782 to 0.6620; 0.7348, 0.5489 to 0.7696; 0.5981, 0.3262 to 0.6442). No resample was non-computable.

**Pearson correlation after leaving out genes: point estimate, median of the resamples (2.5th to 97.5th percentile).**

| Analysis | GSE43698 (TK2, mtDNA deletion) | GSE129811 (TWNK, mtDNA deletion) | GSE18715 (POLG) |
|---|---|---|---|
| all core genes | 0.58, 0.57 (0.38 to 0.66); 36 genes | 0.73, 0.68 (0.55 to 0.77); 33 genes | 0.60, 0.52 (0.33 to 0.64); 36 genes |
| (a) lowest of the leave-one-out values | 0.39, 0.37 (0.16 to 0.51); without Trib3 | 0.48, 0.41 (0.17 to 0.59); without Trib3 | 0.48, 0.40 (0.23 to 0.53); without Asns |
| (a) highest of the leave-one-out values | 0.66, 0.63 (0.46 to 0.71); without G0s2 | 0.79, 0.72 (0.61 to 0.81); without Cth | 0.65, 0.56 (0.37 to 0.67); without Fzd8 |
| (a) range of the point estimates over all genes | 0.39 to 0.66 (all positive) | 0.48 to 0.79 (all positive) | 0.48 to 0.65 (all positive) |
| (b) k = 1, largest \|ĉ\| | 0.39, 0.37 (0.16 to 0.51); Trib3 | 0.48, 0.41 (0.17 to 0.59); Trib3 | 0.55, 0.48 (0.29 to 0.58); Trib3 |
| (b) k = 3 | 0.14, 0.12 (−0.03 to 0.25); Trib3, Asns, Psat1 | 0.34, 0.27 (0.02 to 0.48); Trib3, Pck2, Sesn2 | 0.14, 0.12 (−0.13 to 0.28); Trib3, Asns, Psat1 |
| (b) k = 5 | 0.10, 0.09 (−0.05 to 0.22); Trib3, Asns, Psat1, Pck2, Sesn2 | 0.34, 0.27 (0.04 to 0.48); Trib3, Pck2, Sesn2, Cth, Phgdh | 0.01, 0.01 (−0.26 to 0.21); Trib3, Asns, Psat1, Pck2, Sesn2 |
| (c) k = 1, largest \|patient effect\| (chosen with the patient data) | 0.39, 0.37 (0.16 to 0.51); Trib3 | 0.48, 0.41 (0.17 to 0.59); Trib3 | 0.48, 0.40 (0.23 to 0.53); Asns |
| (c) k = 3 (chosen with the patient data) | 0.33, 0.30 (0.12 to 0.42); Trib3, G0s2, Asns | 0.31, 0.25 (−0.01 to 0.48); Trib3, Pck2, Phgdh | 0.14, 0.12 (−0.13 to 0.28); Asns, Psat1, Trib3 |

**(d) Fraction of genes with the same sign of ĉ and the patient effect: point estimate, median of the resamples (2.5th to 97.5th percentile).**

| Set | GSE43698 | GSE129811 | GSE18715 |
|---|---|---|---|
| core genes | 0.61, 0.64 (0.50 to 0.72) | 0.55, 0.61 (0.48 to 0.70) | 0.64, 0.56 (0.44 to 0.67) |
| all analysis genes measured in the cohort (reference) | 0.50, 0.49 (0.46 to 0.53) | 0.47, 0.47 (0.44 to 0.53) | 0.46, 0.47 (0.43 to 0.51) |

**Reading (rule fixed in the plan, 10-3: all leave-one-out point estimates positive, and lower limits of the lowest leave-one-out value and of (b) with k = 3 both above 0).**

- GSE43698: depends on a few genes (lower limit of (b), k = 3: −0.03)
- GSE129811: holds without the influential genes (lower limits 0.17 and 0.02)
- GSE18715: depends on a few genes (lower limit of (b), k = 3: −0.13)

The three cohorts do not have the same reading, so no summary reading is given.

**Notes.** (i) In GSE129811 the core has 33 genes; Asns, Psat1 and Il20rb are not among the genes measured in that cohort, so the three genes left out in (b) with k = 3 differ from those of the other two cohorts (Trib3, Pck2, Sesn2 instead of Trib3, Asns, Psat1). (ii) The correlation is biased downwards when genes are chosen for their influence (plan, 10-4). (iii) (c) and (d) are not used for the reading.

## Item 11: simulation of a target that carries only the injury component (instruction document version 23; plan version 1.3)

Post hoc, added on 2026-12-19 in response to external comments on the manuscript. Plan as for item 10 (tag `posthoc-plan-v1.3`, commit `6570455`, pushed at 2026-12-19 08:41:06 JST). The run time was estimated from 20 replicates without looking at results (9 s; 1.5 h on one worker); the run started at 2026-12-19 08:43:52 JST and took 1448 s on 14 workers. Script `11_injury_only_target.py`; results `11_injury_only_target.tsv` (summary), `11_replicates.tsv.gz` (240,000 rows: 40 conditions by 300 replicates by 10 scenarios by 2 quantities); Supplementary Table S17; Supplementary Figure S11.

**Method.** Configuration `sim/config_loo_v10.yaml` (40 conditions, 300 replicates, `n_boot` 100, seed 20261264, seed of a replicate `SeedSequence([seed, cond])`). Three functions of `sim/loo_sim.py` are copied into the script: `mean_var` (identical), `generate` (one line changed: ten scenarios added to the human mitochondrial target) and `one_rep` (three lines added: summaries of the added scenarios); everything else is imported unchanged. The difference is in `11_diff_from_loo_sim.txt`. The scenarios are (coefficient of the common component, coefficient of the injury component) of the target = (0, b) and (pi_h, b) with b = −0.5, 0, 0.5, 1.0, 1.5. They draw no random number, so the five b are paired within a replicate.

**Checks before the summary.** All columns of the existing `sim/results/loo_v10.tsv` except the run time were reproduced to four decimals (28,360 cells of 40 conditions compared, 0 different; `11_reproduction.tsv` has no row). In every replicate the estimates of the scenarios with b = 0.5 were identical to those of the existing scenarios `A0` and `A`. No estimate was non-finite and no replicate was missing (0 of 240,000 rows).

**True coefficient of the common component 0, three cohorts combined (pooled over the 40 conditions, 12,000 replicates per b).**

| b | Mean of estimate − true value | Median | 2.5th to 97.5th percentile of the estimates | Upper limit < 0 | Lower limit > 0 | Interval not containing 0 | Upper limit < 0.3 | Injury coefficient: mean estimate (true value) | Correlation of the two estimates across replicates: median over conditions (range) |
|---|---|---|---|---|---|---|---|---|---|
| −0.5 | −0.0000 | −0.0000 | −0.052 to 0.051 | 0.0137 | 0.0128 | 0.0264 | 0.9943 | −0.293 (−0.294) | −0.78 (−0.97 to −0.63) |
| 0 | −0.0001 | 0.0001 | −0.049 to 0.049 | 0.0095 | 0.0104 | 0.0199 | 0.9943 | 0.000 (0.000) | −0.82 (−0.96 to −0.69) |
| 0.5 | −0.0001 | 0.0001 | −0.052 to 0.052 | 0.0130 | 0.0153 | 0.0283 | 0.9939 | 0.294 (0.294) | −0.79 (−0.91 to −0.59) |
| 1.0 | −0.0001 | 0.0000 | −0.060 to 0.059 | 0.0207 | 0.0270 | 0.0477 | 0.9934 | 0.587 (0.587) | −0.75 (−0.90 to −0.50) |
| 1.5 | −0.0002 | 0.0001 | −0.073 to 0.072 | 0.0300 | 0.0368 | 0.0668 | 0.9919 | 0.880 (0.881) | −0.71 (−0.89 to −0.44) |

Slope of the mean estimate of the common component on b: −0.0001 pooled; −0.0031 to 0.0033 over the 40 conditions. Per condition, the mean of estimate − true value lies between −0.007 and 0.004 for every b.

**Reading (rule fixed in the plan, 11-5, applied to the values pooled over the 40 conditions).** Absolute slope 0.0001 (not above 0.10); largest fraction of intervals not containing 0 among the five b: 0.0668 at b = 1.5 (not above 0.10). Reading: **within the generative model, no shift.**

**Points to note for this reading.**

- (i) The rule was applied to the pooled values; this choice was written into the script before the run. Per condition, the fraction of intervals not containing 0 exceeds 0.10 in 4 of the 40 conditions at b = 1.5 (conditions 9, 28, 30 and 38: 0.147, 0.110, 0.113, 0.120) and in none at the other four b (largest values 0.063, 0.050, 0.063, 0.090).
- (ii) The fraction of intervals not containing 0 rises with |b| on both sides (upper limit below 0 and lower limit above 0 by similar amounts), while the mean and the median of the estimate stay at 0: the estimates become more variable, not shifted in one direction.
- (iii) Within a condition, the estimates of the two coefficients are strongly and negatively correlated across replicates (median over conditions −0.71 to −0.82). This is a correlation of estimation errors around unshifted means.
- (iv) The true injury coefficient of the target defined by the regression is about 0.59 b, not b (the target carries the conserved fraction of the injury loadings and, for arrays, the compression).

**Without GSE18715 (true coefficient of the common component 0; values only).** Mean of estimate − true value within ±0.0001 for the five b; slope 0.0000 (−0.0032 to 0.0036 over conditions); intervals not containing 0: 0.0243, 0.0201, 0.0243, 0.0349, 0.0463; upper limit < 0.3: 0.9875, 0.9889, 0.9887, 0.9865, 0.9828.

**True coefficient of the common component pi_h (values only; not used for the reading).** Three cohorts combined: mean true value 0.246, mean estimate 0.255 for every b (estimate − true value: mean 0.0095 to 0.0094, median 0.0037 to 0.0041); slope −0.0001; lower limit > 0 in 0.989, 0.990, 0.988, 0.981, 0.970 of replicates; upper limit < 0 in none; upper limit < 0.3 in 0.577, 0.580, 0.578, 0.570, 0.557. Without GSE18715: mean true value 0.268, mean estimate 0.278; lower limit > 0 in 0.974, 0.977, 0.973, 0.964, 0.949.

**Limits (plan, 11-6).** The result holds for the generative model of this simulation and the 40 conditions. It does not show that the sign of the coefficients in the real data has a biological meaning.

## Item 12: the same arrays held in two GEO series (instruction document version 25; plan version 1.4)

Post hoc, added on 2026-12-21. While a statement of the manuscript about GSE38417 was being checked, the PI found that the same arrays are held in two GEO series, GSE38417 and GSE109178. The plan (`prereg/POSTHOC_PLAN.md`, addition of version 1.4; tag `posthoc-plan-v1.4`, commit `7df8d94`) was pushed at 2026-12-21 11:39:06 JST; retrieval started at 11:39:58 JST and the calculations followed. The registered decision of prediction 5 (met), the frozen results and the numbers reported so far are unchanged; the values below count the same arrays once and are reported alongside. Scripts `12a_fetch_raw.sh`, `12a_shared_arrays.R`, `12a_records.py`, `12c_effects_rma.R`, `12b_prediction5.py`, `12e_two_series.py`; Supplementary Table S18 (a to d).

### 12-3. Arrays and samples

**Retrieval.** The RAW archives of the seven array series were retrieved from the GEO supplementary files (2026-12-21 11:39:58 to 11:40:53 JST): 158 CEL files (GSE38417 22, GSE109178 49, GSE18715 18, GSE6011 37, GSE1462 15, GSE18119 7, GSE21189 10). All seven series have CEL files. Formats: text (version 3) 96, Command Console 49 (all of GSE109178), binary (version 4) 13. List with sizes and md5: `12a_files.tsv`; per file: `12a_cel_inventory.tsv`. One file of GSE109178 (GSM2934837, not used in the analysis) is of a different chip type (HG-U133B, 506,944 cells) and was compared with no other file.

**Comparison 1 (GSE38417 and GSE109178, 22 pairs matched by name).** In all 22 pairs, none of the 1,354,896 cells differs in intensity (largest absolute difference 0). The 22 arrays of GSE38417 are therefore the same arrays as 22 of the 23 arrays of the contrast `GSE109178_DMD`; the one array of that contrast that is not in GSE38417 is `MIDO-DMD_Pos-10UP`. The scan dates in the files give the same day for every pair (the times differ by a constant number of hours and a few seconds; text files give local time, Command Console files UTC). Group: 6 controls and 16 DMD in both series. Age: given for the DMD samples in both series and agreeing for 15 of 16 after cutting to one decimal (for `MIDO-DMD_Pos-1UP`, 5 years in GSE38417 and 1.9 in GSE109178); not given for the six controls. Sex: male for the 16 DMD samples in GSE38417, not given in GSE109178 and not given for the controls.
As a check that the comparison discriminates, each file of GSE38417 was compared with the file of GSE109178 that comes next in the order of names: 1,311,002 to 1,354,859 cells differ (at least 96.8% of the cells), correlation 0.853 to 0.989. `12a_pairs.tsv`.

**Comparison 2 (all files of one platform against each other).** The only pairs with the same intensities are these 22. No such pair within a series, and none among GSE18715, GSE6011, GSE1462, GSE18119 and GSE21189.

**Comparison 3 (records).** Across the 22 series with sample records (882 samples, 332 of them used in the analysis), no sample title, description, BioSample or SRA accession occurs in two series; the only matches are the 22 file names above. Run accessions of the 11 RNA-seq datasets quantified here (217 runs) do not occur in two datasets. No relation between series (SuperSeries, SubSeries) is recorded for any of them. CRA022003, PRJEB73353 and GSE221210 have no parsed GEO sample record and enter only through their run accessions. `12a_matches.tsv`, `12a_series_relations.tsv`.

No stopping condition applied.

### 12-4. Version C: the same arrays processed once from the raw data

**Check of the procedure (done first).** The functions copied from `analysis/p4/01_target_effects.R` (differences in `12c_diff_from_target_effects.txt`: the output directory, and a second version of `human_array` that takes the matrix directly), given the series matrix of GSE109178, reproduced the frozen effects of `GSE109178_DMD`: 15,467 genes, and effect, variance, degrees of freedom, mean expression and standard error identical to four decimals for every gene (largest difference 0); design file identical. `12c_procedure_check.tsv`.

**RMA.** `affy::justRMA` with the standard CDF `hgu133plus2cdf` read the Command Console files (the alternative of the plan was not needed). 23 arrays (17 DMD, 6 controls), normalised over these 23 only; 54,675 probe sets, 15,467 genes with a one-to-one mouse orthologue, 9362 analysis genes measured. Contrast `GSE109178_DMD_rma` (`12c_effects/`). Versions: R 4.6.1, Bioconductor 3.24, affy 1.92.0, affyio 1.84.0, hgu133plus2cdf 2.18.0, preprocessCore 1.76.0, limma 4.0.0, hgu133plus2.db 3.13.0.

### 12-5. Prediction 5

**Reproduction check (done first).** With all three contrasts the combined coefficient is 0.6101 (0.3652 to 0.8549), and the single coefficients are 0.2601, 0.3659 and 1.2042, identical to the frozen values to four decimals.

**Combined coefficient of the non-specific injury component (analytical interval), main analysis.**

| Version | Contrasts | Estimate | Interval | Lower limit > 0 |
|---|---|---|---|---|
| registered (three series; the same arrays counted twice) | GSE6011, GSE38417, GSE109178 | 0.61 | 0.37 to 0.85 | yes |
| A | GSE6011, GSE109178 (processed values of GEO) | 0.73 | 0.64 to 0.83 | yes |
| B | GSE6011, GSE38417 (processed values of GEO) | 0.31 | −0.04 to 0.67 | no |
| C | GSE6011, and the same arrays processed once from the raw data (RMA) | 0.62 | 0.54 to 0.70 | yes |

Single contrast `GSE109178_DMD_rma`: coefficient of the injury component 0.98 (0.83 to 1.14); coefficient of the common component −0.98 (−1.39 to −0.56); 9354 genes in the fit. For comparison, the frozen single coefficients of the injury component are 0.37 (−0.34 to 1.07) for GSE38417 and 1.20 (1.02 to 1.39) for GSE109178.

**Reading (rule fixed in the plan, 12-8: the registered criterion applied to version C).** Lower limit of version C 0.54 > 0: **met also when the same arrays are counted once.** The registered decision (met) is unchanged.

**Versions A and B: the lower limits differ in sign.** In the main analysis the lower limit is above 0 in version A (0.64) and below 0 in version B (−0.04). Over the variants of the existing tables (27 variants besides the main analysis; `12b_prediction5.tsv`), the lower limits of A and B differ in sign in 10: registered sensitivity analyses 3, 5, 7a, 7b, 8, 10, 13 and 19, and variants (b) and (c) of post hoc item 8. In 16 variants both are above 0, and in one (9c, n̂ from C26 only) both are below 0. The lower limit of A is above 0 in every variant except 9c; that of B is above 0 in 16 of the 27. The single coefficients were taken from the stored tables (four decimals) for the registered sensitivity analyses and item 8, and recomputed with the code of item 5 for its three variants; the stored combined values were reproduced (largest difference 0.0001 from the rounded rows; 0.00005 for item 5).

### 12-6. Correlation between the two coefficients across contrasts

**Reproduction check (done first).** With both rows included, Pearson −0.744 (26 contrasts), −0.925 (15) and −0.943 (17), as in the frozen table (Spearman, slope and the fourth column also identical to three decimals).

| Version | Subset | Contrasts | Pearson | Spearman | Slope |
|---|---|---|---|---|---|
| registered (both rows) | all contrasts except the three single-inhibitor contrasts | 26 | −0.744 | −0.749 | −0.64 |
| | human contrasts only | 15 | −0.925 | −0.911 | −0.97 |
| | held-out targets only | 17 | −0.943 | −0.936 | −1.07 |
| A (row of GSE38417 left out) | all contrasts except the three single-inhibitor contrasts | 25 | −0.746 | −0.750 | −0.64 |
| | human contrasts only | 14 | −0.925 | −0.925 | −0.97 |
| | held-out targets only | 16 | −0.943 | −0.947 | −1.07 |
| B (row of GSE109178 left out) | all contrasts except the three single-inhibitor contrasts | 25 | −0.732 | −0.718 | −0.62 |
| | human contrasts only | 14 | −0.893 | −0.890 | −1.11 |
| | held-out targets only | 16 | −0.936 | −0.923 | −1.21 |
| C (the two rows replaced by `GSE109178_DMD_rma`) | all contrasts except the three single-inhibitor contrasts | 25 | −0.740 | −0.750 | −0.64 |
| | human contrasts only | 14 | −0.926 | −0.925 | −1.06 |
| | held-out targets only | 16 | −0.948 | −0.947 | −1.15 |

Values only; no reading is attached (plan, 12-8). `12d_contrast_correlations.tsv`.

The subset "all contrasts except the three single-inhibitor contrasts" leaves out the three contrasts of the myotubes treated with a single inhibitor, which share a control group. It is the subset called `all independent contrasts` in the exploratory analysis (`analysis/exploratory/results/E2_coefficient_correlations.tsv`); after it was found that the two series hold the same arrays, it was renamed here. The frozen output of the exploratory analysis is unchanged.

### 12-7. The values of the two series (description)

**Processing records (copied from the series matrices; `12e_data_processing.txt`).** GSE38417: "The data were normalized using gcrma R package (v.2.20.0) from Bioconductor."; values between 2.26 and 16.05, taken as logarithmic by the rule of the main analysis. GSE109178: "Expression console, Partek Genomics Suite, HCE 3.0"; values between 0.0003 and 100,900, taken as not logarithmic, so log2 was taken in the main analysis. The series matrices hold no description of the value column.

**Per sample, over 54,675 probe sets, for the 22 arrays (minimum / median / maximum).**

| Comparison | Pearson | Spearman |
|---|---|---|
| GSE38417 (processed) vs GSE109178 (processed) | 0.71 / 0.78 / 0.80 | 0.81 / 0.86 / 0.88 |
| GSE38417 (processed) vs RMA | 0.91 / 0.93 / 0.94 | 0.86 / 0.89 / 0.90 |
| GSE109178 (processed) vs RMA | 0.72 / 0.80 / 0.82 | 0.81 / 0.86 / 0.87 |

**Gene-level effects (DMD against control), 9354 analysis genes common to the three contrasts.**

| Pair | Pearson | Spearman | Slope (second on first) | Slope (first on second) |
|---|---|---|---|---|
| GSE38417_DMD, GSE109178_DMD | 0.87 | 0.89 | 0.84 | 0.90 |
| GSE38417_DMD, GSE109178_DMD_rma | 0.96 | 0.95 | 0.77 | 1.20 |
| GSE109178_DMD, GSE109178_DMD_rma | 0.85 | 0.87 | 0.71 | 1.03 |

Standard errors of the effects (25th percentile, median, 75th percentile): GSE38417_DMD 0.104, 0.135, 0.181; GSE109178_DMD 0.104, 0.126, 0.162; GSE109178_DMD_rma 0.086, 0.104, 0.131. Standard deviation of the effects across genes: 0.91, 0.87, 0.72. Values only; no reading is attached. `12e_two_series.tsv`.

### Limits (plan, 12-9)

The processing of version C (RMA) differs from the rule of the main analysis, which uses the processed values of GEO; no other array dataset was reprocessed. Independence from GSE6011 was examined through the records only (different platform). The combined value of two cohorts is the mean of two coefficients of different size (0.26 and 0.98 in version C). The comparison is limited to the datasets used in the analysis.
