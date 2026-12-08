# 公開データのラベルの再検証（事後解析、項目 6）

`RESULTS_posthoc.md` の項目 6 と同じ内容。スクリプトは `06_label_checks.py`。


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

