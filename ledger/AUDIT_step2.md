# ステップ 2：台帳の更新

作成日 2026-12-02。前の版は `datasets.v2.tsv`。

## 追加したデータ

| データ | 組織 | 遺伝子型と n | プラットフォーム | 行列 |
|---|---|---|---|---|
| GSE273310 心臓（既存） | 心臓、P28 | Chchd10 G58R × Dele1、6・6・6・6 | RNA-seq | Dataset EV9（`…MOESM11`）にカウント |
| GSE273187 | 心臓、P140 | Chchd10 S59L × Dele1。+/+;Dele1+/- 4、+/+;Dele1-/- 3、S59L;Dele1+/- 4、S59L;Dele1-/- 4 | Clariom S（1 色） | series_matrix 1.5 MB、CEL 22 MB |
| GSE273192（既存、role を変更） | 心臓、P56 | Tfam 欠損（Ckmm-cre）× Dele1、4・4・4・4 | Clariom S（1 色） | series_matrix 1.6 MB、CEL 23 MB |
| GSE132234 | C2C12（筋芽細胞 45、分化 24 時間 9、筋管 42） | 阻害剤 11 条件 × 発現させたタンパク 6 種 | RNA-seq | カウント表 3.2 MB |

- GSE273187 は source_name が 1 サンプルでタイトル・characteristics と食い違う（「C10WT Dele1 KO rep2」が "C10WT Dele +"）。characteristics を採った。
- GSE273187 と GSE273192 は性別の登録がない。
- 同じ論文の G58R の心臓のアレイ（GSE273191、4・4・4・4）もあるが、指示の表にないので台帳には入れていない。

## GSE273310 の修正

- **性別を入れた**（Lin 2024 の Dataset EV の sample_information）。腓腹筋：対照は女性 4・男性 2、ほかの 3 群は 3・3。前脛骨筋：G58R;Dele1+ が女性 3・男性 1、ほかは 2・2。心臓は腓腹筋と同じ。
- **腓腹筋の 2×2 は 6・6・6・6**。追補で 6・6・7・5 と書いたのは GEO の genotype の項目による。GSM8425985 は genotype が「G58R/+; Dele1+」だが、Sample_title（`G_Dele1neg_MutMTstress_Rep1`）と Dataset EV7 は Dele1-/-。台帳の group はタイトルと EV に合わせ、evidence に食い違いを書いた。
- **カウントがある**（Dataset EV7・EV8）。FASTQ からの再処理（65.5 GB）は必須ではなくなった。

## CRA022003

**ラン情報は取れた。** curl ではブラウザ確認のページが返るが、ブラウザで開くと表示された。12 ラン（PolG-cont 1〜6、PolG-mut 1〜6）、前脛骨筋、NovaSeq 6000、ペア、24 ファイル、44.27 GB、BioProject は PRJCA034779。リード長・性別・週齢はページになく、カウント表もない。検証用に残したが、使うには Phase 3 で FASTQ（44 GB）からの定量が要る。記録は `meta/files/GSA_CRA022003_summary.txt`。

## role

第 3 版の表のとおりに `datasets.tsv` を更新した。表にない 10 件は `unused（第 3 版の表にない）` とした（GSE38449、GSE77821/77822、GSE127929、GSE201133、GSE226898、GSE21961、GSE222921、GSE140261、GSE175861、GitHub の統合行列）。

検証用（マウス・ミト）について、発現値を開く前に知っておくべき点：

| データ | 注意 |
|---|---|
| GSE224780（Cox10） | 3' 端のライブラリ（QuantSeq）、1 サンプル平均 640 万リード。筋はふくらはぎ |
| GSE199201（K320E） | FPKM のみ。再処理するなら SRA 21.9 GB |
| PRJEB73353（Deletor） | FASTQ のみ（10.5 GB）。1 スポット 42 塩基 |
| GSE18119（Deletor） | 3 対 4。PRJEB73353 と同じモデルなので、モデル数は 1 |
| GSE21189（Polg D257A） | 全身性、13 か月齢。同列に扱わない |
| CRA022003（Polg 筋特異的） | FASTQ のみ（44 GB） |

予測 1 の「マウス 4 モデル」のうち、公開の行列がそのまま使えるのは Cox10（サンプルごとのカウント）と Polg D257A（アレイ）、Deletor の GSE18119（アレイ、3 対 4）だけ。K320E は FPKM、Deletor の RNA-seq と筋特異的 Polg は FASTQ からになる。

## ヒト・非ミトの分割案

推定用：GSE115650（FSHD）、GSE201255（先天性 DM・成人 DM1）、GSE184951（DM1、運動前）。検証用：GSE202745（LGMD-R12）。理由と弱点、別案は `prereg/PREREGISTRATION.md` の 9 節。ヒトの推定用で何を推定するのかが未定義（同【要決定 18】）なので、分け方より先にそこを決める必要がある。
