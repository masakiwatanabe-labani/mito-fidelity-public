# agent_A2 報告：mtDNA 変異を直接持つマウス系統の骨格筋トランスクリプトーム（公開データ）

作成日：2026-12-02。表は `mtdna_mouse_datasets.tsv`（18 行）。検索の生の記録は `raw/`。
発現値は見ていない（取得したのは GEO の SOFT brief、ファイル名とサイズの一覧、ENA・DDBJ・BioStudies のメタデータ、Europe PMC の論文全文のみ）。

## 1. 結論

- **validation を提案できるのは GSE198229 だけ**（ヒラメ筋、RNA-seq）。CO1 V421A (m.6589T>C) と ND6 P25L (m.13997G>A) が各 12（非運動 6・運動 6）、B6 対照が 12（非運動 6・運動 6）。
  - ただしこの 2 系統は Wallace 研究室（CHOP）のもので、筑波の「mito-mice COI」「mito-mice ND6」と**同じ変異だが同じ系統かは確認していない**（論文の Methods は "C57BL/6 Eij (Nnt+/+) background" とだけ書く）。
  - どちらもホモプラスミー（論文の Introduction）。**個体ごとの変異率は GEO にも論文の本文にも無い。**
  - 月齢（6 か月）と性別（male）は論文から。GEO の characteristics には無い。
- **mito-miceΔ と mito-mice tRNA-Lys 7731 は、どの組織の発現データも見つからなかった。**
- **tRNA-Ala m.5024C>T は骨格筋の発現データが見つからなかった。** 骨格筋のサンプルを持つ GSE291762 は核 DNA のオフターゲット解析で、発現ではない。ほかは MEF、胚、CD8 T 細胞、心臓の tRNA-seq。
- 指定の accession：
  - GSE271921 = m.5024C>T マウスの心臓と MEF の **tRNA-seq**（mim-tRNAseq、16 サンプル）。系統には当たるが、骨格筋でも mRNA でもない。
  - GSE248509・248510・248511・248512 = **ヒト HEK-293T の PEM-seq**（mtDNA 断片の核ゲノムへの移行。SuperSeries GSE226884 の SubSeries）。対象の系統には当たらない。

## 2. 検索したもの（検索式と件数）

### GEO（E-utilities db=gds、`scripts/gds_search.py`、結果は `meta/esearch/A2_*.tsv`）
- `A2_13997.tsv` — count: 56 (retrieved 56) — (13997 OR G13997A OR "ND6 mutation" OR "mt-Nd6" OR "ND6 P25L") AND "Mus musculus"[Organism]
- `A2_5024.tsv` — count: 6 (retrieved 6) — (5024 OR "C5024T" OR "tRNA-Ala" OR "tRNAAla" OR "mt-Ta" OR "tRNA(Ala)") AND (mitochondrial OR mtDNA) AND "Mus musculus"[Organism]
- `A2_6589.tsv` — count: 2 (retrieved 2) — (6589 OR "T6589C" OR "COI mutation" OR "mt-Co1") AND (mtDNA OR "mitochondrial DNA") AND "Mus musculus"[Organism]
- `A2_7731.tsv` — count: 1 (retrieved 1) — (7731 OR "tRNA-Lys" OR "tRNALys" OR "tRNA(Lys)") AND (mitochondrial OR mtDNA) AND "Mus musculus"[Organism]
- `A2_COI_ND6.tsv` — count: 202 (retrieved 200) — ("COI V421A" OR "ND6 P25L" OR "COIV421A" OR "ND6P25L" OR "mtDNA mutant mice" OR "mtDNA mutant mouse" OR "mtDNA mutations") AND "Mus musculus"[Organism]
- `A2_delta.tsv` — count: 27 (retrieved 27) — ("large-scale deletion" OR "large scale deletion" OR "mtDNA deletions" OR "deletion mutant mtDNA" OR "delta mtDNA" OR "ΔmtDNA" OR "mito-miceΔ" OR "mito-mice delta") AND (mtDNA OR "mitochondrial DNA") AND "Mus musculus"[Organism]
- `A2_heteroplasmy.tsv` — count: 54 (retrieved 54) — (heteroplasmy OR heteroplasmic) AND "Mus musculus"[Organism]
- `A2_larsson.tsv` — count: 34 (retrieved 34) — (Stewart JB[Author] OR Larsson NG[Author] OR Minczuk M[Author] OR Filograna R[Author] OR Kauppila JHK[Author]) AND (mtDNA OR mitochondrial) AND "Mus musculus"[Organism]
- `A2_mitomice.tsv` — count: 392 (retrieved 200) — ("mito-mice" OR "mito-mouse" OR mitomice OR "mito mice") AND "Mus musculus"[Organism]
- `A2_mitomice_strict.tsv` — count: 0 (retrieved 0) — ("mito-mice"[All Fields] OR "mito-mouse"[All Fields] OR "mitomice"[All Fields] OR "mito-miceDelta"[All Fields]) AND "Mus musculus"[Organism]
- `A2_mtdna_deletion.tsv` — count: 4 (retrieved 4) — ("mtDNA deletion" OR "mitochondrial DNA deletion" OR "deleted mtDNA" OR "ΔmtDNA" OR "deltamtDNA") AND "Mus musculus"[Organism]
- `A2_mtdna_mut_muscle.tsv` — count: 18 (retrieved 18) — ("mtDNA mutation" OR "mitochondrial DNA mutation" OR "pathogenic mtDNA") AND (muscle OR skeletal) AND "Mus musculus"[Organism]
- `A2_mut_notation.tsv` — count: 24 (retrieved 24) — ("m.5024C>T" OR "m.7731G>A" OR "m.6589T>C" OR "m.13997G>A" OR "C5024T" OR "G7731A" OR "T6589C" OR "G13997A") 
- `A2_transmito.tsv` — count: 1564 (retrieved 200) — (transmitochondrial OR "trans-mitochondrial" OR cybrid OR conplastic OR xenomitochondrial) AND "Mus musculus"[Organism]
- `A2_trna_mut.tsv` — count: 13 (retrieved 13) — ("mt-tRNA" OR "mitochondrial tRNA" OR "mt-Tk" OR "mt-Ta") AND (mutation OR mutant OR heteroplasmy) AND "Mus musculus"[Organism]
- `A2_tsukuba.tsv` — count: 2 (retrieved 2) — (Nakada K[Author] OR Hayashi JI[Author] OR Ishikawa K[Author] OR Tani H[Author] OR Katada S[Author]) AND (mtDNA OR mitochondrial) AND "Mus musculus"[Organism]

注：`A2_mitomice` と `A2_transmito` は語が自動で広げられて件数が大きい（392、1564。取得は先頭 200 件）。題と要約を mtDNA 関連の語で絞って読んだ。引用符と [All Fields] で厳密にした `A2_mitomice_strict` は 0 件。`A2_7731` と `A2_13997` の当たりは数字の偶然の一致がほとんど。

SOFT を取得して中身を読んだ Series（28 件）：GSE271921、GSE248509〜248512、GSE304707、GSE291762、GSE297416、GSE297418、GSE200746、GSE214740、GSE182887、GSE318902、GSE282114、GSE282116、GSE280991、GSE280785、GSE198229、GSE184064、GSE227467、GSE230677、GSE278440、GSE147547、GSE169212、GSE226884、GSE282220、GSE21855、GSE75399。

読んだが表に入れなかったもの（対象の系統でない）：GSE318902（TrnA m.5081G>A 単独、小腸上皮。タイトルに変異率 77%・81%）、GSE282114/282116（TrnE 変異、腎臓。genotype に変異率）、GSE227467/230677（メラノーマ細胞の mt.12436・mt.11944）、GSE278440・GSE147547・GSE169212（Polg 変異）、GSE184064（DdCBE、心臓の DNA）、GSE282220（CRISPR スクリーン）、GSE21855（mtBALB サイブリッド）。

### DDBJ（DDBJ Search API `https://ddbj.nig.ac.jp/search/api/entries/[type]?keywords=`、記録は `raw/ddbj_log.tsv`）
キーワード（件数）：mito-mice (0)、mito-miceDelta (0)、mitomice (0)、mtDNA deletion mouse (29)、mtDNA deletion (261)、deltamtDNA (0)、ΔmtDNA (13、すべてショウジョウバエ)、tRNALys 7731 (0)、G7731A (0)、7731G>A (0)、G13997A (0)、13997G>A (2 = PRJNA814544)、T6589C (0)、6589T>C (2 = PRJNA814544)、5024C>T (12)、C5024T (1)、heteroplasmy Mus musculus (12)、transmitochondrial (85、先頭 50 件はヒトのサイブリッド)、mtDNA mutation mouse muscle (5)、mitochondrial myopathy mouse (34)。
GEA に限定（type=gea）：mtDNA (0)、mitochondrial DNA mouse (0)、mito-mice (0)、heteroplasmy (0)。動作確認として mouse (122)、mitochondria (5、該当なし)。
DDBJ 由来（PRJDB・DRP）だけを拾う検索：bioproject「mtDNA Mus musculus」(6 中 0)、「mitochondrial DNA mutation mouse」(36 中 0)、「mitochondrial disease model mouse」(214 中 2、無関係)、「mitochondrial tRNA mouse」(51 中 1、無関係)、sra-study「mtDNA mouse」(130 中 2：DRP020248 = GSE304707 と同じ研究の写し、DRP022403 = 卵母細胞)。
→ DRA・GEA に、対象の系統の骨格筋データは見つからなかった。

### BioStudies / ArrayExpress（`https://www.ebi.ac.uk/biostudies/api/v1/search` と `/arrayexpress/search`、記録は `raw/biostudies_log.tsv`）
ArrayExpress コレクション：下のすべての検索式で 0 件（"heteroplasmy" AND "Mus musculus" AND muscle だけ 1 件 = E-GEOD-36217、無関係）。
全体（件数。当たりはすべて S-EPMC = 論文の付録）："mito-mice" (7)、"mito-miceDelta" OR "mito-miceΔ" OR "mito-mice Δ" (2)、"mtDNA deletion" AND mouse AND muscle (5)、"large-scale deletion" AND mtDNA AND mouse (1)、"7731G>A" OR "G7731A" (1)、"5024C>T" OR "C5024T" (7)、"13997G>A" OR "G13997A" (3)、"6589T>C" OR "T6589C" (0)、"tRNA-Ala" AND mitochondrial AND mouse AND heteroplasmy (0)。
注：最初に AND を付けずに複数語で検索したら OR 扱いになり 40 万件台になったので、上の式でやり直した。

### ENA（portal API `result=study`、`tax_tree(10090)`、study_title・study_description のワイルドカード。記録は `raw/ena_log.txt`）
- mito-mice / mito-mouse / mitomice：0
- mtDNA deletion / deleted mtDNA / large-scale deletion：0
- 5024 / 5024C / C5024T / tRNA-Ala / tRNAAla：6（GSE182887、GSE214740、GSE271921、MitoPerturb-Seq 3 件に対応）
- 7731 / 13997 / 6589：7（該当は PRJNA814544 = GSE198229、PRJNA1180535 = GSE280785。残りは数字の偶然の一致）
- heteroplasm：20（新しく見えたのは PRJNA1470167 = NOD・CAST・NZB ハプロタイプのヘテロプラスミー、尾の RNA-seq。病的変異ではないので対象外）
- transmitochondrial / mtDNA mutation（題）：0（大文字と小文字を区別している可能性があり、この 0 は弱い）
- 追加で DDBJ 経由で見えた PRJNA1123280（mitoDdCBE、m.5024C>T）は WGS 4 run で、発現ではない。

### 論文（Europe PMC、全文は `raw/PMC*.txt`）
- PMID 35482926 (PMC9170171)：GSE198229 の原著。月齢・性別・n・ホモプラスミーを確認。
- mito-mice の論文で発現データの accession を持つものを検索（検索式は `raw/epmc_*.json`。16 件と 5 件と 5 件）。全文に accession があったのは PMID 28710430 (GSE75399) だけで、これは C57BL/6 の初代 MEF のアレイ（mito-miceΔ は感染実験のみ）。
- PMID 35998911 (PMC9458463、mito-mice tRNA-Leu(UUR) 2748)：全文に GSE・DRA・PRJ の記載なし。
- PMC13072105（mito-mice ND6、肺）、PMC13493467（mito-miceΔ、尿のメタボローム）：発現データの accession なし。

## 3. 見つかったもの
`mtdna_mouse_datasets.tsv` を参照。役割の内訳：validation を提案 2 行（GSE198229 の COI と ND6）、auxiliary 8 行、使えない・対象外 6 行、見つからず 2 行。

## 4. 見つからなかった系統
- mito-miceΔ：発現データなし（どの組織も）。
- mito-mice tRNA-Lys 7731：発現データなし（どの組織も）。
- mito-mice COI・ND6（筑波の系統と明記されたもの）：なし。同じ変異の Wallace 研究室の系統が GSE198229（ヒラメ筋・心臓）、GSE304707（網膜、COI）、GSE280785（網膜、ND6）、GSE280991（心臓、Ant1-/- との二重）にある。
- tRNA-Ala m.5024C>T：骨格筋の発現データなし。
これは「この検索式では見つからなかった」であり、存在しないことの証明ではない。論文の付録だけに置かれたデータ、accession を書かずに登録されたデータは拾えない。

## 5. 取れなかったサイト・確認できなかった点
- CAPTCHA やブラウザ確認が出たサイトは無かった。取得に失敗した API も無い。
- DDBJ Search の旧い URL（`/search/resources/.../_search`、`/search/entries/...`）は HTML の画面を返すだけだったので、`/search/api/entries/` を使った。
- 未確認（表にもその旨を書いた）：
  1. GSE198229 の CO1 V421A・ND6 P25L が筑波の mito-mice COI・ND6 と同じ系統か、別に作られた系統か。論文の該当箇所からは決められない。
  2. GSE304707・GSE280785 の系統の由来（原著は未読）。
  3. GSE214740 の個体（クローン）ごとのヘテロプラスミーの数値。`GSE214740_GEO_metadata.csv.gz`（325 バイト）にある可能性があるが、開いていない。
  4. GSE297416 の SuperSeries の有無。
  5. PMID 41666992、41922875、41398158 は GEO の Series_pubmed_id の値をそのまま書いた（論文は未読）。
  6. GSE198229 の個体ごとの月齢は「4〜6 か月で開始、RNA-seq は 6 か月」という論文の記述まで。個体ごとの値は無い。

## 6. 作業の副作用
- `scripts/fetch_geo_soft.sh` で 28 件の SOFT を `meta/geo_soft/` に保存した。プラットフォームの欄が長いため 1 件 最大 約 33MB あり、`meta/geo_soft/` は 472M から 約 830M に増えた。
- `scripts/gds_search.py` の結果 16 個を `meta/esearch/A2_*.tsv` に、サンプル表を `meta/parsed/` に保存した。
- それ以外の書き込みは `meta/agent_A2/` の中だけ。
