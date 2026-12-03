# AUDIT：ミトコンドリア病 ヒト×マウス骨格筋トランスクリプトーム 公開データ台帳（Phase 0）

作成日 2026-12-02。メタデータだけを取得した（FASTQ・CEL・発現行列の中身は取得していない）。

## 結論

**G1〜G3 は成立、G4 は数え方で分かれる。研究は実行できるが、主解析は「機能クラスの一致」で組むことになり、「同一遺伝子か機能クラスか」の比較は主解析にできない。**

| 基準 | 判定 | 根拠 |
|---|---|---|
| G1 ヒトのミトコンドリア病コホート（case≥4、control≥4、行列あり）が 3 つ以上 | **成立（3 つ、余裕なし）** | GSE43698（TK2 4・mtDNA 大欠失 4 対 対照 4）、GSE129811（0 か月の患者 4 対 対照 8）、GSE18715（POLG 6 対 対照 12） |
| G2 マウス骨格筋モデルが独立な原因遺伝子で 3 つ以上 | **成立（4 遺伝子）** | Cox10（GSE224780、6 対 6）、Chchd10（GSE273310 腓腹筋 7 対 6、GSE273193 4 対 4）、Twnk（GSE199201、4 対 4）、Polg（GSE21189、5 対 5） |
| G3 非ミトコンドリア筋疾患の対照がヒト・マウス両方に 1 つ以上 | **成立** | ヒト: GSE115650（FSHD 34 対 9）、GSE184951（DM1 11 対 10）、GSE201255、GSE202745。マウス: GSE156267（mdx 4 対 4）、GSE217928（除神経 4 対 4）、GSE330085（C26 8 対 8） |
| G4 `same_gene = yes` のペア数 | **表の上では 5、両側が基準を満たすのは 1** | 下の「G4 の内訳」 |

### G4 の内訳

`pairs.tsv` で `same_gene = yes` は 5 ペア（3 遺伝子）。ただし、両側とも case≥4・control≥4 で公開の行列があるのは 1 ペアだけ。

| ヒト | マウス | ヒト側 | マウス側 | 両側とも基準内 |
|---|---|---|---|---|
| POLG（GSE18715、6 対 12） | Polg D257A（GSE21189、5 対 5） | 可 | 可 | **はい** |
| POLG（GSE18715） | Polg 誘導型・筋特異的（CRA022003、6 対 6） | 可 | 行列なし（FASTQ のみ、GSA） | いいえ |
| TWNK（GSE129811、0 か月は 2 例） | Twnk K320E（GSE199201、4 対 4） | 2 例で不足 | 可（FPKM のみ） | いいえ |
| TWNK（同上） | Deletor（PRJEB73353 6 対 6／GSE18119 3 対 4） | 2 例で不足 | 行列なし／3 例で不足 | いいえ |
| TK2（GSE43698、4 対 4） | Tk2 KO（GSE38449、3 対 3） | 可 | 3 例で不足 | いいえ |

**両側が基準を満たす同一遺伝子ペアは 1 で、3 未満。「遺伝的妥当性 vs 機能的妥当性」は主解析にできない。** 探索的な副解析（n の基準をゆるめて 3 遺伝子・5 ペア）としてなら置ける。

## 使えるデータセット

`usable = yes`（詳細と n は `datasets.tsv`）。

- **ヒト・ミト**：GSE43698、GSE129811（0 か月のみ）、GSE18715
- **ヒト・非ミト**：GSE115650、GSE184951（運動前のみ）、GSE201255、GSE202745。GSE43698 の中の UCMD 8・CMD 3・DMD 3 も同じアレイ・同じ対照で使える
- **マウス・ミト**：GSE224780（Cox10）、GSE273310 と GSE273193（Chchd10、同じモデルなので 1 つと数える）、GSE199201（Twnk K320E）、GSE21189（Polg D257A）
- **マウス・非ミト**：GSE156267（mdx）、GSE217928（除神経）、GSE330085（C26 悪液質）

`conditional`：GSE1462（対照 3）、GSE42986（原因が雑多、対照が混合）、CRA022003 と PRJEB73353（FASTQ のみ）、GSE18119（3 対 4）、GSE38449（3 対 3）、GSE77821/77822（色数の記載が食い違う）、GSE127929、GSE201133、GSE226898、GitHub の統合行列。

`no`：EGAS00001004647（申請制）、GSE273192（心臓）、GSE21961（脳）、GSE222921（線維芽細胞）、GSE140261（GSE115650 と同一個体）、GSE175861（対照 1）。

## 事前情報との照合

### ヒト

| ID | 事前情報 | 確認した結果 | 根拠 |
|---|---|---|---|
| GSE1462 | 患者 12、対照数が不明 | **対照は 3**（Normal subject 1〜3）。患者 12 は一致。性別・年齢・筋の種類は GEO に項目なし | Sample_title、Series_summary |
| GSE43698 | TK2 4、大欠失 4、対照 4。1 色か 2 色か不明 | **1 色（Cy3、channel_count = 1）**。共通リファレンスではない。TK2 4（P1〜P4）、大欠失 4（P5〜P8）、対照 4 は一致。ほかに SUCLA2 1（P10、GEO では「mtDNA depletion」）、遺伝子型不明 2、UCMD 8、CMD 3、DMD 3 で計 29 | label_ch1、description、PMID 24484525 Table 1・Methods |
| GSE129811 | 未投与の対照があるか、遺伝子型が取れるか不明 | **未投与の対照は 8 例ある**（0 か月、treatment: control）。**遺伝子型はサンプルごとに取れる**（TWNK: Patient2・3、単一欠失: Patient1・4・5）。ただし Patient1 は 0 か月がなく、0 か月の患者は 4（TWNK 2、欠失 2） | characteristics、Readme_PatientControlMatching.txt |
| GSE42986 | accession 自体が未確認 | **実在し、内容も一致**（Zhang 2013、PMID 23894440）。筋 29・線維芽細胞 24。解析群は筋でミト 13・対照 10・除外 6 サンプル。記述・性別・年齢で数えると個体はミト 12・対照 8（原著本文の「12 対 8」と合う） | characteristics（informatic analysis group）、原著 Results |
| Hathazi 2020 | RNA-seq の登録先が不明 | **EGA（EGAS00001004647）、申請制**。公開の行列はない | 原著 Data availability |

### マウス

| ID | 事前情報 | 確認した結果 | 根拠 |
|---|---|---|---|
| GSE224780 | オス、200 日齢、筋 n=6/群 | 筋 12（6 対 6）・肝 12（6 対 6）・視床下部 8（4 対 4）、すべて 200 日齢。**筋と肝はオス 3・メス 3 ずつで、オスだけではない**（視床下部はオスのみ）。原著は「特記なければオスのみ」と書いており食い違う。筋はふくらはぎ（腓腹筋＋ヒラメ筋） | characteristics（tissue, Sex, age (d)）、PMID 37222423 Methods |
| GSE273193 | Dele1 の群構成が不明 | 4 遺伝子型 × 4：G58R; Dele1+、G58R; Dele1 KO、WT; Dele1+、WT; Dele1 KO | characteristics（genotype） |
| GSE273310 | 組織別・性別・Dele1 別の n が不明 | 腓腹筋 24（G58R;Dele1+ 7、G58R;Dele1-/- 5、WT;Dele1+ 6、WT;Dele1-/- 6）、前脛骨筋 16（各 4）、心臓 24（各 6）。**性別は GEO に項目がない** | characteristics（tissue, genotype） |
| GSE273192 | 心臓であることを確認 | **心臓（P56）。除外** | characteristics（tissue: heart） |
| Bond 2025 | accession が不明 | **GSA の CRA022003**（GEO ではない）。前脛骨筋、図の n は 6/群。生データのみ | 原著 Data availability、Methods |
| Pradhan 2025 | accession が不明 | bulk は **ENA の PRJEB73353**。大腿四頭筋 WT 6・Deletor 6、外眼筋 WT 6・Deletor 5。FASTQ のみ。**snRNA-seq の登録先は記載がない** | 原著 Data Availability、ENA filereport |
| GSE21961 | 組織が筋か要確認 | **筋ではない（小脳 8・海馬 8）。除外**。Deletor の骨格筋のアレイは **GSE18119**（大腿四頭筋、Deletor 3・WT 4） | characteristics（tissue type） |
| K320E-Twinkle | accession が不明 | **GSE199201**。24 か月齢の前脛骨筋、4 対 4。FPKM のみ | 原著本文、GEO |

### 対照と追加探索

- **Zhong 2024 の 6 シリーズ**はすべて実在。GSE115650 と GSE140261 は同じ人の初回と 1 年後で、対照 8 例は同じ ID。GSE175861 は対照が 1 例。
- **GitHub**：リポジトリは `Hirriririir/MyoSpectrum` に改名されている（旧 URL は転送される）。統合カウント行列あり：`Integration data/All_muscle_L_raw.csv`（51.6 MB）と `All_muscle_L_combatseq.csv`（51.6 MB）。中身は取得していない。
- **追加探索（ヒト）**：検索 2 本（26 件と 12 件、一部重複）。指定になかった筋生検のデータは **GSE18715（POLG 患者 6・対照 12）** の 1 件。これがないと G1 は成立しない。
- **追加探索（マウス）**：指示にはなかったが、G2・G4 に関わるので GSE18119（Deletor 筋）、GSE38449（Tk2 KO）、GSE21189（Polg D257A）、GSE77821/77822（Pus1 KO）を台帳に入れた。
- **マウスの対照で候補から外したもの**：GSE268313（単離細胞）、GSE253469（各群 3）、GSE271312（FPKM のみ）、GSE275001（各群 3）。

## 落とし穴の確認

- **同一個体の重複**：GSE129811（13 人から 29 サンプル）、GSE42986（FlashFrozen と Isopentane）、GSE115650 と GSE140261、GSE184951（運動の前後）、GSE202745（1 人から 3 筋）。マウスでは GSE224780・GSE273310・PRJEB73353 が複数組織で、個体 ID がなく同一個体かは確かめられない。SuperSeries は GSE77823（Pus1）だけ。
- **対照の性質**：年齢が合っていないのは GSE43698（対照 1〜13 歳、欠失 5〜30 歳）と GSE42986（健常成人 3＋小児の他疾患 5）。GSE18715 の対照は健常かどうか書かれていない。
- **2 色アレイ**：共通リファレンス設計のものはなかった。GSE77821/77822 だけ記載が食い違う（overall_design は two-color、channel_count は 1）。
- **筋の種類**：ヒトで分かるのは GSE129811・GSE184951（外側広筋）、GSE201255、GSE202745。GSE1462・GSE18715・GSE42986 は不明、GSE43698 は大腿四頭筋か三角筋でサンプルごとには不明。マウスはふくらはぎ・腓腹筋・前脛骨筋・大腿四頭筋が混ざる。

## 未解決事項

1. **単一 mtDNA 大欠失の機能クラス**。`pairs.tsv` では「mtDNA維持」に入れたが、これは私の判断。欠失で tRNA が失われる点を取れば「mt-tRNA・翻訳」にもなる。分類を固定する前に決めてほしい（同クラスのペア数が 15 から変わる）。
2. **G1 の余裕のなさ**。GSE43698 は TK2 と欠失を分けると各 4、GSE129811 は 0 か月が 4（遺伝子型は 2+2）。1 サンプルでも品質で落ちると基準を割る。
3. **GSE18715 の出典**。GEO に論文の登録がなく、対照の性質・筋の種類・変異が未確認。
4. **GSE1462 の原著**（PMID 15728662）は Europe PMC に全文がなく、抄録だけで確認した。GSE129811 に登録された PMID 31523008 は Forsström 2019 で、ナイアシンの論文（PMID 32640244）も全文は取れていない。
5. **Bond 2025**。原著の Methods は ArrayExpress、Data availability は GSA（CRA022003）と書いており食い違う。GSA のメタデータは取っていない。
6. **Pradhan 2025 の snRNA-seq** の登録先が分からない。
7. **Hathazi 2020** の RNA-seq は n の記載が本文（6）とサンプルコードの列挙（5）で合わない。
8. **GSE224780 の性別**（GEO は混在、原著はオスのみ）。
9. **発現行列の中身は見ていない**。「行列あり」はファイルがあることまでの確認。GSE273310 は ANCOVA で調整した値、GSE199201 は FPKM だけ。
10. **年齢のずれ**。ヒトの TK2 は 2〜3 歳、マウスは P11〜24 か月齢まで広い。

## 取得方法の記録

- GEOquery も GEOparse も環境になかったので、GEO の SOFT（`acc.cgi?targ=all&form=text&view=brief`、データ表なし）を curl で取り、標準ライブラリで読んだ。値は同じ GEO のフィールド。
- 検索は E-utilities（db=gds、0.5 秒間隔）。検索式と結果は `meta/esearch/`。
- 論文は Europe PMC REST の全文 XML（`meta/epmc/`）。全文がなかったのは PMID 15728662、31523008、32640244、20656789。`meta/epmc/pirinen2020.*` というファイル名の中身は Forsström 2019（PMID 31523008）。
- 手順は `scripts/` にある。`build_ledger.py` → `build_datasets_pairs.py` で台帳を作り直せる。`ledger/dataset_counts.tsv` は群ごとの数の確認用。
