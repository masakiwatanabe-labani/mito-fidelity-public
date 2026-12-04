# Phase 4 の本番の入力。analysis/p4/01_target_effects.R real から source される。**PI の指示があるまで実行しない。**
# 対比の定義は事前登録 第 1.2 版（3.2 節、6 節、9 節、11 節、17 節）と台帳（ledger/samples.tsv の group 列）による。
# 「【形式】」と書いた箇所だけ、取得したファイルの見出しに合わせて直す（列名、ID の種類）。推定・判定のコードには手を入れない。
HD <- "analysis/p4/heldout"   # pipeline/10_fetch_heldout.sh の取得先
sm <- function(gse, suffix = "") file.path(HD, sprintf("%s%s_series_matrix.txt.gz", gse, suffix))
# ---- ヒトのアレイ（GEO の処理済みの値）
# GSE43698（Agilent 8x60K、GPL13607）: 予測 2 = ミト 8（TK2 4 ＋ mtDNA 大欠失 4）対 対照 4。予測 3 = ミト 8 対 ジストロフィー（内部対比。年齢を共変量）。SUCLA2 1 例と遺伝子型不明 2 例は入れない
s <- ledger("GSE43698"); M <- human_array("GSE43698", sm("GSE43698"), "GPL13607")   # 【形式】series matrix の ID が GPL13607 の ID（Feature Number）であること
UCMD <- "Ullrich Congenital Muscular Dystrophy (non_primary)"; CMD <- "Congenital Muscular Dystrophy (non_primary)"; DMDg <- "Duchenne Muscular Dystrophy (non_primary)"
MITO8 <- c("TK2 deficiency (mtDNA depletion)", "mtDNA large deletion"); DYS <- c(UCMD, CMD, DMDg)   # 18 節の 1: ジストロフィー側は 14 例（UCMD 8、CMD 3、DMD 3）。CMD を外した 11 例は感度分析 21
two_group("GSE43698", "GSE43698_mito", M, "array", s, MITO8, "control")
s$ic <- ifelse(s$group %in% MITO8, "mito", ifelse(s$group %in% DYS, "dys", NA)); two_group("GSE43698", "GSE43698_internal", M, "array", s[!is.na(s$ic), ], "mito", "dys", age = TRUE, group_col = "ic")
two_group("GSE43698", "GSE43698_internal_noCMD", M, "array", s[!is.na(s$ic) & s$group != CMD, ], "mito", "dys", age = TRUE, group_col = "ic")   # 感度分析 21
two_group("GSE43698", "GSE43698_dystrophy", M, "array", s, DYS, "control")   # 記述（係数の一覧）
s <- ledger("GSE18715"); M <- human_array("GSE18715", sm("GSE18715"), "GPL570"); two_group("GSE18715", "GSE18715", M, "array", s, "POLG patient", "control")
s <- ledger("GSE6011"); M <- human_array("GSE6011", sm("GSE6011"), "GPL96"); two_group("GSE6011", "GSE6011_DMD", M, "array", s, "DMD", "control")
s <- ledger("GSE38417"); M <- human_array("GSE38417", sm("GSE38417"), "GPL570"); two_group("GSE38417", "GSE38417_DMD", M, "array", s, "DMD", "control")
s <- ledger("GSE109178"); M <- human_array("GSE109178", sm("GSE109178"), "GPL570"); two_group("GSE109178", "GSE109178_DMD", M, "array", s, "DMD", "CTRL")
s <- ledger("GSE1462"); M <- human_array("GSE1462", sm("GSE1462"), "GPL96"); two_group("GSE1462", "GSE1462", M, "array", s, c("A3243G-MELAS", "A3243G-PEO", "mtDNA common deletion"), "control")   # 感度分析 6（併記のみ）
# GSE42986（GPL16240、独自の CDF）: 【形式】プローブ → 遺伝子の対応をプラットフォームの表から作る。筋だけ、「Excluded」は除く。PI の確認待ち（同じ個体の重複の扱い）
# ---- ヒトの RNA-seq（著者のカウント表）
# GSE129811: 0 か月の患者 4 対 対照 8。【形式】HTSeq のカウント表の ID の種類（Ensembl か記号か）と列名 → GSM の対応
# GSE115650: FSHD 34 対 対照 9。GSE184951: DM1（運動前）11 対 対照 10（試料ごとの geneCounts）。GSE201255・GSE202745: PI の確認待ち（下）
# 例: cnt <- as.matrix(read.delim(file.path(HD, "GSE129811_AWVM29samples.HTSeq.counts.tsv.gz"), row.names = 1, check.names = FALSE)); s <- ledger("GSE129811"); colnames(cnt) <- <GSM に読み替え>
#     x <- human_counts("GSE129811", cnt, "ensembl"); two_group("GSE129811", "GSE129811_0m", x, "counts", s, "patient_0m_untreated", "control_0m_untreated")
# ---- マウスの RNA-seq（統一パイプラインで定量したもの）
# GSE221210（予測 7）: steady-state の訓練 5 対 非訓練 5。急性運動の実験の対照どうし（感度分析 15、併記のみ）
m <- read.delim("pipeline/manifests/GSE221210.tsv", stringsAsFactors = FALSE, check.names = FALSE); s <- ledger("GSE221210"); m$group <- s$group[match(m$gsm, s$gsm)]; m$sample <- m$run; cnt <- gl("GSE221210", "length_scaled"); mouse_sex("GSE221210", "GSE221210", m$run)
two_group("GSE221210", "GSE221210_steady", cnt, "counts", m, "trained (steady-state)", "untrained (steady-state)"); two_group("GSE221210", "GSE221210_acute_controls", cnt, "counts", m, "trained (acute-exercise)", "untrained (acute-exercise)")
# GSE132234（予測 6）: 筋管・導入遺伝子なしの、ピエリシジン・アンチマイシン・オリゴマイシン（各 3）対 共有の DMSO 3。1 試料 2 ランのカウントを足す
m <- read.delim("pipeline/manifests/GSE132234_main12.tsv", stringsAsFactors = FALSE, check.names = FALSE); sumruns <- function(kind) { x <- gl("GSE132234", kind)[, m$run]; t(rowsum(t(x), m$gsm))[, unique(m$gsm)] }
cnt <- sumruns("length_scaled"); arm <- m$treatment[match(colnames(cnt), m$gsm)]; ord <- c("Piericidin", "Antimycin", "Oligomycin")   # multi_arm の処理群の順は、対照のあとに出てくる順。下で明示的に並べ替える
o <- order(match(arm, c("DMSO", ord))); cnt <- cnt[, o]; arm <- arm[o]; nr <- sumruns("numreads")[, colnames(cnt)]
multi_arm("GSE132234", cnt, arm, "DMSO", list(GSE132234_3inhibitors = rep(1 / 3, 3), GSE132234_piericidin = c(1, 0, 0), GSE132234_antimycin = c(0, 1, 0), GSE132234_oligomycin = c(0, 0, 1)), numreads = nr)
# 感度分析 15: 著者のカウント表（GSE132234_mick_counts.txt.gz、kallisto、Ensembl の遺伝子 ID）。【形式】列名 → GSM の対応
# ---- タンパク質（PXD020181）: 【形式】補足の表（EMBJ-39-e105364-s004.xls）から、遺伝子記号と、患者 3 対 対照 3 の正規化した値の log2 の平均の差を analysis/p4/real/protein_log2_ratio.tsv（human_symbol, log2_ratio）に書く
