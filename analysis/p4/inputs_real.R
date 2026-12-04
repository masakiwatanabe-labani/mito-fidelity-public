# Phase 4 の本番の入力。analysis/p4/01_target_effects.R real から source される。PI の指示（2026-12-04）で実行。
# 対比の定義は事前登録 第 1.2 版（3.2 節、6 節、9 節、11 節、17 節）と台帳（ledger/samples.tsv の group 列）による。
# 列名と ID の読み替えは、取得したファイルの見出しと GEO のメタデータ（meta/parsed/）に合わせて書いた。推定・判定のコードには手を入れていない。
HD <- "analysis/p4/heldout"   # pipeline/10_fetch_heldout.sh の取得先
sm <- function(gse, suffix = "") file.path(HD, sprintf("%s%s_series_matrix.txt.gz", gse, suffix))
# ---- ヒトのアレイ（GEO の処理済みの値）
# GSE43698（Agilent 8x60K、GPL13607）: 予測 2 = ミト 8（TK2 4 ＋ mtDNA 大欠失 4）対 対照 4。予測 3 = ミト 8 対 ジストロフィー（内部対比。年齢を共変量）。SUCLA2 1 例と遺伝子型不明 2 例は入れない
s <- ledger("GSE43698"); M <- human_array("GSE43698", sm("GSE43698"), "GPL13607")   # 【形式】series matrix の ID が GPL13607 の ID（Feature Number）であること
UCMD <- "Ullrich Congenital Muscular Dystrophy (non_primary)"; CMD <- "Congenital Muscular Dystrophy (non_primary)"; DMDg <- "Duchenne Muscular Dystrophy (non_primary)"
# 性別（18.1 節）: 主解析は発現からの判定。点数 = XIST − Y 染色体の 5 遺伝子の平均、> 0.94 を女
sx <- SEX[SEX$dataset == "GSE43698", ]; sv <- function(g) { d <- sx[sx$gene == g, ]; setNames(d$value, d$sample)[s$gsm] }; s$sex_score <- sv("XIST") - rowMeans(sapply(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"), sv)); s$sex_registered <- s$sex; s$sex_expr <- ifelse(s$sex_score > 0.94, "female", "male")
write.table(s[, c("gsm", "group", "age", "sex_registered", "sex_expr", "sex_score")], file.path(OUT, "qc/GSE43698_sex_call.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); DISC <- s$gsm[s$sex_registered != s$sex_expr]; stopifnot(length(DISC) == 5); s$sex <- s$sex_expr
MITO8 <- c("TK2 deficiency (mtDNA depletion)", "mtDNA large deletion"); DYS <- c(UCMD, CMD, DMDg)   # 18 節の 1: ジストロフィー側は 14 例（UCMD 8、CMD 3、DMD 3）。CMD を外した 11 例は感度分析 21
two_group("GSE43698", "GSE43698_mito", M, "array", s, MITO8, "control")
s$ic <- ifelse(s$group %in% MITO8, "mito", ifelse(s$group %in% DYS, "dys", NA)); two_group("GSE43698", "GSE43698_internal", M, "array", s[!is.na(s$ic), ], "mito", "dys", age = TRUE, group_col = "ic")
two_group("GSE43698", "GSE43698_internal_noCMD", M, "array", s[!is.na(s$ic) & s$group != CMD, ], "mito", "dys", age = TRUE, group_col = "ic")   # 感度分析 21
sr <- s; sr$sex <- sr$sex_registered; two_group("GSE43698", "GSE43698_mito_regsex", M, "array", sr, MITO8, "control"); two_group("GSE43698", "GSE43698_internal_regsex", M, "array", sr[!is.na(sr$ic), ], "mito", "dys", age = TRUE, group_col = "ic")   # 感度分析 22
sd5 <- s[!s$gsm %in% DISC, ]; two_group("GSE43698", "GSE43698_mito_drop5", M, "array", sd5, MITO8, "control"); two_group("GSE43698", "GSE43698_internal_drop5", M, "array", sd5[!is.na(sd5$ic), ], "mito", "dys", age = TRUE, group_col = "ic")   # 感度分析 23
two_group("GSE43698", "GSE43698_internal_dropDMD1", M, "array", s[!is.na(s$ic) & s$gsm != "GSM1068575", ], "mito", "dys", age = TRUE, group_col = "ic")   # 感度分析 24
two_group("GSE43698", "GSE43698_dystrophy", M, "array", s, DYS, "control")   # 記述（係数の一覧）
s <- ledger("GSE18715"); M <- human_array("GSE18715", sm("GSE18715"), "GPL570"); two_group("GSE18715", "GSE18715", M, "array", s, "POLG patient", "control")
s <- ledger("GSE6011"); M <- human_array("GSE6011", sm("GSE6011"), "GPL96"); two_group("GSE6011", "GSE6011_DMD", M, "array", s, "DMD", "control")
s <- ledger("GSE38417"); M <- human_array("GSE38417", sm("GSE38417"), "GPL570"); two_group("GSE38417", "GSE38417_DMD", M, "array", s, "DMD", "control")
s <- ledger("GSE109178"); M <- human_array("GSE109178", sm("GSE109178"), "GPL570"); two_group("GSE109178", "GSE109178_DMD", M, "array", s, "DMD", "CTRL")
s <- ledger("GSE1462"); M <- human_array("GSE1462", sm("GSE1462"), "GPL96"); two_group("GSE1462", "GSE1462", M, "array", s, c("A3243G-MELAS", "A3243G-PEO", "mtDNA common deletion"), "control")   # 感度分析 6（併記のみ）
# GSE42986（GPL16240、独自の CDF。感度分析 6、併記のみ）: 筋だけ、「Excluded」は除く。同じ個体の重複（凍結の方法だけが違う 2 本）は個体ごとに平均（18 節の 7）。個体 = 題名の診断の部分・性別・年齢が同じもの
meta <- function(gse) { s <- read.delim(sprintf("meta/parsed/%s.samples.tsv", gse), stringsAsFactors = FALSE, quote = ""); s$description <- ifelse(grepl("description=", s$fields), sub(" [;|].*$", "", sub("^.*description=", "", s$fields)), NA); s }
s <- ledger("GSE42986"); md <- meta("GSE42986"); s$title <- md$title[match(s$gsm, md$gsm)]; s <- s[grepl("^Skeletal", s$tissue) & s$group %in% c("Mito Disease Group", "Control Group"), ]
M <- human_array("GSE42986", sm("GSE42986"), "GPL16240"); s$ind <- paste(sub("^[^_]*_[^_]*_", "", s$title), s$sex, s$age); id <- match(s$ind, unique(s$ind)); Mi <- sapply(split(s$gsm, id), function(g) rowMeans(M[, g, drop = FALSE])); colnames(Mi) <- paste0("ind", seq_len(ncol(Mi)))
si <- s[!duplicated(id), ]; si$sample <- paste0("ind", id[!duplicated(id)]); MAP <- rbind(MAP, data.frame(dataset = "GSE42986", item = c("筋の試料（除外の印のないもの）", "個体"), value = as.character(c(nrow(s), nrow(si))))); two_group("GSE42986", "GSE42986_muscle", Mi, "array", si, "Mito Disease Group", "Control Group")
# ---- ヒトの RNA-seq（著者のカウント表。18 節の 4）
# GSE129811: 0 か月の患者 4 対 対照 8。列名は GEO の description（AWVMxx_...）。行は Ensembl ID
a <- read.delim(file.path(HD, "GSE129811_AWVM29samples.HTSeq.counts.tsv.gz"), check.names = FALSE); a <- a[!grepl("^__", a$GeneID), ]; x <- as.matrix(a[, -(1:2)]); rownames(x) <- a$GeneID
s <- ledger("GSE129811"); md <- meta("GSE129811"); s$col <- md$description[match(s$gsm, md$gsm)]; stopifnot(all(s$col %in% colnames(x))); x <- x[, s$col]; colnames(x) <- s$gsm
two_group("GSE129811", "GSE129811_0m", human_counts("GSE129811", x, "ensembl"), "hcounts", s, "patient_0m_untreated", "control_0m_untreated")
# GSE115650: FSHD 34 対 対照 9。列名は GEO の題名
a <- read.csv(file.path(HD, "GSE115650_biopsy_genecounts.csv.gz"), check.names = FALSE, row.names = 1); x <- as.matrix(a); s <- ledger("GSE115650"); md <- meta("GSE115650"); s$col <- md$title[match(s$gsm, md$gsm)]; stopifnot(all(s$col %in% colnames(x))); x <- x[, s$col]; colnames(x) <- s$gsm
two_group("GSE115650", "GSE115650_FSHD", human_counts("GSE115650", x, "ensembl"), "hcounts", s, "FSHD", "control")
# GSE184951: DM1（運動前）11 対 対照 10。試料ごとの geneCounts（ID、記号、カウント）
s <- ledger("GSE184951"); s <- s[s$group %in% c("DM1_untreated", "control_untreated"), ]; fl <- list.files(file.path(HD, "GSE184951"), full.names = TRUE); rd <- lapply(s$gsm, function(g) read.delim(fl[grepl(paste0("^", g, "_"), basename(fl))], header = FALSE, stringsAsFactors = FALSE)); stopifnot(all(sapply(rd, function(d) identical(d$V1, rd[[1]]$V1))))
x <- sapply(rd, function(d) d$V3); rownames(x) <- rd[[1]]$V1; colnames(x) <- s$gsm; two_group("GSE184951", "GSE184951_DM1", human_counts("GSE184951", x, "ensembl"), "hcounts", s, "DM1_untreated", "control_untreated")
# GSE201255: 先天性 DM 対 小児の対照、DM1 対 成人の対照（18 節の 7）。列名は GEO の題名
a <- read.delim(file.path(HD, "GSE201255_raw_counts.txt.gz"), check.names = FALSE, row.names = 1); x <- as.matrix(a); s <- ledger("GSE201255"); md <- meta("GSE201255"); s$col <- md$title[match(s$gsm, md$gsm)]; stopifnot(all(s$col %in% colnames(x))); x <- x[, s$col]; colnames(x) <- s$gsm; hx <- human_counts("GSE201255", x, "ensembl")
two_group("GSE201255", "GSE201255_CDM", hx, "hcounts", s, "CDM", "PeCo"); two_group("GSE201255", "GSE201255_DM1", hx, "hcounts", s, "DM1", "AdCo")
# GSE202745: LGMD-R12 対 対照。同じ人の 3 つの筋のカウントを個体ごとに足す（18 節の 7）。列名の先頭が GEO の description。GEO に登録のない列は使わない
a <- read.delim(file.path(HD, "GSE202745_exp3105-x2-switched-RawCountsTable.txt.gz"), check.names = FALSE, quote = ""); s <- ledger("GSE202745"); md <- meta("GSE202745"); s$desc <- md$description[match(s$gsm, md$gsm)]; cn <- colnames(a); s$col <- sapply(s$desc, function(d) { k <- cn[startsWith(cn, paste0(d, "@"))]; stopifnot(length(k) == 1); k })
x <- as.matrix(a[, s$col]); rownames(x) <- a[["Gene ID"]]; s$ind <- paste(s$group, s$patient_or_animal_id); xi <- t(rowsum(t(x), s$ind)); si <- s[!duplicated(s$ind), ]; si$sample <- si$ind
MAP <- rbind(MAP, data.frame(dataset = "GSE202745", item = c("表の試料の列", "GEO の試料に対応した列", "個体"), value = as.character(c(sum(grepl("@T@", cn)), nrow(s), nrow(si))))); two_group("GSE202745", "GSE202745_LGMD", human_counts("GSE202745", xi, "ensembl"), "hcounts", si, "LGMD-R12", "control")
# ---- マウスの RNA-seq（統一パイプラインで定量したもの）
# GSE221210（予測 7）: steady-state の訓練 5 対 非訓練 5。急性運動の実験の対照どうし（感度分析 15、併記のみ）
m <- read.delim("pipeline/manifests/GSE221210.tsv", stringsAsFactors = FALSE, check.names = FALSE); s <- ledger("GSE221210"); m$group <- s$group[match(m$gsm, s$gsm)]; m$sample <- m$run; cnt <- gl("GSE221210", "length_scaled"); mouse_sex("GSE221210", "GSE221210", m$run)
two_group("GSE221210", "GSE221210_steady", cnt, "counts", m, "trained (steady-state)", "untrained (steady-state)"); two_group("GSE221210", "GSE221210_acute_controls", cnt, "counts", m, "trained (acute-exercise)", "untrained (acute-exercise)")
# GSE132234（予測 6）: 筋管・導入遺伝子なしの、ピエリシジン・アンチマイシン・オリゴマイシン（各 3）対 共有の DMSO 3。1 試料 2 ランのカウントを足す
m <- read.delim("pipeline/manifests/GSE132234_main12.tsv", stringsAsFactors = FALSE, check.names = FALSE); sumruns <- function(kind) { x <- gl("GSE132234", kind)[, m$run]; t(rowsum(t(x), m$gsm))[, unique(m$gsm)] }
cnt <- sumruns("length_scaled"); arm <- m$treatment[match(colnames(cnt), m$gsm)]; ord <- c("Piericidin", "Antimycin", "Oligomycin")   # multi_arm の処理群の順は、対照のあとに出てくる順。下で明示的に並べ替える
o <- order(match(arm, c("DMSO", ord))); cnt <- cnt[, o]; arm <- arm[o]; nr <- sumruns("numreads")[, colnames(cnt)]
multi_arm("GSE132234", cnt, arm, "DMSO", list(GSE132234_3inhibitors = rep(1 / 3, 3), GSE132234_piericidin = c(1, 0, 0), GSE132234_antimycin = c(0, 1, 0), GSE132234_oligomycin = c(0, 0, 1)), numreads = nr)
# 感度分析 15: 著者のカウント表（GSE132234_mick_counts.txt.gz、Ensembl の遺伝子 ID）。列名は GEO の題名（マニフェストの title）
a <- read.delim(file.path(HD, "GSE132234_mick_counts.txt.gz"), check.names = FALSE, quote = ""); x <- as.matrix(a[, -(1:2)]); rownames(x) <- a$Gene_ID; x <- x[grepl("^ENSMUSG", rownames(x)), ]; mm <- m[!duplicated(m$gsm), ]; stopifnot(all(mm$title %in% colnames(x))); x <- x[, mm$title]; arm2 <- mm$treatment; o <- order(match(arm2, c("DMSO", ord)))
multi_arm("GSE132234_author_counts", x[, o], arm2[o], "DMSO", list(GSE132234_3inhibitors_author_counts = rep(1 / 3, 3)))
# ---- タンパク質（PXD020181）: analysis/p4/00_protein_table.py が analysis/p4/real/protein_log2_ratio.tsv を作る
