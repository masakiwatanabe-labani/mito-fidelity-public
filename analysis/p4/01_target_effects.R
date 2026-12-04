# Phase 4（事前登録 第 1.2 版）: 対象データ（取り置きデータ）の品質確認と、対比の効果の推定。
# 推定は 5.1 節どおり: RNA-seq は filterByExpr（既定値）→ TMM → voom → lmFit → eBayes。アレイは GEO の処理済みの値 → lmFit → eBayes。
# ヒトの遺伝子は、記号を現行の記号に直し（13 節）、1 対 1 のオルソログでマウスの Ensembl ID に対応させてから当てる。
# 使い方: Rscript analysis/p4/01_target_effects.R dry    … 代役（すでに見た推定用・分散の借り先のデータ）で通しの確認。取り置きデータは読まない
#         Rscript analysis/p4/01_target_effects.R real   … Phase 4 の本番（取り置きデータを読む。PI の指示のあとに 1 回だけ）
# 出力: analysis/p4/<mode>/effects/<tag>/{fit.tsv, E.tsv.gz, W.tsv.gz, X.tsv}、analysis/p4/<mode>/qc/sample_qc.tsv、qc/sex_genes.tsv、qc/mapping.tsv
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(edgeR); library(limma)}); set.seed(20261271)
MODE <- commandArgs(TRUE)[1]; stopifnot(MODE %in% c("dry", "real")); OUT <- file.path("analysis/p4", MODE); dir.create(file.path(OUT, "qc"), recursive = TRUE, showWarnings = FALSE)
QC <- NULL; SEX <- NULL; MAP <- NULL
# ---------------- 遺伝子の対応
UT <- read.delim("analysis/genes/universe.tsv", stringsAsFactors = FALSE); H2M <- setNames(UT$ens[UT$human_ens != ""], UT$human_ens[UT$human_ens != ""])   # ヒトの Ensembl ID → マウス（1 対 1 のオルソログだけ）
HG <- read.delim("meta/gene_sets/modules/hgnc_complete_set.txt", stringsAsFactors = FALSE, quote = ""); HG <- HG[HG$status == "Approved", ]
uniq_tab <- function(col) { s <- strsplit(HG[[col]], "|", fixed = TRUE); d <- data.frame(a = trimws(gsub('"', "", unlist(s))), sym = rep(HG$symbol, lengths(s)), stringsAsFactors = FALSE); d <- unique(d[d$a != "", ]); n <- table(d$a); d <- d[d$a %in% names(n)[n == 1], ]; setNames(d$sym, d$a) }
H_PREV <- uniq_tab("prev_symbol"); H_ALIAS <- uniq_tab("alias_symbol"); SYM2ENS <- setNames(HG$ensembl_gene_id, HG$symbol)
fix_symbol <- function(s) { r <- ifelse(s %in% HG$symbol, s, ifelse(s %in% names(H_PREV), H_PREV[s], ifelse(s %in% names(H_ALIAS), H_ALIAS[s], NA))); unname(r) }   # 承認記号 → 旧記号（1 つだけ）→ 別名（1 つだけ）
human_to_mouse <- function(id, type) { ens <- if (type == "ensembl") sub("\\..*$", "", id) else unname(SYM2ENS[fix_symbol(id)]); unname(H2M[ens]) }
collapse_max_mean <- function(E, gene) { ok <- !is.na(gene) & gene != ""; E <- E[ok, , drop = FALSE]; gene <- gene[ok]; o <- order(gene, -rowMeans(E, na.rm = TRUE)); E <- E[o, , drop = FALSE]; gene <- gene[o]; k <- !duplicated(gene); E <- E[k, , drop = FALSE]; rownames(E) <- gene[k]; E }   # 遺伝子ごとに平均発現が最大の行（プローブ）を 1 つ
# ---------------- 出力と品質の記録
out <- function(tag, E, W, X, contrast, strata, fit) {
  d <- file.path(OUT, "effects", tag); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  if (sum(contrast != 0) > 1) { f2 <- eBayes(contrasts.fit(fit, matrix(contrast, ncol = 1))); cf <- as.vector(f2$coefficients); un <- as.vector(f2$stdev.unscaled); s2 <- f2$s2.post; df <- f2$df.total } else { j <- which(contrast != 0); cf <- fit$coefficients[, j] * contrast[j]; un <- fit$stdev.unscaled[, j] * abs(contrast[j]); s2 <- fit$s2.post; df <- fit$df.total }
  res <- data.frame(ens = rownames(E), effect = cf, var = un^2 * s2, df = df, AveExpr = rowMeans(E)); res$se <- sqrt(res$var); write.table(res, file.path(d, "fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  gz <- gzfile(file.path(d, "E.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), round(E, 5), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  gz <- gzfile(file.path(d, "W.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), signif(W, 6), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  con <- file(file.path(d, "X.tsv"), "w"); writeLines(paste0("# contrast: ", paste(contrast, collapse = ",")), con); write.table(data.frame(sample = colnames(E), strata = strata, X, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat(sprintf("%-34s samples %2d genes %5d  median se %.3f  df %.1f\n", tag, ncol(E), nrow(E), median(res$se), median(df)))
}
qc <- function(dataset, tag, E, group, reads = NA, det1 = NA, det10 = NA, sex_reg = NA, sex_data = NA, w = NA) {
  cc <- cor(E, method = "spearman"); diag(cc) <- NA; same <- outer(group, group, "==")
  QC <<- rbind(QC, data.frame(dataset = dataset, contrast = tag, sample = colnames(E), group = group, sex_registered = sex_reg, sex_from_data = sex_data, assigned_reads = reads, genes_detected_count_ge1 = det1, genes_detected_count_ge10 = det10, genes_used = nrow(E),
    median_cor_all = round(apply(cc, 1, median, na.rm = TRUE), 4), median_cor_same_group = round(sapply(1:ncol(cc), function(i) median(cc[i, same[i, ] & !is.na(cc[i, ])])), 4), median_cor_other_group = round(sapply(1:ncol(cc), function(i) if (any(!same[i, ])) median(cc[i, !same[i, ]]) else NA), 4), mean_weight = w))
}
# 計画行列: 群（ctrl, case）＋共変量。性別は両方の性別が登録されているときだけ（5.1 節）。年齢は予測 3 の内部対比だけ（6 節、1 次）。取り直しの層は 群 × 性別
design2 <- function(cond, sex = NULL, age = NULL) {
  df <- data.frame(cond = factor(cond, levels = c("ctrl", "case"))); f <- "~ cond"; st <- cond
  if (!is.null(sex) && !any(is.na(sex)) && length(unique(sex)) > 1) { df$sex <- factor(sex); f <- paste(f, "+ sex"); st <- paste(st, sex) }
  if (!is.null(age)) { stopifnot(!any(is.na(age))); df$age <- as.numeric(age); f <- paste(f, "+ age") }
  X <- model.matrix(as.formula(f), df); list(X = X, contrast = as.numeric(colnames(X) == "condcase"), strata = st)
}
# ---------------- 推定
rnaseq <- function(dataset, tag, cnt, group, X, contrast, strata, sex_reg = NA, sex_data = NA, numreads = cnt) {
  y <- DGEList(cnt); keep <- filterByExpr(y, group = group, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  v <- voom(y, X); fit <- eBayes(lmFit(v, X)); out(tag, v$E, v$weights, X, contrast, strata, fit)
  qc(dataset, tag, v$E, group, round(colSums(numreads)), colSums(numreads >= 1), colSums(numreads >= 10), sex_reg, sex_data, signif(colMeans(v$weights), 4)); invisible(v)
}
arrayfit <- function(dataset, tag, E, group, X, contrast, strata, sex_reg = NA, sex_data = NA) {
  E <- E[rowSums(is.na(E)) == 0, , drop = FALSE]; fit <- eBayes(lmFit(E, X)); W <- matrix(1, nrow(E), ncol(E), dimnames = dimnames(E)); out(tag, E, W, X, contrast, strata, fit); qc(dataset, tag, E, group, sex_reg = sex_reg, sex_data = sex_data)
}
# カウント表が整数でないとき（18 節の 4）: log2(値 + 1)、全試料で 0 の遺伝子だけ除く、lmFit → eBayes(trend = TRUE)。重みは 1
trendfit <- function(dataset, tag, x, group, X, contrast, strata, sex_reg = NA) {
  MAP <<- rbind(MAP, data.frame(dataset = tag, item = "カウント表が整数でないので、log2(値 + 1) と limma の trend で処理した（18 節の 4）", value = "TRUE"))
  x <- x[rowSums(x > 0) > 0, , drop = FALSE]; E <- log2(x + 1); fit <- eBayes(lmFit(E, X), trend = TRUE); W <- matrix(1, nrow(E), ncol(E), dimnames = dimnames(E)); out(tag, E, W, X, contrast, strata, fit)
  qc(dataset, tag, E, group, round(colSums(x)), colSums(x >= 1), colSums(x >= 10), sex_reg = sex_reg)
}
# ---------------- 入力の読み込み（形式ごと）
read_series_matrix <- function(f) { l <- readLines(gzfile(f)); b <- grep("^!series_matrix_table_begin", l); e <- grep("^!series_matrix_table_end", l); m <- read.delim(text = l[(b + 1):(e - 1)], check.names = FALSE, stringsAsFactors = FALSE, quote = "\""); x <- as.matrix(m[, -1]); rownames(x) <- m[[1]]; mode(x) <- "numeric"; x }
# 処理済みの値が対数でないときだけ log2 に直す（GEO2R と同じ判定。値を見る前に決めた規則）: 99% 点 > 100、または（最大 − 最小 > 50 かつ 25% 点 > 0）なら対数でないとみなし、0 以下を欠測にして log2
log2_if_needed <- function(x, tag) { q <- quantile(x, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE); lin <- (q[5] > 100) || (q[6] - q[1] > 50 && q[2] > 0); MAP <<- rbind(MAP, data.frame(dataset = tag, item = "log2 に直したか", value = as.character(lin))); if (lin) { x[x <= 0] <- NA; x <- log2(x) }; x }
probe_symbols <- function(gpl) {   # プローブ → ヒトの遺伝子記号（1 つの遺伝子だけに対応するプローブ）
  if (gpl %in% c("GPL570", "GPL96")) { pk <- c(GPL570 = "hgu133plus2.db", GPL96 = "hgu133a.db")[[gpl]]; suppressMessages(library(pk, character.only = TRUE)); a <- suppressMessages(AnnotationDbi::select(get(pk), keys = AnnotationDbi::keys(get(pk)), columns = "SYMBOL")); a <- a[!is.na(a$SYMBOL), ]; n <- table(a$PROBEID); a <- a[a$PROBEID %in% names(n)[n == 1], ]; setNames(a$SYMBOL, a$PROBEID)
  } else if (gpl == "GPL16240") { suppressMessages(library(org.Hs.eg.db)); a <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = AnnotationDbi::keys(org.Hs.eg.db), columns = "SYMBOL")); a <- a[!is.na(a$SYMBOL), ]; setNames(a$SYMBOL, paste0(a$ENTREZID, "_at"))   # 独自の CDF（ID は Entrez の遺伝子 ID ＋ "_at"）
  } else if (gpl == "GPL13607") { l <- readLines("meta/platforms/GPL13607.full.txt"); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l); a <- read.delim(text = l[(b + 1):(e - 1)], stringsAsFactors = FALSE, quote = ""); a <- a[a$ControlType == 0 & a$GeneName != "", ]; setNames(a$GeneName, as.character(a$ID))
  } else stop("注釈のないプラットフォーム: ", gpl)
}
SEXG_H <- c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"); SEXG_M <- c(Xist = "ENSMUSG00000086503", Ddx3y = "ENSMUSG00000069045", Eif2s3y = "ENSMUSG00000069049", Kdm5d = "ENSMUSG00000056673", Uty = "ENSMUSG00000068457")
sex_rows <- function(dataset, M, ids, unit) for (g in names(ids)) if (ids[[g]] %in% rownames(M)) SEX <<- rbind(SEX, data.frame(dataset = dataset, gene = g, unit = unit, sample = colnames(M), value = signif(M[ids[[g]], ], 4)))
# ヒトのアレイ（GEO の series matrix）。戻り値: マウスの Ensembl ID を行名にした log2 の行列
human_array <- function(dataset, file, gpl) {
  x <- log2_if_needed(read_series_matrix(file), dataset); ps <- probe_symbols(gpl); sym <- unname(ps[rownames(x)]); fs <- fix_symbol(sym)
  hs <- collapse_max_mean(x, fs); sex_rows(dataset, hs, setNames(as.list(SEXG_H), SEXG_H), "log2 intensity")
  E <- collapse_max_mean(x, human_to_mouse(sym, "symbol"))
  MAP <<- rbind(MAP, data.frame(dataset = dataset, item = c("プローブ", "記号が付くプローブ", "現行の記号に直せたプローブ", "ヒトの遺伝子", "1 対 1 のオルソログがある遺伝子", "解析に使う集合のうち測られている遺伝子"), value = as.character(c(nrow(x), sum(!is.na(sym)), sum(!is.na(fs)), nrow(hs), nrow(E), sum(rownames(E) %in% UT$ens[UT$universe == "True"]))))); E
}
# ヒトの RNA-seq のカウント表（行名はヒトの Ensembl ID か記号）。戻り値: マウスの Ensembl ID を行名にしたカウント
human_counts <- function(dataset, cnt, idtype) {
  hid <- if (idtype == "ensembl") sub("\\..*$", "", rownames(cnt)) else fix_symbol(rownames(cnt)); m <- human_to_mouse(rownames(cnt), idtype)
  cpm1 <- t(t(cnt) / colSums(cnt)) * 1e6; rownames(cpm1) <- if (idtype == "ensembl") unname(setNames(HG$symbol, HG$ensembl_gene_id)[hid]) else hid; sex_rows(dataset, cpm1[!is.na(rownames(cpm1)) & !duplicated(rownames(cpm1)), , drop = FALSE], setNames(as.list(SEXG_H), SEXG_H), "CPM")
  k <- !is.na(m) & !duplicated(m); x <- cnt[k, , drop = FALSE]; rownames(x) <- m[k]
  MAP <<- rbind(MAP, data.frame(dataset = dataset, item = c("カウント表の行", "1 対 1 のオルソログがある遺伝子", "解析に使う集合のうち表にある遺伝子"), value = as.character(c(nrow(cnt), nrow(x), sum(rownames(x) %in% UT$ens[UT$universe == "True"]))))); x
}
gl <- function(f, kind) { m <- read.delim(sprintf("pipeline/gene_level/%s_gene_%s.tsv", f, kind), check.names = FALSE); x <- as.matrix(m[, -(1:2)]); rownames(x) <- sub("\\..*$", "", m$gene_id); x }
mouse_sex <- function(dataset, f, cols) { tpm <- gl(f, "tpm")[, cols, drop = FALSE]; sex_rows(dataset, tpm, as.list(SEXG_M), "TPM") }
# 2 群の対比（アレイ・カウントのどちらでも）
two_group <- function(dataset, tag, M, kind, S, case, ctrl, use_sex = TRUE, age = FALSE, group_col = "group") {
  s <- S[S[[group_col]] %in% c(case, ctrl), ]; stopifnot(all(s$sample %in% colnames(M))); cond <- ifelse(s[[group_col]] %in% case, "case", "ctrl"); sex <- if (use_sex && "sex" %in% names(s)) ifelse(s$sex %in% c("male", "female"), s$sex, NA) else NULL
  if (age && any(is.na(s$age_years))) { MAP <<- rbind(MAP, data.frame(dataset = tag, item = "年齢が欠けている試料があるので、年齢を共変量から外した（18 節の 2）。欠けている試料の数", value = as.character(sum(is.na(s$age_years))))); age <- FALSE }
  d <- design2(cond, sex, if (age) s$age_years else NULL); x <- M[, s$sample, drop = FALSE]; sr <- if (is.null(sex)) NA else sex
  if (kind == "array") arrayfit(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
  else if (kind == "counts" || isTRUE(all.equal(x, round(x), check.attributes = FALSE))) rnaseq(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
  else trendfit(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
}
# 複数の処理群が対照を共有する対比（予測 6）。tags: 名前つきの対比ベクトル（処理群の順）。遺伝子の採否は全群を group にして 1 回
multi_arm <- function(dataset, cnt, arm, ctrl_name, tags, numreads = cnt) {
  st <- factor(arm, levels = c(ctrl_name, setdiff(unique(arm), ctrl_name))); X <- model.matrix(~ st); k <- nlevels(st) - 1; colnames(X) <- c("(Intercept)", levels(st)[-1])
  y <- DGEList(cnt); keep <- filterByExpr(y, group = as.character(st), min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM"); v <- voom(y, X); fit <- eBayes(lmFit(v, X))
  for (t in names(tags)) out(t, v$E, v$weights, X, c(0, tags[[t]]), as.character(st), fit)
  qc(dataset, names(tags)[1], v$E, as.character(st), round(colSums(numreads)), colSums(numreads >= 1), colSums(numreads >= 10), w = signif(colMeans(v$weights), 4))
}
ledger <- function(gse) { S <- read.delim("ledger/samples.tsv", stringsAsFactors = FALSE, quote = ""); s <- S[S$gse == gse, ]; s$sample <- s$gsm; s$age_years <- suppressWarnings(as.numeric(sub("^\\s*([0-9.]+).*$", "\\1", s$age))) / ifelse(grepl("month", s$age), 12, 1); s }
# =====================================================================================================
if (MODE == "dry") {
  # 代役。どれも、すでに発現値を見たデータ（推定用のマウスのデータと、分散の借り先）。群は代役用に作ったもので、結果に意味はない。コードが最後まで通ることだけを確かめる。
  par <- function(f) { s <- read.delim(f, stringsAsFactors = FALSE, quote = ""); s$sample <- s$gsm; s }
  # ヒトのアレイ GPL570 の代役: GSE47881（運動前の 45 本）。年齢で 2 群（40 歳以上 対 未満）
  s <- par("meta/parsed/GSE47881.samples.tsv"); s <- s[grepl("pre-training", s$title), ]; s$age_years <- as.numeric(sub(".*age: ([0-9.]+).*", "\\1", s$fields)); s$group <- ifelse(s$age_years >= 40, "old", "young"); M <- human_array("STANDIN_GPL570", "sim/variance_sources/GSE47881_series_matrix.txt.gz", "GPL570")
  two_group("STANDIN_GPL570", "standin_hm_A", M, "array", s, "old", "young"); two_group("STANDIN_GPL570", "standin_dmd_A", M, "array", s[seq(1, nrow(s), 2), ], "old", "young")
  # ヒトのアレイ GPL96 の代役: GSE9676（1 回目のスキャンの 30 本）。高齢 対 若年、性別を共変量。内部対比の代役は 女 対 男 で年齢を共変量
  s <- par("meta/parsed/GSE9676.samples.tsv"); s <- s[s$gpl == "GPL96" & grepl("before antibody enrichment scan 1", s$title), ]; s$sex <- ifelse(grepl("^Female", s$title), "female", "male"); s$age_years <- as.numeric(sub("^\\S+ ([0-9.]+) yr.*", "\\1", s$title)); s$group <- ifelse(s$age_years >= 50, "old", "young"); s$sexgroup <- s$sex
  M <- human_array("STANDIN_GPL96", "sim/variance_sources/GSE9676-GPL96_series_matrix.txt.gz", "GPL96"); s <- s[s$sample %in% colnames(M), ]
  two_group("STANDIN_GPL96", "standin_hm_B", M, "array", s, "old", "young"); two_group("STANDIN_GPL96", "standin_dmd_B", M, "array", s[seq(1, nrow(s), 2), ], "old", "young"); two_group("STANDIN_GPL96", "standin_ic", M, "array", s, "female", "male", use_sex = FALSE, age = TRUE, group_col = "sexgroup"); two_group("STANDIN_GPL96", "standin_ic_sub", M, "array", s[-(1:3), ], "female", "male", use_sex = FALSE, age = TRUE, group_col = "sexgroup")   # 感度分析 21 の代役
  s2 <- s; s2$age_years[2] <- NA; two_group("STANDIN_GPL96", "standin_ic_ageNA", M, "array", s2, "female", "male", use_sex = FALSE, age = TRUE, group_col = "sexgroup")   # 年齢が欠けたときの規則の確認
  # GPL13607（Agilent）は代役のデータがない。注釈の対応だけ確かめる
  ps <- probe_symbols("GPL13607"); m <- human_to_mouse(unname(ps), "symbol"); MAP <- rbind(MAP, data.frame(dataset = "GPL13607（注釈だけ）", item = c("対照でないプローブ", "現行の記号に直せたプローブ", "1 対 1 のオルソログがある遺伝子", "解析に使う集合のうち載っている遺伝子"), value = as.character(c(length(ps), sum(!is.na(fix_symbol(unname(ps)))), length(unique(na.omit(m))), sum(unique(na.omit(m)) %in% UT$ens[UT$universe == "True"])))))
  # ヒトの RNA-seq のカウント表の代役: マウスの CRA022003 のカウントの行名をヒトの Ensembl ID に付け替えたもの（対応の処理を通す）
  D <- read.delim("analysis/design.tsv", stringsAsFactors = FALSE); x <- D[D$dataset == "CRA022003", ]; cnt <- gl("CRA022003", "numreads")[, x$column]; M2H <- setNames(names(H2M), H2M); k <- rownames(cnt) %in% names(M2H); hc <- cnt[k, ]; rownames(hc) <- M2H[rownames(cnt)[k]]
  hm <- human_counts("STANDIN_human_counts", hc, "ensembl"); two_group("STANDIN_human_counts", "standin_hm_C", hm, "hcounts", data.frame(sample = x$column, group = x$condition, stringsAsFactors = FALSE), "case", "ctrl"); two_group("STANDIN_human_counts", "standin_nonint", hm * 0.7, "hcounts", data.frame(sample = x$column, group = x$condition, stringsAsFactors = FALSE), "case", "ctrl")   # 整数でないカウント表の規則の確認
  # 運動の代役: PRJEB73353（6 対 6）。筋管の代役: GSE198229 の 3 系統（ANT1 欠損を除く）対 共有の対照
  x <- D[D$dataset == "PRJEB73353", ]; cnt <- gl("PRJEB73353", "numreads")[, x$column]; mouse_sex("STANDIN_exercise", "PRJEB73353", x$column); two_group("STANDIN_exercise", "standin_exercise", cnt, "counts", data.frame(sample = x$column, group = x$condition, stringsAsFactors = FALSE), "case", "ctrl")
  m <- read.delim("pipeline/manifests/GSE198229_trimmed.tsv", stringsAsFactors = FALSE, check.names = FALSE); m <- m[m$strain != "ANT1-/-", ]; cnt <- gl("GSE198229_trimmed", "length_scaled")[, m$run]; arms <- setdiff(unique(m$strain), "B6 control")
  multi_arm("STANDIN_myotube", cnt, m$strain, "B6 control", c(list(standin_myotube = rep(1 / 3, 3)), setNames(lapply(1:3, function(i) as.numeric(1:3 == i)), paste0("standin_myotube_arm", 1:3))), numreads = gl("GSE198229_trimmed", "numreads")[, m$run])
} else {
  # ===== 本番（取り置きデータ）。入力の場所と列名の読み替えは analysis/p4/inputs_real.R にまとめる（Phase 4 で、入力の形式に合わせてここだけ書く）
  source("analysis/p4/inputs_real.R")
}
write.table(QC, file.path(OUT, "qc/sample_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); if (!is.null(SEX)) write.table(SEX, file.path(OUT, "qc/sex_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(MAP, file.path(OUT, "qc/mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(MAP, row.names = FALSE); cat("\n試料ごとの品質: ", file.path(OUT, "qc/sample_qc.tsv"), "\n")
print(aggregate(cbind(median_cor_same_group, median_cor_other_group) ~ dataset + contrast, QC, function(v) round(median(v, na.rm = TRUE), 3)), row.names = FALSE)
