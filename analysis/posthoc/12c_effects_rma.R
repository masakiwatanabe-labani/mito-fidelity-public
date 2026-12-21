# POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4), section 12-4: version C.
# The 23 arrays of the contrast GSE109178_DMD (17 DMD, 6 controls; 22 of them are the same arrays as GSE38417) are processed once from
# the raw data by RMA (affy::justRMA, standard CDF hgu133plus2cdf; normalisation over these 23 arrays only) and then treated as in the
# main analysis: probe sets to genes, two_group(..., "array", s, "DMD", "CTRL"). The contrast is named GSE109178_DMD_rma.
# analysis/p4/01_target_effects.R cannot be sourced without running the production analysis, so the functions needed are copied below
# (lines of the original given at each block). Differences from the original: 12c_diff_from_target_effects.txt (the output directory,
# and a second version of human_array that takes the matrix directly).
# Check of the procedure, done first: the copied functions, given the series matrix of GSE109178, must reproduce the frozen effects of
# GSE109178_DMD (analysis/p4/real/effects/) to four decimals; otherwise the script stops before RMA.
# Usage (from the repository root): Rscript analysis/posthoc/12c_effects_rma.R
# Output: 12c_procedure_check.tsv, 12c_effects/GSE109178_DMD_rma/{fit.tsv, X.tsv, E.tsv.gz, W.tsv.gz}, 12c_effects/mapping.tsv,
#         12_raw/GSE109178_rma23.tsv.gz (RMA values of the 23 arrays, not committed)
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(limma); library(affy)}); set.seed(20261271)
PH <- "analysis/posthoc"; OUT <- PH; QC <- NULL; SEX <- NULL; MAP <- NULL
# ====================================================================== copies from analysis/p4/01_target_effects.R
# ---- original lines 10-17: gene mapping
# ---------------- 遺伝子の対応
UT <- read.delim("analysis/genes/universe.tsv", stringsAsFactors = FALSE); H2M <- setNames(UT$ens[UT$human_ens != ""], UT$human_ens[UT$human_ens != ""])   # ヒトの Ensembl ID → マウス（1 対 1 のオルソログだけ）
HG <- read.delim("meta/gene_sets/modules/hgnc_complete_set.txt", stringsAsFactors = FALSE, quote = ""); HG <- HG[HG$status == "Approved", ]
uniq_tab <- function(col) { s <- strsplit(HG[[col]], "|", fixed = TRUE); d <- data.frame(a = trimws(gsub('"', "", unlist(s))), sym = rep(HG$symbol, lengths(s)), stringsAsFactors = FALSE); d <- unique(d[d$a != "", ]); n <- table(d$a); d <- d[d$a %in% names(n)[n == 1], ]; setNames(d$sym, d$a) }
H_PREV <- uniq_tab("prev_symbol"); H_ALIAS <- uniq_tab("alias_symbol"); SYM2ENS <- setNames(HG$ensembl_gene_id, HG$symbol)
fix_symbol <- function(s) { r <- ifelse(s %in% HG$symbol, s, ifelse(s %in% names(H_PREV), H_PREV[s], ifelse(s %in% names(H_ALIAS), H_ALIAS[s], NA))); unname(r) }   # 承認記号 → 旧記号（1 つだけ）→ 別名（1 つだけ）
human_to_mouse <- function(id, type) { ens <- if (type == "ensembl") sub("\\..*$", "", id) else unname(SYM2ENS[fix_symbol(id)]); unname(H2M[ens]) }
collapse_max_mean <- function(E, gene) { ok <- !is.na(gene) & gene != ""; E <- E[ok, , drop = FALSE]; gene <- gene[ok]; o <- order(gene, -rowMeans(E, na.rm = TRUE)); E <- E[o, , drop = FALSE]; gene <- gene[o]; k <- !duplicated(gene); E <- E[k, , drop = FALSE]; rownames(E) <- gene[k]; E }   # 遺伝子ごとに平均発現が最大の行（プローブ）を 1 つ
# ---- original lines 18-27: out
# ---------------- 出力と品質の記録
out <- function(tag, E, W, X, contrast, strata, fit) {
  d <- file.path(EFF, tag); dir.create(d, showWarnings = FALSE, recursive = TRUE)   # CHANGED (item 12): output directory
  if (sum(contrast != 0) > 1) { f2 <- eBayes(contrasts.fit(fit, matrix(contrast, ncol = 1))); cf <- as.vector(f2$coefficients); un <- as.vector(f2$stdev.unscaled); s2 <- f2$s2.post; df <- f2$df.total } else { j <- which(contrast != 0); cf <- fit$coefficients[, j] * contrast[j]; un <- fit$stdev.unscaled[, j] * abs(contrast[j]); s2 <- fit$s2.post; df <- fit$df.total }
  res <- data.frame(ens = rownames(E), effect = cf, var = un^2 * s2, df = df, AveExpr = rowMeans(E)); res$se <- sqrt(res$var); write.table(res, file.path(d, "fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  gz <- gzfile(file.path(d, "E.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), round(E, 5), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  gz <- gzfile(file.path(d, "W.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), signif(W, 6), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  con <- file(file.path(d, "X.tsv"), "w"); writeLines(paste0("# contrast: ", paste(contrast, collapse = ",")), con); write.table(data.frame(sample = colnames(E), strata = strata, X, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat(sprintf("%-34s samples %2d genes %5d  median se %.3f  df %.1f\n", tag, ncol(E), nrow(E), median(res$se), median(df)))
}
# ---- original lines 28-32: qc
qc <- function(dataset, tag, E, group, reads = NA, det1 = NA, det10 = NA, sex_reg = NA, sex_data = NA, w = NA) {
  cc <- cor(E, method = "spearman"); diag(cc) <- NA; same <- outer(group, group, "==")
  QC <<- rbind(QC, data.frame(dataset = dataset, contrast = tag, sample = colnames(E), group = group, sex_registered = sex_reg, sex_from_data = sex_data, assigned_reads = reads, genes_detected_count_ge1 = det1, genes_detected_count_ge10 = det10, genes_used = nrow(E),
    median_cor_all = round(apply(cc, 1, median, na.rm = TRUE), 4), median_cor_same_group = round(sapply(1:ncol(cc), function(i) median(cc[i, same[i, ] & !is.na(cc[i, ])])), 4), median_cor_other_group = round(sapply(1:ncol(cc), function(i) if (any(!same[i, ])) median(cc[i, !same[i, ]]) else NA), 4), mean_weight = w))
}
# ---- original lines 33-39: design2
# 計画行列: 群（ctrl, case）＋共変量。性別は両方の性別が登録されているときだけ（5.1 節）。年齢は予測 3 の内部対比だけ（6 節、1 次）。取り直しの層は 群 × 性別
design2 <- function(cond, sex = NULL, age = NULL) {
  df <- data.frame(cond = factor(cond, levels = c("ctrl", "case"))); f <- "~ cond"; st <- cond
  if (!is.null(sex) && !any(is.na(sex)) && length(unique(sex)) > 1) { df$sex <- factor(sex); f <- paste(f, "+ sex"); st <- paste(st, sex) }
  if (!is.null(age)) { stopifnot(!any(is.na(age))); df$age <- as.numeric(age); f <- paste(f, "+ age") }
  X <- model.matrix(as.formula(f), df); list(X = X, contrast = as.numeric(colnames(X) == "condcase"), strata = st)
}
# ---- original lines 46-48: arrayfit
arrayfit <- function(dataset, tag, E, group, X, contrast, strata, sex_reg = NA, sex_data = NA) {
  E <- E[rowSums(is.na(E)) == 0, , drop = FALSE]; fit <- eBayes(lmFit(E, X)); W <- matrix(1, nrow(E), ncol(E), dimnames = dimnames(E)); out(tag, E, W, X, contrast, strata, fit); qc(dataset, tag, E, group, sex_reg = sex_reg, sex_data = sex_data)
}
# ---- original lines 55-58: read_series_matrix, log2_if_needed
# ---------------- 入力の読み込み（形式ごと）
read_series_matrix <- function(f) { l <- readLines(gzfile(f)); b <- grep("^!series_matrix_table_begin", l); e <- grep("^!series_matrix_table_end", l); m <- read.delim(text = l[(b + 1):(e - 1)], check.names = FALSE, stringsAsFactors = FALSE, quote = "\""); x <- as.matrix(m[, -1]); rownames(x) <- m[[1]]; mode(x) <- "numeric"; x }
# 処理済みの値が対数でないときだけ log2 に直す（GEO2R と同じ判定。値を見る前に決めた規則）: 99% 点 > 100、または（最大 − 最小 > 50 かつ 25% 点 > 0）なら対数でないとみなし、0 以下を欠測にして log2
log2_if_needed <- function(x, tag) { q <- quantile(x, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE); lin <- (q[5] > 100) || (q[6] - q[1] > 50 && q[2] > 0); MAP <<- rbind(MAP, data.frame(dataset = tag, item = "log2 に直したか", value = as.character(lin))); if (lin) { x[x <= 0] <- NA; x <- log2(x) }; x }
# ---- original lines 59-64: probe_symbols
probe_symbols <- function(gpl) {   # プローブ → ヒトの遺伝子記号（1 つの遺伝子だけに対応するプローブ）
  if (gpl %in% c("GPL570", "GPL96")) { pk <- c(GPL570 = "hgu133plus2.db", GPL96 = "hgu133a.db")[[gpl]]; suppressMessages(library(pk, character.only = TRUE)); a <- suppressMessages(AnnotationDbi::select(get(pk), keys = AnnotationDbi::keys(get(pk)), columns = "SYMBOL")); a <- a[!is.na(a$SYMBOL), ]; n <- table(a$PROBEID); a <- a[a$PROBEID %in% names(n)[n == 1], ]; setNames(a$SYMBOL, a$PROBEID)
  } else if (gpl == "GPL16240") { suppressMessages(library(org.Hs.eg.db)); a <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = AnnotationDbi::keys(org.Hs.eg.db), columns = "SYMBOL")); a <- a[!is.na(a$SYMBOL), ]; setNames(a$SYMBOL, paste0(a$ENTREZID, "_at"))   # 独自の CDF（ID は Entrez の遺伝子 ID ＋ "_at"）
  } else if (gpl == "GPL13607") { l <- readLines("meta/platforms/GPL13607.full.txt"); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l); a <- read.delim(text = l[(b + 1):(e - 1)], stringsAsFactors = FALSE, quote = ""); a <- a[a$ControlType == 0 & a$GeneName != "", ]; setNames(a$GeneName, as.character(a$ID))
  } else stop("注釈のないプラットフォーム: ", gpl)
}
# ---- original lines 65-66: sex rows
SEXG_H <- c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"); SEXG_M <- c(Xist = "ENSMUSG00000086503", Ddx3y = "ENSMUSG00000069045", Eif2s3y = "ENSMUSG00000069049", Kdm5d = "ENSMUSG00000056673", Uty = "ENSMUSG00000068457")
sex_rows <- function(dataset, M, ids, unit) for (g in names(ids)) if (ids[[g]] %in% rownames(M)) SEX <<- rbind(SEX, data.frame(dataset = dataset, gene = g, unit = unit, sample = colnames(M), value = signif(M[ids[[g]], ], 4)))
# ---- original lines 67-73: human_array
# ヒトのアレイ（GEO の series matrix）。戻り値: マウスの Ensembl ID を行名にした log2 の行列
human_array <- function(dataset, file, gpl) {
  x <- log2_if_needed(read_series_matrix(file), dataset); ps <- probe_symbols(gpl); sym <- unname(ps[rownames(x)]); fs <- fix_symbol(sym)
  hs <- collapse_max_mean(x, fs); sex_rows(dataset, hs, setNames(as.list(SEXG_H), SEXG_H), "log2 intensity")
  E <- collapse_max_mean(x, human_to_mouse(sym, "symbol"))
  MAP <<- rbind(MAP, data.frame(dataset = dataset, item = c("プローブ", "記号が付くプローブ", "現行の記号に直せたプローブ", "ヒトの遺伝子", "1 対 1 のオルソログがある遺伝子", "解析に使う集合のうち測られている遺伝子"), value = as.character(c(nrow(x), sum(!is.na(sym)), sum(!is.na(fs)), nrow(hs), nrow(E), sum(rownames(E) %in% UT$ens[UT$universe == "True"]))))); E
}
# ADDED (item 12): the same function with the matrix given directly (RMA values) instead of a series matrix file
human_array_matrix <- function(dataset, x, gpl) {
  x <- log2_if_needed(x, dataset); ps <- probe_symbols(gpl); sym <- unname(ps[rownames(x)]); fs <- fix_symbol(sym)
  hs <- collapse_max_mean(x, fs); sex_rows(dataset, hs, setNames(as.list(SEXG_H), SEXG_H), "log2 intensity")
  E <- collapse_max_mean(x, human_to_mouse(sym, "symbol"))
  MAP <<- rbind(MAP, data.frame(dataset = dataset, item = c("プローブ", "記号が付くプローブ", "現行の記号に直せたプローブ", "ヒトの遺伝子", "1 対 1 のオルソログがある遺伝子", "解析に使う集合のうち測られている遺伝子"), value = as.character(c(nrow(x), sum(!is.na(sym)), sum(!is.na(fs)), nrow(hs), nrow(E), sum(rownames(E) %in% UT$ens[UT$universe == "True"]))))); E
}
# ---- original lines 83-91: two_group
# 2 群の対比（アレイ・カウントのどちらでも）
two_group <- function(dataset, tag, M, kind, S, case, ctrl, use_sex = TRUE, age = FALSE, group_col = "group") {
  s <- S[S[[group_col]] %in% c(case, ctrl), ]; stopifnot(all(s$sample %in% colnames(M))); cond <- ifelse(s[[group_col]] %in% case, "case", "ctrl"); sex <- if (use_sex && "sex" %in% names(s)) ifelse(s$sex %in% c("male", "female"), s$sex, NA) else NULL
  if (age && any(is.na(s$age_years))) { MAP <<- rbind(MAP, data.frame(dataset = tag, item = "年齢が欠けている試料があるので、年齢を共変量から外した（18 節の 2）。欠けている試料の数", value = as.character(sum(is.na(s$age_years))))); age <- FALSE }
  d <- design2(cond, sex, if (age) s$age_years else NULL); x <- M[, s$sample, drop = FALSE]; sr <- if (is.null(sex)) NA else sex
  if (kind == "array") arrayfit(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
  else if (kind == "counts" || isTRUE(all.equal(x, round(x), check.attributes = FALSE))) rnaseq(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
  else trendfit(dataset, tag, x, cond, d$X, d$contrast, d$strata, sex_reg = sr)
}
# ---- original lines 99-99: ledger
ledger <- function(gse) { S <- read.delim("ledger/samples.tsv", stringsAsFactors = FALSE, quote = ""); s <- S[S$gse == gse, ]; s$sample <- s$gsm; s$age_years <- suppressWarnings(as.numeric(sub("^\\s*([0-9.]+).*$", "\\1", s$age))) / ifelse(grepl("month", s$age), 12, 1); s }
# ====================================================================== end of the copies
stopf <- function(msg) { cat("STOP:", msg, "\n"); quit(status = 1) }
s <- ledger("GSE109178"); s23 <- s[s$group %in% c("DMD", "CTRL"), ]; stopifnot(nrow(s23) == 23, sum(s23$group == "DMD") == 17, sum(s23$group == "CTRL") == 6)
# ---- check of the procedure (first): series matrix of GSE109178 through the copied functions, against the frozen effects
EFF <- file.path(tempdir(), "check"); M <- human_array("GSE109178", "analysis/p4/heldout/GSE109178_series_matrix.txt.gz", "GPL570"); two_group("GSE109178", "GSE109178_DMD_check", M, "array", s, "DMD", "CTRL")
new <- read.delim(file.path(EFF, "GSE109178_DMD_check", "fit.tsv")); old <- read.delim("analysis/p4/real/effects/GSE109178_DMD/fit.tsv"); chk <- data.frame(item = "genes (number, same identifiers in the same order)", frozen = nrow(old), copied_functions = nrow(new), values_differing_at_4_decimals = sum(old$ens != new$ens[seq_len(nrow(old))]), max_abs_difference = NA)
for (cl in c("effect", "var", "df", "AveExpr", "se")) chk <- rbind(chk, data.frame(item = cl, frozen = nrow(old), copied_functions = nrow(new), values_differing_at_4_decimals = sum(sprintf("%.4f", old[[cl]]) != sprintf("%.4f", new[[cl]])), max_abs_difference = max(abs(old[[cl]] - new[[cl]]))))
xo <- readLines("analysis/p4/real/effects/GSE109178_DMD/X.tsv"); xn <- readLines(file.path(EFF, "GSE109178_DMD_check", "X.tsv")); chk <- rbind(chk, data.frame(item = "design file X.tsv (lines)", frozen = length(xo), copied_functions = length(xn), values_differing_at_4_decimals = sum(xo != xn), max_abs_difference = NA))
write.table(chk, file.path(PH, "12c_procedure_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(chk, row.names = FALSE)
if (nrow(old) != nrow(new) || any(chk$values_differing_at_4_decimals != 0)) stopf("the frozen effects of GSE109178_DMD are not reproduced by the copied functions")
# ---- version C: RMA of the 23 arrays, then as in the main analysis
t_start <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"); FL <- read.delim(file.path(PH, "12a_files.tsv"), stringsAsFactors = FALSE, quote = ""); FL <- FL[FL$series == "GSE109178" & FL$kind == "CEL", ]; FL$gsm <- sub("^(GSM[0-9]+).*$", "\\1", FL$file)
stopifnot(all(s23$gsm %in% FL$gsm)); fn <- FL$file[match(s23$gsm, FL$gsm)]
eset <- justRMA(filenames = fn, celfile.path = file.path(PH, "12_raw", "GSE109178"), cdfname = "hgu133plus2cdf"); x <- exprs(eset); stopifnot(identical(colnames(x), fn)); colnames(x) <- s23$gsm
gz <- gzfile(file.path(PH, "12_raw", "GSE109178_rma23.tsv.gz"), "w"); write.table(data.frame(ID_REF = rownames(x), round(x, 5), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
MAP <- NULL; EFF <- file.path(PH, "12c_effects"); M <- human_array_matrix("GSE109178_rma", x, "GPL570"); two_group("GSE109178_rma", "GSE109178_DMD_rma", M, "array", s, "DMD", "CTRL")
write.table(MAP, file.path(EFF, "mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(MAP, row.names = FALSE)
cat("RMA started", t_start, "| arrays", ncol(x), "| probe sets", nrow(x), "| genes", nrow(M), "\n")
for (p in c("affy", "affyio", "hgu133plus2cdf", "preprocessCore", "limma", "hgu133plus2.db")) cat(p, as.character(packageVersion(p)), "\n"); cat(R.version.string, "\n")
