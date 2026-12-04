# Phase 3: データセットごとの品質の記録と、事前登録 5.1 節どおりの対比の推定（voom の精度の重み＋lmFit＋eBayes。アレイは RMA）。
# 主の対比と、感度分析・副次解析に要る変形をまとめて作る。出力: analysis/effects/<tag>/{fit.tsv, E.tsv.gz, W.tsv.gz, X.tsv}、analysis/qc/*.tsv
# fit.tsv: ens（版なしの Ensembl ID）、effect（log2 の差）、var（効果の分散 = 寄せた残差分散 × 係数）、df、se、AveExpr
# X.tsv: 試料ごとの計画行列と、取り直しの層（strata）、対比のベクトル（1 行目のコメント）
# 使い方: R_LIBS_USER=env/Rlib Rscript analysis/04_effects.R
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(edgeR); library(limma)}); set.seed(20261230)
D <- read.delim("analysis/design.tsv", stringsAsFactors = FALSE)
gl <- function(f, kind) { m <- read.delim(sprintf("pipeline/gene_level/%s_gene_%s.tsv", f, kind), check.names = FALSE); x <- as.matrix(m[, -(1:2)]); rownames(x) <- sub("\\..*$", "", m$gene_id); x }
out <- function(tag, E, W, X, contrast, strata, fit, extra = NULL) {
  d <- file.path("analysis/effects", tag); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  cf <- as.vector(fit$coefficients %*% contrast); un <- sqrt(rowSums((fit$stdev.unscaled %*% diag(contrast, length(contrast)))^2))
  if (sum(contrast != 0) > 1) { cm <- matrix(contrast, ncol = 1); f2 <- eBayes(contrasts.fit(fit, cm)); cf <- as.vector(f2$coefficients); un <- as.vector(f2$stdev.unscaled); s2 <- f2$s2.post; df <- f2$df.total } else { s2 <- fit$s2.post; df <- fit$df.total }
  res <- data.frame(ens = rownames(E), effect = cf, var = un^2 * s2, df = df, AveExpr = rowMeans(E)); res$se <- sqrt(res$var)
  write.table(res, file.path(d, "fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  gz <- gzfile(file.path(d, "E.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), round(E, 5), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  gz <- gzfile(file.path(d, "W.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), signif(W, 6), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  con <- file(file.path(d, "X.tsv"), "w"); writeLines(paste0("# contrast: ", paste(contrast, collapse = ",")), con); write.table(data.frame(sample = colnames(E), strata = strata, X, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat(sprintf("%-28s samples %2d genes %5d  median se %.3f  df %.1f\n", tag, ncol(E), nrow(E), median(res$se), median(df)))
}
rnaseq <- function(tag, cnt, cond, covs = list(), contrast_col = "condcase", design = NULL, contrast = NULL, strata = NULL, group = cond) {
  y <- DGEList(cnt); keep <- filterByExpr(y, group = group, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  if (is.null(design)) { df <- data.frame(cond = factor(cond, levels = c("ctrl", "case"))); f <- "~ cond"; st <- cond
    for (n in names(covs)) if (length(unique(covs[[n]])) > 1) { df[[n]] <- factor(covs[[n]]); f <- paste(f, "+", n); st <- paste(st, covs[[n]]) }
    design <- model.matrix(as.formula(f), df); contrast <- as.numeric(colnames(design) == contrast_col); if (is.null(strata)) strata <- st }
  v <- voom(y, design); fit <- eBayes(lmFit(v, design)); out(tag, v$E, v$weights, design, contrast, strata, fit); invisible(list(v = v, keep = keep, y = y))
}
# ---- 主の対比（RNA-seq 8 件。PRJEB73353 は感度分析 17 用）
QC <- NULL; COR <- NULL
for (ds in unique(D$dataset)) {
  x <- D[D$dataset == ds, ]; f <- if (ds == "GSE273310") "GSE273310_muscle" else ds; cnt <- gl(f, x$counts[1])[, x$column]; r <- rnaseq(ds, cnt, x$condition, list(sex = x$sex))
  nr <- gl(f, "numreads")[, x$column]; E <- r$v$E; cc <- cor(E, method = "spearman"); diag(cc) <- NA
  same <- outer(x$condition, x$condition, "=="); QC <- rbind(QC, data.frame(dataset = ds, sample = x$sample, column = x$column, condition = x$condition, sex = x$sex, sex_source = x$sex_source, assigned_reads = round(colSums(nr)), genes_detected_count_ge1 = colSums(nr >= 1), genes_detected_count_ge10 = colSums(nr >= 10), genes_passing_filter = nrow(E), tmm_factor = round(r$y$samples$norm.factors, 3), median_cor_all = round(apply(cc, 1, median, na.rm = TRUE), 4), median_cor_same_group = round(sapply(1:ncol(cc), function(i) median(cc[i, same[i, ] & !is.na(cc[i, ])])), 4), median_cor_other_group = round(sapply(1:ncol(cc), function(i) median(cc[i, !same[i, ]])), 4), mean_voom_weight = signif(colMeans(r$v$weights), 4)))
}
# ---- アレイ（CEL から RMA）
suppressMessages(library(affy)); S <- read.delim("ledger/samples.tsv", stringsAsFactors = FALSE, quote = ""); PG <- read.delim("analysis/genes/mouse4302_probe_gene.tsv", stringsAsFactors = FALSE); PG <- PG[!is.na(PG$ENSEMBL), ]
arr <- function(ds, case, ctrl) {
  s <- S[S$gse == ds, ]; fl <- list.files(file.path("pipeline/arrays", ds), pattern = "\\.cel\\.gz$", ignore.case = TRUE, full.names = TRUE); names(fl) <- sub("\\..*$", "", basename(fl)); fl <- fl[s$gsm]
  eset <- rma(ReadAffy(filenames = fl, compress = TRUE), verbose = FALSE); ex <- exprs(eset); colnames(ex) <- s$gsm; cond <- ifelse(s$group %in% case, "case", "ctrl")
  av <- rowMeans(ex); pg <- PG[PG$PROBEID %in% rownames(ex), ]; pg$av <- av[pg$PROBEID]; pg <- pg[order(pg$ENSEMBL, -pg$av), ]; pg <- pg[!duplicated(pg$ENSEMBL), ]   # 遺伝子ごとに平均発現が最大のプローブセット
  E <- ex[pg$PROBEID, ]; rownames(E) <- pg$ENSEMBL; design <- model.matrix(~ factor(cond, levels = c("ctrl", "case"))); colnames(design) <- c("(Intercept)", "condcase"); fit <- eBayes(lmFit(E, design))
  W <- matrix(1, nrow(E), ncol(E), dimnames = dimnames(E)); out(ds, E, W, design, c(0, 1), cond, fit)
  cc <- cor(E, method = "spearman"); diag(cc) <- NA; same <- outer(cond, cond, "==")
  QC <<- rbind(QC, data.frame(dataset = ds, sample = s$gsm, column = s$gsm, condition = cond, sex = s$sex, sex_source = "registered", assigned_reads = NA, genes_detected_count_ge1 = NA, genes_detected_count_ge10 = NA, genes_passing_filter = nrow(E), tmm_factor = NA, median_cor_all = round(apply(cc, 1, median, na.rm = TRUE), 4), median_cor_same_group = round(sapply(1:ncol(cc), function(i) median(cc[i, same[i, ] & !is.na(cc[i, ])])), 4), median_cor_other_group = round(sapply(1:ncol(cc), function(i) median(cc[i, !same[i, ]])), 4), mean_voom_weight = NA))
}
arr("GSE18119", "Deletor", "WT"); arr("GSE21189", "Polg D257A/D257A", "Polg +/+")
write.table(QC, "analysis/qc/sample_qc.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
# ---- 変形（感度分析・副次解析）
x <- D[D$dataset == "GSE273310", ]; cnt <- gl("GSE273310_muscle", "length_scaled"); al <- read.delim("pipeline/qc/GSE273310_muscle_allele.tsv", stringsAsFactors = FALSE); rownames(al) <- al$title
zyg <- ifelse(al$d1_del / (al$d1_wt + al$d1_del) > 0.2, "het", "wt"); names(zyg) <- al$title
write.table(data.frame(sample = al$title, group = al$group, d1_wt = al$d1_wt, d1_del = al$d1_del, zygosity_from_reads = zyg), "analysis/qc/GSE273310_dele1_zygosity.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
rnaseq("GSE273310_zygosity", cnt[, x$column], x$condition, list(sex = x$sex, zyg = zyg[x$column]))                                       # 感度分析 5
k <- x$column != "G_Control_Rep2"; rnaseq("GSE273310_noControlRep2", cnt[, x$column[k]], x$condition[k], list(sex = x$sex[k]))             # 感度分析 7（混入のある試料）
ev <- read.delim("sim/variance_sources/EV7_gastro_length_scaled_counts.tsv", check.names = FALSE); evm <- as.matrix(ev[, -(1:3)]); rownames(evm) <- ev$Accession
if (all(x$column %in% colnames(evm))) rnaseq("GSE273310_EV7counts", evm[, x$column], x$condition, list(sex = x$sex)) else cat("EV7: 列名が合わない", setdiff(x$column, colnames(evm)), "\n")   # 感度分析 10
# 2×2 の交互作用（副次解析。Dele1-/- の 12 本を含む 24 本）
m <- read.delim("pipeline/manifests/GSE273310_muscle.tsv", stringsAsFactors = FALSE, check.names = FALSE); g <- m[m[[5]] == "Gastrocnemius", ]; names(g)[c(4, 6, 7)] <- c("title", "group", "sex")
int <- function(tag, g) { mut <- as.numeric(grepl("G58R", g$group)); ko <- as.numeric(grepl("Dele1-/-", g$group)); sexm <- as.numeric(g$sex == "male"); design <- cbind("(Intercept)" = 1, mut = mut, ko = ko, sexm = sexm, mut_x_ko = mut * ko)
  rnaseq(tag, cnt[, g$title], NULL, design = design, contrast = c(0, 0, 0, 0, 1), strata = paste(mut, ko, sexm), group = paste(mut, ko)) }
int("GSE273310_interaction", g); int("GSE273310_interaction_noGSM8425985", g[g$gsm != "GSM8425985", ])                                   # 感度分析 7
x <- D[D$dataset == "GSE199201", ]; k <- x$sample != "GSM5966620"; rnaseq("GSE199201_noGSM5966620", gl("GSE199201", "length_scaled")[, x$column[k]], x$condition[k], list(sex = x$sex[k]))   # 感度分析 7
# GSE224780（感度分析 14a、14c、16）
x <- D[D$dataset == "GSE224780", ]; nr <- gl("GSE224780", "numreads")[, x$column]; lib <- colSums(nr); k <- lib >= 1e6
rnaseq("GSE224780_drop_lt1M", nr[, k], x$condition[k], list(sex = x$sex[k]))
p <- min(lib) / lib; th <- sapply(seq_along(p), function(i) rbinom(nrow(nr), round(nr[, i]), p[i])); dimnames(th) <- dimnames(nr); rnaseq("GSE224780_thinned", th, x$condition, list(sex = x$sex))
ctl <- nr[, x$condition == "ctrl"]; old <- rownames(nr)[rowSums(ctl) >= 30 & rowSums(ctl >= 5) >= 3]; writeLines(old, "analysis/genes/GSE224780_old_criterion.txt"); cat("GSE224780 旧基準を通る遺伝子:", length(old), "／ 間引き後のリード数:", round(min(lib)), "\n")
# GSE198229（感度分析 4。アダプターを切って再定量したもの。4 系統が対照を共有。対比 = 4 系統の平均 − 対照）
m <- read.delim("pipeline/manifests/GSE198229_trimmed.tsv", stringsAsFactors = FALSE, check.names = FALSE); cnt <- gl("GSE198229_trimmed", "length_scaled")[, m$run]
g198 <- function(tag, m) { st <- factor(m$strain, levels = c("B6 control", setdiff(unique(m$strain), "B6 control"))); design <- model.matrix(~ st); k <- nlevels(st) - 1; colnames(design) <- c("(Intercept)", paste0("s", 1:k))
  rnaseq(tag, cnt[, m$run], NULL, design = design, contrast = c(0, rep(1 / k, k)), strata = as.character(st), group = as.character(st)) }
print(table(m$strain)); g198("GSE198229", m); g198("GSE198229_noANT1", m[m$strain != "ANT1-/-", ])
