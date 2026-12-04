# 第 9 版: GSE156267 を、Dmd エクソン 23 の変異部位のリードで決めた遺伝子型で組み直す（野生型 8、mdx 7。部位にリードのない 1 本は除く。登録の miR-133b の遺伝子型は使わない）。
# 推定の方法は事前登録 5.1 節と同じ（filterByExpr 既定値、TMM、voom、lmFit、eBayes）。出力: analysis/effects/GSE156267_regrouped/、analysis/v2/mdx_genotype.tsv
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(edgeR); library(limma)})
s <- read.delim("pipeline/qc/GSE156267_mdx_site.tsv", stringsAsFactors = FALSE); s$depth <- s$C + s$T
s$genotype_from_reads <- ifelse(s$depth == 0, NA, ifelse(s$T == s$depth, "mdx", ifelse(s$C == s$depth, "wt", "mixed"))); stopifnot(!any(s$genotype_from_reads == "mixed", na.rm = TRUE))
s$registered <- sub(" \\[.*$", "", s$title); write.table(s[, c("run", "gsm", "title", "registered", "C", "T", "genotype_from_reads")], "analysis/v2/mdx_genotype.tsv", sep = "\t", quote = FALSE, row.names = FALSE); print(table(s$registered, s$genotype_from_reads, useNA = "ifany"))
k <- s[!is.na(s$genotype_from_reads), ]; m <- read.delim("pipeline/gene_level/GSE156267_gene_length_scaled.tsv", check.names = FALSE); cnt <- as.matrix(m[, k$run]); rownames(cnt) <- sub("\\..*$", "", m$gene_id); cond <- ifelse(k$genotype_from_reads == "mdx", "case", "ctrl")
y <- DGEList(cnt); keep <- filterByExpr(y, group = cond, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
design <- model.matrix(~ factor(cond, levels = c("ctrl", "case"))); colnames(design) <- c("(Intercept)", "condcase"); v <- voom(y, design); fit <- eBayes(lmFit(v, design))
d <- "analysis/effects/GSE156267_regrouped"; dir.create(d, showWarnings = FALSE); res <- data.frame(ens = rownames(v$E), effect = fit$coefficients[, 2], var = (fit$stdev.unscaled[, 2])^2 * fit$s2.post, df = fit$df.total, AveExpr = rowMeans(v$E)); res$se <- sqrt(res$var)
write.table(res, file.path(d, "fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gz <- gzfile(file.path(d, "E.tsv.gz"), "w"); write.table(data.frame(ens = rownames(v$E), round(v$E, 5), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
gz <- gzfile(file.path(d, "W.tsv.gz"), "w"); write.table(data.frame(ens = rownames(v$E), signif(v$weights, 6), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
con <- file(file.path(d, "X.tsv"), "w"); writeLines("# contrast: 0,1", con); write.table(data.frame(sample = colnames(v$E), strata = cond, design, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
cc <- cor(v$E, method = "spearman"); diag(cc) <- NA; same <- outer(cond, cond, "=="); cat(sprintf("genes %d  median se %.3f  |t|>3: %d  相関（同じ群 %.3f／別の群 %.3f）\n", nrow(res), median(res$se), sum(abs(res$effect / res$se) > 3), median(cc[same], na.rm = TRUE), median(cc[!same])))
