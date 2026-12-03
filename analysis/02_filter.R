# Phase 3（推定の前の確認）: データセットごとに edgeR の filterByExpr（既定値、group は対比の 2 群）を通った遺伝子の一覧を作る。
# 群間の比較はしない。出力: analysis/genes/filter_<dataset>.txt（通った gene_id）、analysis/genes/filter_counts.tsv
# 使い方: R_LIBS_USER=env/Rlib Rscript analysis/02_filter.R
.libPaths(c("env/Rlib", .libPaths())); suppressMessages(library(edgeR))
d <- read.delim("analysis/design.tsv", stringsAsFactors = FALSE); out <- NULL
for (ds in unique(d$dataset)) {
  x <- d[d$dataset == ds, ]; f <- list(GSE273310 = "GSE273310_muscle")[[ds]]; if (is.null(f)) f <- ds
  m <- read.delim(sprintf("pipeline/gene_level/%s_gene_%s.tsv", f, x$counts[1]), check.names = FALSE)
  cnt <- as.matrix(m[, x$column]); rownames(cnt) <- m$gene_id
  keep <- filterByExpr(DGEList(cnt), group = x$condition, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7)
  writeLines(rownames(cnt)[keep], sprintf("analysis/genes/filter_%s.txt", ds))
  out <- rbind(out, data.frame(dataset = ds, group_name = x$group_name[1], n_case = sum(x$condition == "case"), n_ctrl = sum(x$condition == "ctrl"), counts = x$counts[1], lib_size_median = median(colSums(cnt)), lib_size_min = min(colSums(cnt)), cpm_cutoff = 10 / median(colSums(cnt)) * 1e6, n_genes_total = nrow(cnt), n_pass = sum(keep)))
}
write.table(out, "analysis/genes/filter_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE); print(out)
