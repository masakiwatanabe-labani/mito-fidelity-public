# POST HOC item 5, variant (a) (prereg/POSTHOC_PLAN.md): effects of the seven mouse RNA-seq estimation datasets re-made with
# min.count of filterByExpr changed from 10 to 5. The functions gl(), out() and rnaseq() are taken from analysis/04_effects.R
# without editing that file (only these three definitions are evaluated); filterByExpr is masked so that min.count is replaced.
# The regrouped GSE156267 follows analysis/v2/01_mdx_regroup.R (samples and groups from analysis/v2/mdx_genotype.tsv; design ~ group).
# Check: the same path with min.count = 10 must reproduce the frozen fit.tsv of the main analysis.
# Usage: R_LIBS_USER=env/Rlib Rscript analysis/posthoc/05a_effects_mincount.R
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(edgeR); library(limma)}); set.seed(20261230)
ex <- parse("analysis/04_effects.R"); for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% c("gl", "out", "rnaseq")) eval(e, globalenv())
D <- read.delim("analysis/design.tsv", stringsAsFactors = FALSE)
MC <- 10; filterByExpr <- function(y, ..., min.count) edgeR::filterByExpr(y, ..., min.count = MC)
run <- function(sub) {
  for (ds in c("GSE273310", "GSE224780", "GSE199201", "CRA022003", "GSE217928", "GSE330085")) {
    x <- D[D$dataset == ds, ]; f <- if (ds == "GSE273310") "GSE273310_muscle" else ds; cnt <- gl(f, x$counts[1])[, x$column]; rnaseq(file.path("..", "posthoc", sub, ds), cnt, x$condition, list(sex = x$sex)) }
  s <- read.delim("analysis/v2/mdx_genotype.tsv", stringsAsFactors = FALSE); k <- s[!is.na(s$genotype_from_reads), ]; cnt <- gl("GSE156267", "length_scaled")[, k$run]
  rnaseq(file.path("..", "posthoc", sub, "GSE156267_regrouped"), cnt, ifelse(k$genotype_from_reads == "mdx", "case", "ctrl"))
}
MC <- 10; run("05_check_mc10"); chk <- NULL
for (ds in c("GSE273310", "GSE224780", "GSE199201", "CRA022003", "GSE217928", "GSE330085", "GSE156267_regrouped")) {
  a <- read.delim(file.path("analysis/effects", ds, "fit.tsv")); b <- read.delim(file.path("analysis/posthoc/05_check_mc10", ds, "fit.tsv"))
  chk <- rbind(chk, data.frame(dataset = ds, genes_main = nrow(a), genes_rerun = nrow(b), same_genes = identical(a$ens, b$ens), max_abs_diff_effect = if (identical(a$ens, b$ens)) max(abs(a$effect - b$effect)) else NA, max_rel_diff_var = if (identical(a$ens, b$ens)) max(abs(a$var / b$var - 1)) else NA)) }
print(chk); write.table(chk, "analysis/posthoc/05a_check_mincount10.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(chk$same_genes), all(chk$max_abs_diff_effect < 1e-8)); unlink("analysis/posthoc/05_check_mc10", recursive = TRUE)
MC <- 5; run("05_effects_mc5")
