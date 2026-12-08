# POST HOC item 8-3 (prereg/POSTHOC_PLAN.md, version 1.1, tag posthoc-plan-v1.1): mdx effect of GSE156267 with the assigned miR-133b genotype.
# rnaseq(), gl() and out() are taken from analysis/04_effects.R without editing that file (only these three definitions are evaluated).
# Samples: the 15 files of the main analysis (analysis/v2/mdx_genotype.tsv; the file without reads at the mdx site stays excluded).
# Assigned miR-133b genotype: 06_GSE156267_samples.tsv, symbol of the library at the position of the file if files were in library-number order
# (C, D = wild type; M, DM = knockout).
#   main (check): ~ Dmd                -> must reproduce analysis/effects/GSE156267_regrouped/fit.tsv
#   (a) covariate: ~ Dmd + miR-133b    (strata of the resampling: Dmd x miR-133b)
#   (b) animals assigned miR-133b wild type only;  (c) animals assigned miR-133b knockout only
# Usage: R_LIBS_USER=env/Rlib Rscript analysis/posthoc/08a_effects_miR133b.R
.libPaths(c("env/Rlib", .libPaths())); suppressMessages({library(edgeR); library(limma)})
ex <- parse("analysis/04_effects.R"); for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% c("gl", "out", "rnaseq")) eval(e, globalenv())
s <- read.delim("analysis/v2/mdx_genotype.tsv", stringsAsFactors = FALSE); a <- read.delim("analysis/posthoc/06_GSE156267_samples.tsv", stringsAsFactors = FALSE); stopifnot(identical(s$run, a$run))
sym <- sub("[0-9]+$", "", sub("^GRL[0-9]+-", "", a$library_at_this_position_if_files_were_in_library_number_order)); stopifnot(all(sym %in% c("C", "D", "M", "DM")))
s$mir <- ifelse(sym %in% c("M", "DM"), "ko", "wt"); s$dmd_implied <- ifelse(sym %in% c("D", "DM"), "mdx", "wt")
k <- s[!is.na(s$genotype_from_reads), ]; stopifnot(nrow(k) == 15, all(k$dmd_implied == k$genotype_from_reads)); cnt <- gl("GSE156267", "length_scaled")[, k$run]; cond <- ifelse(k$genotype_from_reads == "mdx", "case", "ctrl")
print(table(Dmd = cond, miR133b = k$mir)); P <- function(tag) file.path("..", "posthoc", "08_effects", tag)
rnaseq(P("check_main"), cnt, cond)
m <- read.delim("analysis/effects/GSE156267_regrouped/fit.tsv"); b <- read.delim("analysis/posthoc/08_effects/check_main/fit.tsv")
chk <- data.frame(genes_main = nrow(m), genes_rerun = nrow(b), same_genes = identical(m$ens, b$ens), max_abs_diff_effect = max(abs(m$effect - b$effect)), max_rel_diff_var = max(abs(m$var / b$var - 1))); print(chk)
write.table(chk, "analysis/posthoc/08a_check_main.tsv", sep = "\t", quote = FALSE, row.names = FALSE); stopifnot(chk$same_genes, chk$max_abs_diff_effect < 1e-8); unlink("analysis/posthoc/08_effects/check_main", recursive = TRUE)
rnaseq(P("GSE156267_mir_covariate"), cnt, cond, list(mir = k$mir))
for (g in c("wt", "ko")) { i <- k$mir == g; n <- table(factor(cond[i], levels = c("ctrl", "case"))); print(n); stopifnot(all(n >= 3)); rnaseq(P(paste0("GSE156267_mir_", g, "_only")), cnt[, i], cond[i]) }
