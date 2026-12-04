# EXPLORATORY (added after the Phase 4 decisions; post hoc sensitivity for prediction 3). Does not change the confirmatory result.
# Refits the GSE43698 internal contrast (mito 8 vs dystrophy 14) with (a) age at biopsy from Kalko 2014 Table 1 for the 8 mito patients
# (dystrophy patients keep the GEO age: the paper gives no table for them), (b) no age covariate, (c) no covariates.
# Input: the expression matrix and design written by the registered run (analysis/p4/real/effects/GSE43698_internal/). Same lmFit -> eBayes as the main analysis.
.libPaths(c("env/Rlib", .libPaths())); suppressMessages(library(limma))
d <- "analysis/p4/real/effects/GSE43698_internal"; E <- as.matrix(read.delim(gzfile(file.path(d, "E.tsv.gz")), row.names = 1, check.names = FALSE)); X <- read.delim(file.path(d, "X.tsv"), comment.char = "#", check.names = FALSE)
stopifnot(identical(colnames(E), X$sample), all(c("condcase", "sexmale", "age") %in% names(X)))
biopsy <- c(GSM1068588 = 2, GSM1068589 = 4, GSM1068590 = 2, GSM1068591 = 2, GSM1068594 = 6, GSM1068595 = 9, GSM1068596 = 30, GSM1068593 = 31)   # P1-P8, Kalko 2014 Table 1 "Age at biopsy"
stopifnot(all(names(biopsy) %in% X$sample[X$condcase == 1]), sum(X$condcase == 1) == 8)
write1 <- function(tag, Xm, strata) {
  o <- file.path("analysis/exploratory/effects", tag); dir.create(o, recursive = TRUE, showWarnings = FALSE); fit <- eBayes(lmFit(E, Xm)); j <- which(colnames(Xm) == "condcase")
  res <- data.frame(ens = rownames(E), effect = fit$coefficients[, j], var = fit$stdev.unscaled[, j]^2 * fit$s2.post, df = fit$df.total, AveExpr = rowMeans(E)); res$se <- sqrt(res$var); write.table(res, file.path(o, "fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  file.copy(file.path(d, "E.tsv.gz"), file.path(o, "E.tsv.gz"), overwrite = TRUE); gz <- gzfile(file.path(o, "W.tsv.gz"), "w"); write.table(data.frame(ens = rownames(E), matrix(1, nrow(E), ncol(E), dimnames = dimnames(E)), check.names = FALSE), gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  con <- file(file.path(o, "X.tsv"), "w"); writeLines(paste0("# contrast: ", paste(as.numeric(colnames(Xm) == "condcase"), collapse = ",")), con); write.table(data.frame(sample = colnames(E), strata = strata, Xm, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat(tag, "median se", round(median(res$se), 3), "\n")
}
Xm <- as.matrix(X[, setdiff(names(X), c("sample", "strata"))]); Xb <- Xm; Xb[match(names(biopsy), X$sample), "age"] <- biopsy; cat("ages changed:", sum(Xb[, "age"] != Xm[, "age"]), "\n")
write1("GSE43698_internal_biopsyage", Xb, X$strata); write1("GSE43698_internal_noage", Xm[, colnames(Xm) != "age"], X$strata); write1("GSE43698_internal_noage_nosex", Xm[, !colnames(Xm) %in% c("age", "sexmale")], ifelse(X$condcase == 1, "case", "ctrl"))
