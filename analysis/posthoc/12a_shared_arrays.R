# POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4), section 12-3: comparison of arrays.
# Reads the intensity of every cell of every CEL file retrieved by 12a_fetch_raw.sh (text, binary or Command Console format,
# affyio::read.celfile) and writes
#   12a_cel_inventory.tsv  every file: series, GSM, name, format, cells, scan date, md5 of the intensities rounded to one decimal
#   12a_pairs.tsv          comparison 1: the 22 pairs of GSE38417 and GSE109178 matched by name, and check pairs with different names
#   12a_matches.tsv        comparison 2: every pair of files of one platform with the same md5 of intensities
#                          (comparison 3, records, is appended by 12a_records.py)
# "The same array" means that no cell differs in intensity (compared after rounding to one decimal).
# Usage (from the repository root): Rscript analysis/posthoc/12a_shared_arrays.R
.libPaths(c("env/Rlib", .libPaths())); suppressMessages(library(affyio)); OUT <- "analysis/posthoc"; RAW <- file.path(OUT, "12_raw")
F <- read.delim(file.path(OUT, "12a_files.tsv"), stringsAsFactors = FALSE, quote = ""); F <- F[F$kind == "CEL", ]
LED <- read.delim("ledger/samples.tsv", stringsAsFactors = FALSE, quote = "")
used <- unique(unlist(lapply(Sys.glob(c("analysis/effects/*/X.tsv", "analysis/p4/real/effects/*/X.tsv")), function(f) read.delim(f, comment.char = "#", stringsAsFactors = FALSE)$sample)))
head_raw <- function(f, n = 200000) { con <- gzfile(f, "rb"); b <- readBin(con, "raw", n); close(con); b }
fmt <- function(b) if (identical(b[1:5], charToRaw("[CEL]"))) "text (version 3)" else if (as.integer(b[1]) == 64) "binary (version 4)" else if (as.integer(b[1]) == 59) "Command Console (generic)" else "unknown"
scan_date <- function(b, h) {   # version 3 and 4: date in the DAT header; Command Console: parameter affymetrix-scan-date (UTF-16 text in the file header)
  d <- h$DatHeader; if (!is.null(d) && nzchar(d)) { m <- regmatches(d, regexpr("[0-9]{2}/[0-9]{2}/[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}", d)); if (length(m)) return(m) }
  s <- rawToChar(b[b != as.raw(0) & b >= as.raw(32) & b < as.raw(127)]); m <- regmatches(s, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z?", s)); if (length(m)) m else ""
}
md5v <- function(v) { t <- tempfile(); writeBin(as.integer(round(v * 10)), t); m <- unname(tools::md5sum(t)); unlink(t); m }
INT <- list(); inv <- NULL
for (i in seq_len(nrow(F))) {
  f <- file.path(RAW, F$series[i], F$file[i]); x <- read.celfile(f, intensity.means.only = TRUE); v <- round(as.numeric(x$INTENSITY$MEAN), 1); INT[[paste(F$series[i], F$file[i])]] <- v
  gsm <- sub("^(GSM[0-9]+).*$", "\\1", F$file[i]); nm <- sub("\\.cel(\\.gz)?$", "", sub("^GSM[0-9]+_?", "", F$file[i]), ignore.case = TRUE); b <- head_raw(f)
  inv <- rbind(inv, data.frame(series = F$series[i], platform = F$platform[i], gsm = gsm, name = nm, file = F$file[i], format = fmt(b), cells = length(v), chip = x$HEADER$cdfName, scan_date = scan_date(b, x$HEADER),
                               md5_intensities = md5v(v), used_in_analysis = gsm %in% used, stringsAsFactors = FALSE))
}
write.table(inv, file.path(OUT, "12a_cel_inventory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("files read:", nrow(inv), "\n"); print(table(inv$series, inv$format)); stopifnot(all(inv$format != "unknown"))
# ---- comparison 1: GSE38417 and GSE109178, matched by name
a <- inv[inv$series == "GSE38417", ]; b <- inv[inv$series == "GSE109178", ]; b <- b[order(b$name), ]
led <- function(g, col) { v <- LED[[col]][match(g, LED$gsm)]; ifelse(is.na(v), "", v) }
cmp <- function(ra, rb, kind) {
  x <- INT[[paste(ra$series, ra$file)]]; y <- INT[[paste(rb$series, rb$file)]]; same_n <- length(x) == length(y)
  data.frame(kind = kind, name_GSE38417 = ra$name, gsm_GSE38417 = ra$gsm, name_GSE109178 = rb$name, gsm_GSE109178 = rb$gsm, cells = length(x), cells_differing = if (same_n) sum(x != y) else NA, max_abs_difference = if (same_n) max(abs(x - y)) else NA,
             pearson = if (same_n) round(cor(x, y), 6) else NA, format_GSE38417 = ra$format, format_GSE109178 = rb$format, scan_date_GSE38417 = ra$scan_date, scan_date_GSE109178 = rb$scan_date,
             group_GSE38417 = led(ra$gsm, "group"), group_GSE109178 = led(rb$gsm, "group"), age_GSE38417 = led(ra$gsm, "age"), age_GSE109178 = led(rb$gsm, "age"), sex_GSE38417 = led(ra$gsm, "sex"), sex_GSE109178 = led(rb$gsm, "sex"),
             in_contrast_GSE38417_DMD = ra$used_in_analysis, in_contrast_GSE109178_DMD = rb$used_in_analysis, stringsAsFactors = FALSE)
}
P <- NULL
for (i in seq_len(nrow(a))) { j <- which(b$name == a$name[i]); stopifnot(length(j) == 1); P <- rbind(P, cmp(a[i, ], b[j, ], "same name")) }
for (i in seq_len(nrow(a))) { j <- which(b$name == a$name[i]); k <- if (j == nrow(b)) 1 else j + 1; P <- rbind(P, cmp(a[i, ], b[k, ], "different names (check: next file of GSE109178 in the order of names)")) }
P$same_array <- !is.na(P$cells_differing) & P$cells_differing == 0
# age: GSE38417 gives years and months ("1yr 8mo"), GSE109178 a number of years with one decimal. Compared after converting the former to
# years and cutting it to one decimal (1 yr 8 mo = 1.66 -> 1.6). "not given" when either record has no age.
yrs <- function(a) sapply(a, function(z) { y <- regmatches(z, regexpr("[0-9.]+(?=\\s*yr)", z, perl = TRUE)); m <- regmatches(z, regexpr("[0-9.]+(?=\\s*mo)", z, perl = TRUE)); if (!length(y) && !length(m)) NA else (if (length(y)) as.numeric(y) else 0) + (if (length(m)) as.numeric(m) / 12 else 0) })
P$age_years_GSE38417 <- round(unname(yrs(P$age_GSE38417)), 3); n2 <- suppressWarnings(as.numeric(P$age_GSE109178))
P$age_agrees <- ifelse(is.na(P$age_years_GSE38417) | is.na(n2), "not given in one or both records", ifelse(abs(floor(P$age_years_GSE38417 * 10 + 1e-9) / 10 - n2) < 1e-9, "yes", "no"))
write.table(P, file.path(OUT, "12a_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
s <- P[P$kind == "same name", ]; cat("pairs with the same name:", nrow(s), "; with no differing cell:", sum(s$same_array), "; check pairs with no differing cell:", sum(P$same_array[P$kind != "same name"]), "\n")
print(table(group = s$group_GSE38417, age_agrees = s$age_agrees)); print(table(s$group_GSE38417, s$group_GSE109178)); print(table(s$sex_GSE38417, s$sex_GSE109178, useNA = "ifany"))
print(summary(P$cells_differing[P$kind != "same name"])); print(summary(P$pearson[P$kind != "same name"]))
# ---- comparison 2: all files of one platform, same md5 of intensities
M <- NULL
for (pl in unique(inv$platform)) { d <- inv[inv$platform == pl, ]; for (m in names(which(table(d$md5_intensities) > 1))) { g <- d[d$md5_intensities == m, ]; cb <- combn(nrow(g), 2)
  for (k in seq_len(ncol(cb))) { x <- g[cb[1, k], ]; y <- g[cb[2, k], ]; exp22 <- setequal(c(x$series, y$series), c("GSE38417", "GSE109178")) && x$name == y$name
    M <- rbind(M, data.frame(comparison = "2 (same md5 of intensities, all files of one platform)", platform = pl, series_1 = x$series, gsm_1 = x$gsm, item_1 = x$name, series_2 = y$series, gsm_2 = y$gsm, item_2 = y$name, matched_on = "intensities of all cells",
                             used_in_analysis_1 = x$used_in_analysis, used_in_analysis_2 = y$used_in_analysis, among_the_22_pairs = exp22, stringsAsFactors = FALSE)) } } }
if (is.null(M)) M <- data.frame(comparison = character(), platform = character(), series_1 = character(), gsm_1 = character(), item_1 = character(), series_2 = character(), gsm_2 = character(), item_2 = character(), matched_on = character(), used_in_analysis_1 = logical(), used_in_analysis_2 = logical(), among_the_22_pairs = logical())
write.table(M, file.path(OUT, "12a_matches.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("comparison 2: pairs with the same intensities:", nrow(M), "; among the 22 pairs:", sum(M$among_the_22_pairs), "; others:", sum(!M$among_the_22_pairs), "\n"); if (any(!M$among_the_22_pairs)) print(M[!M$among_the_22_pairs, ], row.names = FALSE)
cat("R", as.character(getRversion()), "affyio", as.character(packageVersion("affyio")), "\n")
