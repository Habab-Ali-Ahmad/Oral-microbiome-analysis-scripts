## ============================================================
##  00_inventory.R
##  Raw data audit for the salivary microbiome ASV pipeline.
##
##  Checks : file parsing, R1/R2 pairing, sample count against the
##           ENA sample map, read length, primer presence
##  Writes : 01_qc/inventory_report.txt
##           metadata/sample_manifest.csv
##
##  Run with:
##    Rscript "D:/oral data/scripts/00_inventory.R"
## ============================================================

suppressPackageStartupMessages({
  library(ShortRead)
  library(Biostrings)
})

SCRIPTS <- Sys.getenv("ORAL_SCRIPTS", unset = "D:/oral data/scripts")
source(file.path(SCRIPTS, "config.R"))
source(file.path(SCRIPTS, "utils_samples.R"))

report <- file.path(DIRS$qc, "inventory_report.txt")
sink(report, split = TRUE)

cat("============================================================\n")
cat(" INVENTORY\n")
cat(" ", format(Sys.time()), "\n")
cat("============================================================\n\n")

## ------------------------------------------------------------
## 1. Find and parse files
## ------------------------------------------------------------
map  <- read_sample_map()
info <- index_raw_fastq(DIRS$raw, map)

cat("--- 1. FILE COUNTS ---\n")
cat(sprintf("  FASTQ files matched to the sample map : %d\n", nrow(info)))
cat(sprintf("  total size                            : %.2f GB\n\n",
            sum(info$size_mb) / 1024))

## ------------------------------------------------------------
## 2. Samples
## ------------------------------------------------------------
cat("--- 2. SAMPLES ---\n")
found <- sort(unique(info$sample))
cat(sprintf("  samples found    : %d (expected %d)\n", length(found), EXPECTED_N))
absent <- setdiff(map$sample_id, found)
if (length(absent)) {
  cat("  ** WARNING: samples in the map with no FASTQ files:\n")
  cat("     ", paste(absent, collapse = ", "), "\n")
}
cat("\n")

## ------------------------------------------------------------
## 3. R1 / R2 pairing
## ------------------------------------------------------------
cat("--- 3. PAIRING CHECK ---\n")
pair_tab <- table(info$sample, info$read)
bad <- rownames(pair_tab)[pair_tab[, "1"] != 1 | pair_tab[, "2"] != 1]
if (length(bad)) {
  cat("  ** WARNING: these samples do not have exactly one R1 and one R2:\n")
  print(pair_tab[bad, , drop = FALSE])
} else {
  cat("  OK: every sample has exactly one R1 and one R2.\n")
}
cat("\n")

## ------------------------------------------------------------
## 4. Read length and primer presence (subsample)
## ------------------------------------------------------------
cat("--- 4. READ LENGTH AND PRIMER PRESENCE ---\n")
cat("    (20,000 reads sampled per file, primers sought in first 40 bp)\n\n")

## probe six samples spread across the sample list
probe_samples <- unique(found[round(seq(1, length(found), length.out = 6))])

check_primer <- function(path, primer, n = 20000) {
  fs <- FastqStreamer(path, n = n)
  on.exit(close(fs))
  rd <- yield(fs)
  if (length(rd) == 0) return(NULL)
  sq  <- sread(rd)
  len <- width(sq)
  win <- narrow(sq, start = 1, end = pmin(len, 40))
  hits <- vcountPattern(DNAString(primer), win,
                        fixed = FALSE, max.mismatch = 2)
  list(len_med = median(len), pct_hit = 100 * mean(hits > 0))
}

res <- data.frame()
for (s in probe_samples) {
  r1 <- info$path[info$sample == s & info$read == "1"][1]
  r2 <- info$path[info$sample == s & info$read == "2"][1]
  if (is.na(r1) || is.na(r2)) next
  a <- tryCatch(check_primer(r1, FWD_PRIMER), error = function(e) NULL)
  b <- tryCatch(check_primer(r2, REV_PRIMER), error = function(e) NULL)
  if (is.null(a) || is.null(b)) next
  res <- rbind(res, data.frame(
    sample     = s,
    R1_len_med = a$len_med,
    R1_FWD_pct = round(a$pct_hit, 1),
    R2_len_med = b$len_med,
    R2_REV_pct = round(b$pct_hit, 1)))
}
print(res, row.names = FALSE)
cat(sprintf("\n  mean 341F detection in R1 : %.1f %%\n", mean(res$R1_FWD_pct)))
cat(sprintf("  mean 805R detection in R2 : %.1f %%\n\n", mean(res$R2_REV_pct)))
cat("  Module 01 makes the trimming decision from its own, larger probe.\n\n")

## ------------------------------------------------------------
## 5. Write sample manifest
## ------------------------------------------------------------
manifest <- pair_files(info)
manifest$R1 <- basename(manifest$R1_raw)
manifest$R2 <- basename(manifest$R2_raw)
manifest <- merge(manifest[, c("sample", "R1", "R2")],
                  map, by.x = "sample", by.y = "sample_id", all.x = TRUE)

out_csv <- file.path(DIRS$meta, "sample_manifest.csv")
write.csv(manifest, out_csv, row.names = FALSE)

cat("--- 5. MANIFEST ---\n")
cat(sprintf("  written : %s (%d samples)\n\n", out_csv, nrow(manifest)))

cat("============================================================\n")
cat(" DONE. Report saved to:\n ", report, "\n")
cat("============================================================\n")

sink()
