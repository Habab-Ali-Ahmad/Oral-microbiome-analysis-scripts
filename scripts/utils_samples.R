## ============================================================
##  utils_samples.R
##  Sample indexing shared by 00_inventory.R and 01_qc_primers.R.
##
##  Raw FASTQ files in 00_raw/ may carry either name used by ENA:
##    submitted name : KMUS-088_1.fq.gz / KMUS-088_2.fq.gz
##    ENA run name   : ERR17965600_1.fastq.gz / ERR17965600_2.fastq.gz
##  Run accessions are translated to sample codes through
##  scripts/samples_ENA.tsv, so both naming schemes give the same
##  sample IDs. Files not listed in that table are ignored.
## ============================================================

read_sample_map <- function(path = SAMPLE_MAP) {
  if (!file.exists(path)) stop("Sample map not found: ", path)
  m <- read.delim(path, stringsAsFactors = FALSE)
  need <- c("sample_id", "run_accession", "nutritional_status")
  miss <- setdiff(need, names(m))
  if (length(miss)) stop("Sample map lacks column(s): ", paste(miss, collapse = ", "))
  m
}

norm_sample_id <- function(x) {
  x <- toupper(gsub("[_ ]", "-", trimws(as.character(x))))
  m <- regmatches(x, regexec("^(KMUS)-?0*([0-9]+)", x))
  vapply(m, function(p)
    if (length(p) == 3) sprintf("%s-%03d", p[2], as.integer(p[3]))
    else NA_character_, character(1))
}

index_raw_fastq <- function(dir, map = read_sample_map()) {
  fq <- list.files(dir, pattern = "\\.(fq|fastq)\\.gz$", full.names = TRUE)
  if (length(fq) == 0) stop("No FASTQ files found in ", dir)
  bn <- basename(fq)

  read <- sub("^.*_R?([12])\\.(fq|fastq)\\.gz$", "\\1", bn)
  stem <- sub("_R?[12]\\.(fq|fastq)\\.gz$", "", bn)

  is_run <- grepl("^[EDS]RR[0-9]+$", stem)
  sample <- ifelse(is_run,
                   map$sample_id[match(stem, map$run_accession)],
                   norm_sample_id(stem))

  info <- data.frame(path = fq, file = bn, sample = sample, read = read,
                     size_mb = round(file.size(fq) / 1024^2, 1),
                     stringsAsFactors = FALSE)

  unknown <- is.na(info$sample) | !info$sample %in% map$sample_id
  if (any(unknown)) {
    message("Ignoring ", sum(unknown), " file(s) not listed in the sample map: ",
            paste(head(info$file[unknown], 6), collapse = ", "),
            if (sum(unknown) > 6) " ..." else "")
  }
  info[!unknown, , drop = FALSE]
}

pair_files <- function(info) {
  wide <- reshape(info[, c("sample", "read", "path")],
                  idvar = "sample", timevar = "read", direction = "wide")
  names(wide)[names(wide) == "path.1"] <- "R1_raw"
  names(wide)[names(wide) == "path.2"] <- "R2_raw"
  wide <- wide[order(wide$sample), ]
  rownames(wide) <- NULL
  wide
}
