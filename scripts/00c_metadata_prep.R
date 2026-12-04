## ============================================================
##  00c_metadata_prep.R
##  Builds the clean sample metadata table used by module 05.
##
##  Reads  : the participant metadata table in metadata/ (.csv,
##           .tsv, .xlsx or .xlsm) with a 'Code' column holding
##           the ENA sample codes (KMUS-001 ... KMUS-098)
##           scripts/samples_ENA.tsv
##  Writes : metadata/sample_data_clean.csv
##           01_qc/sample_summary.txt  (descriptive counts only)
##
##  Per-sample nutritional status is taken from
##  scripts/samples_ENA.tsv. If the metadata table also has a
##  nutritional status column, any disagreement is reported.
##
##  Run with:
##    Rscript "D:/oral data/scripts/00c_metadata_prep.R"
## ============================================================

SCRIPTS <- Sys.getenv("ORAL_SCRIPTS", unset = "D:/oral data/scripts")
source(file.path(SCRIPTS, "config.R"))
source(file.path(SCRIPTS, "utils_samples.R"))

report <- file.path(DIRS$qc, "sample_summary.txt")
sink(report, split = TRUE)

cat("============================================================\n")
cat(" SAMPLE METADATA\n")
cat(" ", format(Sys.time()), "\n")
cat("============================================================\n\n")

map <- read_sample_map()

## ------------------------------------------------------------
## 1. Locate and read the metadata table
## ------------------------------------------------------------
files <- list.files(DIRS$meta, pattern = "\\.(csv|tsv|txt|xlsx|xlsm|xls)$",
                    full.names = TRUE, ignore.case = TRUE)
files <- files[!basename(files) %in% c("sample_data_clean.csv", "sample_manifest.csv")]
if (length(files) == 0) { sink(); stop("No metadata table found in ", DIRS$meta) }

read_table_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xlsm", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Package 'readxl' is needed to read ", basename(path))
    for (s in readxl::excel_sheets(path)) {
      tmp <- try(suppressMessages(readxl::read_excel(path, sheet = s)), silent = TRUE)
      if (!inherits(tmp, "try-error") &&
          any(grepl("^code$", trimws(tolower(names(tmp))))))
        return(as.data.frame(tmp, check.names = FALSE))
    }
    return(NULL)
  }
  sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
  tmp <- read.table(path, sep = sep, header = TRUE, check.names = FALSE,
                    stringsAsFactors = FALSE, quote = "\"", comment.char = "")
  if (any(grepl("^code$", trimws(tolower(names(tmp)))))) tmp else NULL
}

md <- NULL
for (f in files) { md <- read_table_any(f); if (!is.null(md)) break }
if (is.null(md)) { sink(); stop("No metadata table with a 'Code' column in ", DIRS$meta) }
names(md) <- trimws(names(md))
cat("Reading:", basename(f), "\n")
cat("Rows read:", nrow(md), " Columns:", ncol(md), "\n\n")

pick <- function(pattern) {
  hit <- names(md)[grepl(pattern, names(md), ignore.case = TRUE)]
  if (length(hit) == 0) NA_character_ else hit[1]
}
c_code  <- pick("^code$")
c_age   <- pick("agemon|age")
c_sex   <- pick("^sex$")
c_brush <- pick("brush")
c_diet  <- pick("dietary")
c_nut   <- pick("nutritional")
c_anem  <- pick("anemic|anaemic")
c_dmft  <- pick("dmft")
c_carp  <- pick("caries presence")
c_cars  <- pick("caries severity")

## ------------------------------------------------------------
## 2. Build the clean table
## ------------------------------------------------------------
d <- data.frame(sample_id = norm_sample_id(md[[c_code]]), stringsAsFactors = FALSE)
d <- d[!is.na(d$sample_id), , drop = FALSE]
md <- md[!is.na(norm_sample_id(md[[c_code]])), , drop = FALSE]

d$nutritional_status <- map$nutritional_status[match(d$sample_id, map$sample_id)]

col <- function(cn) if (is.na(cn)) NULL else trimws(as.character(md[[cn]]))

if (!is.na(c_age))  d$age_months <- suppressWarnings(as.numeric(md[[c_age]]))
if (!is.na(c_sex))  d$sex <- ifelse(toupper(col(c_sex)) %in% c("M", "MALE"), "Male", "Female")
if (!is.na(c_dmft)) d$dmft <- suppressWarnings(as.numeric(md[[c_dmft]]))
if (!is.na(c_carp)) d$caries <- ifelse(grepl("^y", col(c_carp), ignore.case = TRUE),
                                       "Caries", "Caries-free")
if (!is.na(c_cars)) {
  sev <- col(c_cars)
  d$caries_severity <- ifelse(grepl("free", sev, ignore.case = TRUE), "None",
                       ifelse(grepl("mild", sev, ignore.case = TRUE), "Mild",
                       ifelse(grepl("moderate|severe", sev, ignore.case = TRUE),
                              "Moderate-severe", NA)))
}
if (!is.na(c_anem))  d$anemia <- ifelse(grepl("^non", col(c_anem), ignore.case = TRUE),
                                        "Non-anemic", "Anemic")
if (!is.na(c_brush)) d$brushing <- ifelse(grepl("^y", col(c_brush), ignore.case = TRUE),
                                          "Yes", "No")
if (!is.na(c_diet))  d$diet <- col(c_diet)

## ------------------------------------------------------------
## 3. Restrict to the deposited samples and cross-check
## ------------------------------------------------------------
cat("--- SAMPLES ---\n")
not_in_map <- setdiff(d$sample_id, map$sample_id)
if (length(not_in_map)) {
  cat(sprintf("  rows not in the ENA sample map, ignored : %d\n", length(not_in_map)))
  d <- d[d$sample_id %in% map$sample_id, , drop = FALSE]
}
missing_meta <- setdiff(map$sample_id, d$sample_id)
if (length(missing_meta))
  cat("  ** samples in the ENA map with no metadata row:",
      paste(missing_meta, collapse = ", "), "\n")
cat(sprintf("  samples with metadata : %d (expected %d)\n", nrow(d), EXPECTED_N))

if (!is.na(c_nut)) {
  lab <- col(c_nut)[match(d$sample_id, norm_sample_id(md[[c_code]]))]
  lab <- ifelse(grepl("^non", lab, ignore.case = TRUE), "Non-stunted",
         ifelse(grepl("stunt", lab, ignore.case = TRUE), "Stunted", NA))
  diff <- d$sample_id[!is.na(lab) & lab != d$nutritional_status]
  if (length(diff)) {
    cat("  ** nutritional status in the metadata table differs from\n")
    cat("     samples_ENA.tsv for:", paste(diff, collapse = ", "), "\n")
    cat("     The value in samples_ENA.tsv is used.\n")
  } else {
    cat("  nutritional status agrees with samples_ENA.tsv for all samples\n")
  }
}
cat("\n")

d <- d[order(d$sample_id), , drop = FALSE]

## ------------------------------------------------------------
## 4. Descriptive summary
## ------------------------------------------------------------
cat("--- SUMMARY ---\n\n")
cat(sprintf("  samples : %d\n", nrow(d)))
if (!is.null(d$age_months))
  cat(sprintf("  age, months : median %.0f (range %.0f to %.0f)\n",
              median(d$age_months, na.rm = TRUE),
              min(d$age_months, na.rm = TRUE), max(d$age_months, na.rm = TRUE)))
if (!is.null(d$sex)) { cat("  sex\n"); print(table(d$sex)) }
cat("\n")

## ------------------------------------------------------------
## 5. Write out
## ------------------------------------------------------------
out <- file.path(DIRS$meta, "sample_data_clean.csv")
write.csv(d, out, row.names = FALSE)
cat("--- OUTPUT ---\n")
cat("  written :", out, "\n")
cat("  columns :", paste(names(d), collapse = ", "), "\n\n")

cat("============================================================\n")
cat(" DONE. Report saved to:\n ", report, "\n")
cat("============================================================\n")

sink()
