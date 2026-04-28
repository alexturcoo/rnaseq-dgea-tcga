#!/usr/bin/env Rscript

help_text <- function() {
  cat("
Download TCGA RNA-seq count matrices with TCGAbiolinks.

Required:
  --projects TCGA-BRCA,TCGA-LUAD
  --outdir PATH

Common options:
  --sample-types 'Primary Tumor,Solid Tissue Normal'
                                Optional. Leave empty to keep all TCGA sample types.
  --workflow-type 'STAR - Counts'
  --assay unstranded
  --barcode-file PATH
  --matched-tumor-normal true
  --strip-gene-version true
  --metadata-fields field1,field2
  --require-conditions tumor,normal
                                Optional. Fail early unless these condition levels exist.

Outputs:
  tcga_counts.csv
  tcga_metadata.csv
  tcga_metadata_full.csv
  tcga_download_summary.txt
\n")
}

parse_cli <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop("Unexpected argument: ", key, call. = FALSE)
    }
    name <- sub("^--", "", key)
    if (i == length(args) || startsWith(args[[i + 1]], "--")) {
      out[[name]] <- "true"
      i <- i + 1
    } else {
      out[[name]] <- args[[i + 1]]
      i <- i + 2
    }
  }
  out
}

arg <- function(opts, name, default = NULL) {
  value <- opts[[name]]
  if (is.null(value) || identical(value, "")) {
    default
  } else {
    value
  }
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x) || identical(x, "")) {
    return(default)
  }
  value <- tolower(as.character(x))
  if (value %in% c("true", "t", "1", "yes", "y")) {
    TRUE
  } else if (value %in% c("false", "f", "0", "no", "n")) {
    FALSE
  } else {
    stop("Expected a boolean but got: ", x, call. = FALSE)
  }
}

split_csv <- function(x) {
  if (is.null(x) || identical(trimws(x), "")) {
    character()
  } else {
    items <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    items[nzchar(items)]
  }
}

write_matrix_csv <- function(mat, path, row_name = "gene_id") {
  df <- data.frame(row_name_tmp = rownames(mat), mat, check.names = FALSE)
  names(df)[1] <- row_name
  utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
}

flatten_metadata <- function(df) {
  out <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  for (col in names(out)) {
    if (is.list(out[[col]])) {
      out[[col]] <- vapply(out[[col]], function(x) paste(as.character(x), collapse = ";"), character(1))
    } else {
      out[[col]] <- as.character(out[[col]])
    }
  }
  out
}

strip_versions_and_collapse <- function(mat) {
  ids <- sub("\\.[0-9]+$", "", rownames(mat))
  rowsum(mat, group = ids, reorder = FALSE)
}

infer_condition <- function(metadata) {
  code <- rep(NA_character_, nrow(metadata))
  if ("sample_type_code" %in% names(metadata)) {
    code <- sprintf("%02s", as.character(metadata$sample_type_code))
  } else if ("shortLetterCode" %in% names(metadata)) {
    code_map <- c(
      TP = "01", TR = "02", TB = "03", TRBM = "04", TAP = "05",
      TM = "06", TAM = "07", THOC = "08", TBM = "09",
      NB = "10", NT = "11", NBC = "12", NEBV = "13", NBM = "14"
    )
    code <- unname(code_map[as.character(metadata$shortLetterCode)])
  }
  value <- rep("", nrow(metadata))
  candidates <- c("sample_type", "definition", "shortLetterCode", "sample_type_raw")
  source_col <- candidates[candidates %in% names(metadata)][1]
  if (!is.na(source_col)) {
    value <- as.character(metadata[[source_col]])
  }

  tumor_codes <- c("01", "02", "03", "04", "05", "06", "07", "08", "09", "40")
  normal_codes <- c("10", "11", "12", "13", "14")
  normal_by_code <- !is.na(code) & code %in% normal_codes
  tumor_by_code <- !is.na(code) & code %in% tumor_codes
  normal_by_label <- grepl("normal|nt|nb|nbc|neav|nebv|nbm|blood derived normal|solid tissue normal|buccal cell normal|bone marrow normal", value, ignore.case = TRUE)
  tumor_by_label <- grepl("tumor|tumour|metastatic|tp|tr|tb|tbm|primary blood derived cancer|recurrent blood derived cancer", value, ignore.case = TRUE)

  ifelse(normal_by_code | normal_by_label, "normal", ifelse(tumor_by_code | tumor_by_label, "tumor", value))
}

sample_type_code_from_barcode <- function(sample_ids) {
  ifelse(
    nchar(sample_ids) >= 15,
    substr(sample_ids, 14, 15),
    NA_character_
  )
}

case_id_from_metadata <- function(metadata, sample_ids) {
  for (candidate in c("patient", "case_id", "case_submitter_id", "submitter_id")) {
    if (candidate %in% names(metadata)) {
      value <- as.character(metadata[[candidate]])
      value[!is.na(value) & value != ""] <- substr(value[!is.na(value) & value != ""], 1, 12)
      return(value)
    }
  }
  substr(sample_ids, 1, 12)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || any(args %in% c("--help", "-h"))) {
  help_text()
  quit(status = 0)
}

opts <- parse_cli(args)
if (is.null(opts$projects) || is.null(opts$outdir)) {
  stop("--projects and --outdir are required.", call. = FALSE)
}

if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  stop("Package TCGAbiolinks is required. Install it with BiocManager::install('TCGAbiolinks') or use workflow/envs.", call. = FALSE)
}
if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  stop("Package SummarizedExperiment is required.", call. = FALSE)
}

projects <- split_csv(arg(opts, "projects"))
sample_types <- split_csv(arg(opts, "sample-types", ""))
workflow_type <- arg(opts, "workflow-type", "STAR - Counts")
assay_name <- arg(opts, "assay", "unstranded")
outdir <- arg(opts, "outdir")
gdc_directory <- arg(opts, "gdc-directory", file.path(outdir, "GDCdata"))
metadata_fields <- split_csv(arg(opts, "metadata-fields", ""))
sample_column <- arg(opts, "sample-column", "sample_id")
matched <- as_bool(arg(opts, "matched-tumor-normal", "false"))
strip_gene_version <- as_bool(arg(opts, "strip-gene-version", "false"))
require_conditions <- split_csv(arg(opts, "require-conditions", ""))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(gdc_directory, recursive = TRUE, showWarnings = FALSE)

barcode_file <- arg(opts, "barcode-file", "")
barcodes <- character()
if (!identical(barcode_file, "")) {
  barcodes <- trimws(readLines(barcode_file, warn = FALSE))
  barcodes <- barcodes[barcodes != ""]
}

matrices <- list()
metadata_list <- list()
summary_lines <- character()

for (project in projects) {
  message("Querying ", project)
  query_args <- list(
    project = project,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = workflow_type
  )
  if (length(sample_types) > 0) {
    query_args$sample.type <- sample_types
  }
  if (length(barcodes) > 0) {
    query_args$barcode <- barcodes
  }

  query <- do.call(TCGAbiolinks::GDCquery, query_args)
  TCGAbiolinks::GDCdownload(query, directory = gdc_directory)
  se <- TCGAbiolinks::GDCprepare(query, directory = gdc_directory)

  assay_names <- SummarizedExperiment::assayNames(se)
  if (!assay_name %in% assay_names) {
    stop(
      "Assay '", assay_name, "' not found for ", project,
      ". Available assays: ", paste(assay_names, collapse = ", "),
      call. = FALSE
    )
  }

  mat <- SummarizedExperiment::assay(se, assay_name)
  if (strip_gene_version) {
    mat <- strip_versions_and_collapse(mat)
  }
  storage.mode(mat) <- "numeric"

  metadata <- flatten_metadata(SummarizedExperiment::colData(se))
  metadata[[sample_column]] <- colnames(mat)
  metadata$project_id <- project
  metadata$case_id <- case_id_from_metadata(metadata, colnames(mat))
  metadata$sample_type_code <- sample_type_code_from_barcode(colnames(mat))
  metadata$condition <- infer_condition(metadata)
  metadata$sample_type_raw <- if ("sample_type" %in% names(metadata)) metadata$sample_type else metadata$condition
  rownames(metadata) <- colnames(mat)

  matrices[[project]] <- mat
  metadata_list[[project]] <- metadata
  summary_lines <- c(summary_lines, paste(project, nrow(mat), "genes", ncol(mat), "samples"))
  summary_lines <- c(
    summary_lines,
    paste(project, "sample_types", paste(names(table(metadata$sample_type_raw)), table(metadata$sample_type_raw), sep = "=", collapse = ";")),
    paste(project, "conditions", paste(names(table(metadata$condition)), table(metadata$condition), sep = "=", collapse = ";"))
  )
}

if (length(matrices) == 0) {
  stop("No TCGA matrices were downloaded.", call. = FALSE)
}

common_genes <- Reduce(intersect, lapply(matrices, rownames))
if (length(common_genes) == 0) {
  stop("No common gene IDs were found across projects.", call. = FALSE)
}
if (length(matrices) > 1) {
  summary_lines <- c(summary_lines, paste("common_genes", length(common_genes)))
}

counts <- do.call(cbind, lapply(matrices, function(mat) mat[common_genes, , drop = FALSE]))
metadata_full <- do.call(rbind, metadata_list)
rownames(metadata_full) <- metadata_full[[sample_column]]
metadata_full <- metadata_full[colnames(counts), , drop = FALSE]

if (matched) {
  has_tumor <- tapply(metadata_full$condition == "tumor", metadata_full$case_id, any, na.rm = TRUE)
  has_normal <- tapply(metadata_full$condition == "normal", metadata_full$case_id, any, na.rm = TRUE)
  keep_cases <- names(has_tumor)[has_tumor & has_normal[names(has_tumor)]]
  if (length(keep_cases) == 0) {
    condition_counts <- sort(table(metadata_full$condition), decreasing = TRUE)
    stop(
      "--matched-tumor-normal true was requested, but no cases had both tumor and normal samples. ",
      "Available condition counts are: ",
      paste(paste0(names(condition_counts), " (n=", as.integer(condition_counts), ")"), collapse = ", "),
      call. = FALSE
    )
  }
  keep_samples <- metadata_full$case_id %in% keep_cases
  counts <- counts[, keep_samples, drop = FALSE]
  metadata_full <- metadata_full[keep_samples, , drop = FALSE]
  summary_lines <- c(summary_lines, paste("matched_cases", length(keep_cases)))
}

if (length(require_conditions) > 0) {
  condition_counts <- sort(table(metadata_full$condition), decreasing = TRUE)
  missing_conditions <- setdiff(require_conditions, names(condition_counts))
  if (length(missing_conditions) > 0) {
    stop(
      "TCGA project(s) ", paste(projects, collapse = ", "),
      " do not contain the requested condition level(s): ",
      paste(missing_conditions, collapse = ", "),
      ". Available condition counts are: ",
      paste(paste0(names(condition_counts), " (n=", as.integer(condition_counts), ")"), collapse = ", "),
      ". This usually means the selected TCGA cohort has no normal samples in GDC. ",
      "For tumor-vs-normal DESeq2, choose a TCGA project with normals, add an external normal source such as GTEx, ",
      "or use a different design/contrast that is valid for this cohort.",
      call. = FALSE
    )
  }
}

default_fields <- c(sample_column, "case_id", "project_id", "condition", "sample_type_code", "sample_type_raw", "shortLetterCode", "definition", "gender")
fields <- unique(c(default_fields, metadata_fields))
fields <- fields[fields %in% names(metadata_full)]
metadata_simple <- metadata_full[, fields, drop = FALSE]

if (!sample_column %in% names(metadata_simple)) {
  metadata_simple[[sample_column]] <- rownames(metadata_simple)
}

write_matrix_csv(counts, file.path(outdir, "tcga_counts.csv"))
utils::write.csv(metadata_simple, file.path(outdir, "tcga_metadata.csv"), row.names = FALSE, quote = TRUE)
utils::write.csv(metadata_full, file.path(outdir, "tcga_metadata_full.csv"), row.names = FALSE, quote = TRUE)
writeLines(summary_lines, file.path(outdir, "tcga_download_summary.txt"))

message("TCGA matrix complete: ", normalizePath(outdir, mustWork = FALSE))
