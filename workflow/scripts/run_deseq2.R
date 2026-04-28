#!/usr/bin/env Rscript

help_text <- function() {
  cat("
Flexible DESeq2 runner for raw count matrices.

Required:
  --counts PATH                 Gene-by-sample count matrix.
  --metadata PATH               Sample metadata table.
  --outdir PATH                 Output directory.
  --design '~ batch + group'    DESeq2 design formula.

Common options:
  --gene-id-column gene_id      Column containing gene IDs. Use 'none' to keep row names.
  --sample-column sample_id     Metadata column containing sample IDs.
  --contrast group,treat,ctrl   DESeq2 contrast vector.
  --coef NAME_OR_INDEX          DESeq2 results coefficient name or index.
  --factor-columns a,b          Metadata columns to force to factors.
  --numeric-columns a,b         Metadata columns to force to numeric.
  --reference-levels group=ctrl,batch=A
  --matrix-type raw_counts      raw_counts, estimated_counts, normalized_counts, tpm, or fpkm.

DESeq2 passthrough options:
  --dataset-args 'ignoreRank=TRUE'
  --deseq-args 'fitType=glmGamPoi,sfType=poscounts,test=LRT,reduced=~ batch'
  --results-args 'alpha=0.05,independentFiltering=TRUE,pAdjustMethod=BH,lfcThreshold=1'
  --lfc-shrink-args 'type=apeglm'
  --transform-args 'blind=FALSE'

Filtering and outputs:
  --prefilter-min-count 10
  --prefilter-min-samples 2
  --prefilter-min-total-count 0
  --round-counts auto           auto, true, or false.
  --vst true
  --rlog false
  --shrink-lfc false
  --pca-intgroup group,batch
  --pca-shape-by batch
  --pca-label-samples false
  --pca-ellipse true
  --pca-title 'PCA: vst normalized counts'
  --sig-padj 0.05
  --sig-lfc 0
  --volcano-pvalue-column padj
  --volcano-label-top 20
  --volcano-title 'Differential expression'
  --plot-width 8
  --plot-height 6

Notes:
  DESeq2 expects unnormalized counts. TPM, FPKM, and already-normalized count
  matrices are blocked unless --force-deseq2-on-normalized true is set.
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

as_num <- function(x, default = NULL) {
  if (is.null(x) || identical(x, "")) {
    return(default)
  }
  value <- suppressWarnings(as.numeric(x))
  if (is.na(value)) {
    stop("Expected a numeric value but got: ", x, call. = FALSE)
  }
  value
}

as_int <- function(x, default = NULL) {
  value <- as_num(x, default)
  if (is.null(value)) {
    return(NULL)
  }
  as.integer(value)
}

split_csv <- function(x) {
  if (is.null(x) || identical(trimws(x), "")) {
    character()
  } else {
    items <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    items[nzchar(items)]
  }
}

parse_scalar <- function(x) {
  x <- trimws(x)
  if (identical(x, "")) {
    return("")
  }
  lower <- tolower(x)
  if (lower %in% c("true", "t")) {
    return(TRUE)
  }
  if (lower %in% c("false", "f")) {
    return(FALSE)
  }
  if (lower == "null") {
    return(NULL)
  }
  if (lower == "na") {
    return(NA)
  }
  if (startsWith(x, "~")) {
    return(stats::as.formula(x))
  }
  if ((startsWith(x, "'") && endsWith(x, "'")) ||
      (startsWith(x, "\"") && endsWith(x, "\""))) {
    return(substr(x, 2, nchar(x) - 1))
  }
  numeric_value <- suppressWarnings(as.numeric(x))
  if (!is.na(numeric_value) && grepl("^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$", x)) {
    return(numeric_value)
  }
  x
}

parse_key_values <- function(x) {
  if (is.null(x) || identical(trimws(x), "")) {
    return(list())
  }
  items <- split_csv(x)
  out <- list()
  for (item in items) {
    if (!grepl("=", item, fixed = TRUE)) {
      stop("Expected key=value in passthrough args but got: ", item, call. = FALSE)
    }
    key <- trimws(sub("=.*$", "", item))
    value <- trimws(sub("^[^=]*=", "", item))
    out[[key]] <- parse_scalar(value)
  }
  out
}

resolve_sep <- function(path, sep_arg) {
  sep_arg <- tolower(sep_arg)
  if (sep_arg %in% c("tab", "tsv", "\\t")) {
    return("\t")
  }
  if (sep_arg %in% c("comma", "csv", ",")) {
    return(",")
  }
  if (sep_arg %in% c("space", "whitespace")) {
    return("")
  }
  if (!sep_arg %in% c("auto", "")) {
    return(sep_arg)
  }
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    ","
  } else {
    "\t"
  }
}

read_table_auto <- function(path, sep_arg = "auto") {
  sep <- resolve_sep(path, sep_arg)
  utils::read.table(
    file = path,
    header = TRUE,
    sep = sep,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

write_matrix_csv <- function(mat, path, row_name = "gene_id") {
  df <- data.frame(row_name_tmp = rownames(mat), mat, check.names = FALSE)
  names(df)[1] <- row_name
  utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
}

write_results_csv <- function(res_df, path) {
  df <- data.frame(gene_id = rownames(res_df), res_df, check.names = FALSE)
  utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
}

select_gene_ids <- function(counts_df, gene_col) {
  if (!is.null(gene_col) && !tolower(gene_col) %in% c("none", "rownames", "row.names")) {
    if (!gene_col %in% names(counts_df)) {
      stop("Gene ID column '", gene_col, "' was not found in counts table.", call. = FALSE)
    }
    gene_ids <- as.character(counts_df[[gene_col]])
    counts_df[[gene_col]] <- NULL
    return(list(gene_ids = gene_ids, counts = counts_df))
  }

  if (any(rownames(counts_df) != as.character(seq_len(nrow(counts_df))))) {
    return(list(gene_ids = rownames(counts_df), counts = counts_df))
  }

  first_col <- names(counts_df)[[1]]
  likely_gene_col <- first_col %in% c("gene_id", "gene", "Geneid", "GeneID", "id", "Row.names", "X")
  if (likely_gene_col) {
    gene_ids <- as.character(counts_df[[first_col]])
    counts_df[[first_col]] <- NULL
    return(list(gene_ids = gene_ids, counts = counts_df))
  }

  stop("No gene ID column was provided and row names are not informative.", call. = FALSE)
}

coerce_metadata <- function(metadata, factor_cols, numeric_cols, reference_levels) {
  for (col in numeric_cols) {
    if (!col %in% names(metadata)) {
      stop("Numeric metadata column not found: ", col, call. = FALSE)
    }
    metadata[[col]] <- suppressWarnings(as.numeric(metadata[[col]]))
    if (any(is.na(metadata[[col]]))) {
      stop("Numeric metadata column contains NA after coercion: ", col, call. = FALSE)
    }
  }

  for (col in factor_cols) {
    if (!col %in% names(metadata)) {
      stop("Factor metadata column not found: ", col, call. = FALSE)
    }
    metadata[[col]] <- factor(metadata[[col]])
  }

  for (col in names(metadata)) {
    if (is.character(metadata[[col]]) && !col %in% numeric_cols) {
      metadata[[col]] <- factor(metadata[[col]])
    }
  }

  if (length(reference_levels) > 0) {
    for (entry in reference_levels) {
      if (!grepl("=", entry, fixed = TRUE)) {
        stop("Reference levels must be column=level. Got: ", entry, call. = FALSE)
      }
      col <- trimws(sub("=.*$", "", entry))
      level <- trimws(sub("^[^=]*=", "", entry))
      if (!col %in% names(metadata)) {
        stop("Reference-level metadata column not found: ", col, call. = FALSE)
      }
      available <- levels(factor(metadata[[col]]))
      if (!level %in% available) {
        level_counts <- sort(table(metadata[[col]]), decreasing = TRUE)
        stop(
          "Reference level '", level, "' was not found in metadata column '", col, "'. ",
          "Available levels are: ",
          paste(paste0(names(level_counts), " (n=", as.integer(level_counts), ")"), collapse = ", "),
          call. = FALSE
        )
      }
      metadata[[col]] <- stats::relevel(factor(metadata[[col]]), ref = level)
    }
  }

  droplevels(metadata)
}

validate_contrast <- function(metadata, contrast) {
  if (length(contrast) == 0) {
    return(invisible(TRUE))
  }
  variable <- contrast[[1]]
  treatment <- contrast[[2]]
  control <- contrast[[3]]
  if (!variable %in% names(metadata)) {
    stop("Contrast variable '", variable, "' was not found in metadata.", call. = FALSE)
  }
  values <- factor(metadata[[variable]])
  level_counts <- sort(table(values), decreasing = TRUE)
  missing_levels <- setdiff(c(treatment, control), levels(values))
  if (length(missing_levels) > 0) {
    stop(
      "Contrast level(s) not found for metadata column '", variable, "': ",
      paste(missing_levels, collapse = ", "),
      ". Available levels are: ",
      paste(paste0(names(level_counts), " (n=", as.integer(level_counts), ")"), collapse = ", "),
      ". For TCGA tumor-vs-normal, this usually means the selected project/sample types do not include both tumor and normal samples.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

validate_matrix_type <- function(count_matrix, matrix_type, force_normalized) {
  normalized_types <- c("normalized_counts", "tpm", "fpkm")
  if (matrix_type %in% normalized_types && !force_normalized) {
    stop(
      "DESeq2 should be run on raw or estimated counts, not ",
      matrix_type,
      ". Use raw GDC STAR counts, featureCounts/HTSeq counts, or tximport counts. ",
      "Set --force-deseq2-on-normalized true only if you intentionally want to override this guard.",
      call. = FALSE
    )
  }
  if (any(is.na(count_matrix))) {
    stop("Count matrix contains NA values.", call. = FALSE)
  }
  if (any(count_matrix < 0)) {
    stop("Count matrix contains negative values.", call. = FALSE)
  }
}

handle_noninteger_counts <- function(count_matrix, matrix_type, round_mode) {
  non_integer <- any(abs(count_matrix - round(count_matrix)) > 1e-6)
  if (!non_integer) {
    storage.mode(count_matrix) <- "integer"
    return(count_matrix)
  }

  if (round_mode == "true" || (round_mode == "auto" && matrix_type == "estimated_counts")) {
    warning("Non-integer counts detected; rounding counts before DESeq2.")
    count_matrix <- round(count_matrix)
    storage.mode(count_matrix) <- "integer"
    return(count_matrix)
  }

  stop(
    "Non-integer counts detected. Use --round-counts true, or use tximport upstream ",
    "and provide estimated_counts with --round-counts auto.",
    call. = FALSE
  )
}

safe_pdf <- function(path, code) {
  grDevices::pdf(path)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}

safe_png <- function(path, code, width = 1800, height = 1400, res = 220) {
  grDevices::png(path, width = width, height = height, res = res)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}

save_ggplot <- function(plot, path_base, width = 8, height = 6, dpi = 320) {
  ggplot2::ggsave(
    filename = paste0(path_base, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::pdf
  )
  ggplot2::ggsave(
    filename = paste0(path_base, ".png"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi
  )
}

plot_theme <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#E8EDF3", linewidth = 0.35),
      axis.title = ggplot2::element_text(color = "#1F2937", face = "bold"),
      axis.text = ggplot2::element_text(color = "#374151"),
      plot.title = ggplot2::element_text(color = "#111827", face = "bold", size = base_size + 4),
      plot.subtitle = ggplot2::element_text(color = "#4B5563", size = base_size),
      plot.caption = ggplot2::element_text(color = "#6B7280", size = base_size - 2),
      legend.title = ggplot2::element_text(color = "#1F2937", face = "bold"),
      legend.text = ggplot2::element_text(color = "#374151"),
      legend.position = "right",
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

add_repel_labels <- function(plot, data, label_col, size = 3.2) {
  if (nrow(data) == 0) {
    return(plot)
  }
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    plot +
      ggrepel::geom_text_repel(
        data = data,
        ggplot2::aes_string(label = label_col),
        size = size,
        min.segment.length = 0,
        box.padding = 0.35,
        point.padding = 0.25,
        max.overlaps = Inf,
        seed = 42,
        show.legend = FALSE
      )
  } else {
    plot +
      ggplot2::geom_text(
        data = data,
        ggplot2::aes_string(label = label_col),
        size = size,
        vjust = -0.8,
        show.legend = FALSE
      )
  }
}

matrix_to_long <- function(mat, value_name) {
  df <- as.data.frame(mat, check.names = FALSE)
  df$gene_id <- rownames(mat)
  long <- stats::reshape(
    df,
    varying = setdiff(names(df), "gene_id"),
    v.names = value_name,
    timevar = "sample_id",
    times = setdiff(names(df), "gene_id"),
    idvar = "gene_id",
    direction = "long"
  )
  rownames(long) <- NULL
  long
}

write_plot_data <- function(df, path) {
  utils::write.csv(df, path, row.names = FALSE, quote = TRUE)
}

resolve_results_name <- function(dds, coef_arg) {
  coef_num <- suppressWarnings(as.integer(coef_arg))
  if (!is.na(coef_num) && as.character(coef_num) == coef_arg) {
    rn <- DESeq2::resultsNames(dds)
    if (coef_num < 1 || coef_num > length(rn)) {
      stop("--coef index is outside available DESeq2 results names.", call. = FALSE)
    }
    return(rn[[coef_num]])
  }
  coef_arg
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || any(args %in% c("--help", "-h"))) {
  help_text()
  quit(status = 0)
}

opts <- parse_cli(args)

required <- c("counts", "metadata", "outdir", "design")
missing <- required[!vapply(required, function(x) !is.null(opts[[x]]), logical(1))]
if (length(missing) > 0) {
  stop("Missing required option(s): ", paste(missing, collapse = ", "), call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("Package DESeq2 is required. Install it with BiocManager::install('DESeq2') or use the conda env in workflow/envs.", call. = FALSE)
}

counts_path <- arg(opts, "counts")
metadata_path <- arg(opts, "metadata")
outdir <- arg(opts, "outdir")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

sep <- arg(opts, "sep", "auto")
metadata_sep <- arg(opts, "metadata-sep", sep)
gene_col <- arg(opts, "gene-id-column", "gene_id")
sample_col <- arg(opts, "sample-column", "sample_id")
matrix_type <- tolower(arg(opts, "matrix-type", "raw_counts"))
round_mode <- tolower(arg(opts, "round-counts", "auto"))
if (!round_mode %in% c("auto", "true", "false")) {
  stop("--round-counts must be auto, true, or false.", call. = FALSE)
}

counts_df <- read_table_auto(counts_path, sep)
gene_result <- select_gene_ids(counts_df, gene_col)
gene_ids <- make.unique(gene_result$gene_ids)
counts_df <- gene_result$counts
rownames(counts_df) <- gene_ids

metadata <- read_table_auto(metadata_path, metadata_sep)
if (!sample_col %in% names(metadata)) {
  stop("Sample column '", sample_col, "' was not found in metadata.", call. = FALSE)
}
sample_ids <- as.character(metadata[[sample_col]])
if (anyDuplicated(sample_ids)) {
  stop("Metadata sample IDs are not unique.", call. = FALSE)
}
rownames(metadata) <- sample_ids

missing_from_counts <- setdiff(sample_ids, names(counts_df))
if (length(missing_from_counts) > 0) {
  stop("Metadata samples missing from counts matrix: ", paste(missing_from_counts, collapse = ", "), call. = FALSE)
}
counts_df <- counts_df[, sample_ids, drop = FALSE]

count_matrix <- as.matrix(counts_df)
suppressWarnings(storage.mode(count_matrix) <- "numeric")
if (any(is.na(count_matrix))) {
  stop("Count matrix has non-numeric values after removing the gene ID column.", call. = FALSE)
}

force_normalized <- as_bool(arg(opts, "force-deseq2-on-normalized", "false"))
validate_matrix_type(count_matrix, matrix_type, force_normalized)
count_matrix <- handle_noninteger_counts(count_matrix, matrix_type, round_mode)

factor_cols <- split_csv(arg(opts, "factor-columns", ""))
numeric_cols <- split_csv(arg(opts, "numeric-columns", ""))
reference_levels <- split_csv(arg(opts, "reference-levels", ""))
metadata <- coerce_metadata(metadata, factor_cols, numeric_cols, reference_levels)

design <- stats::as.formula(arg(opts, "design"))
dataset_args <- parse_key_values(arg(opts, "dataset-args", ""))
dds_args <- c(list(countData = count_matrix, colData = metadata, design = design), dataset_args)
dds <- do.call(DESeq2::DESeqDataSetFromMatrix, dds_args)

min_count <- as_int(arg(opts, "prefilter-min-count", "10"))
min_samples <- as_int(arg(opts, "prefilter-min-samples", "2"))
min_total <- as_int(arg(opts, "prefilter-min-total-count", "0"))
keep <- rep(TRUE, nrow(dds))
if (!is.null(min_count) && min_count > 0) {
  keep <- keep & rowSums(DESeq2::counts(dds) >= min_count) >= min_samples
}
if (!is.null(min_total) && min_total > 0) {
  keep <- keep & rowSums(DESeq2::counts(dds)) >= min_total
}
dds <- dds[keep, ]

if (nrow(dds) == 0) {
  stop("No genes remain after prefiltering.", call. = FALSE)
}

deseq_args <- parse_key_values(arg(opts, "deseq-args", ""))
if (!"quiet" %in% names(deseq_args)) {
  deseq_args$quiet <- as_bool(arg(opts, "quiet", "false"))
}
dds <- do.call(DESeq2::DESeq, c(list(object = dds), deseq_args))

results_args <- parse_key_values(arg(opts, "results-args", ""))
alpha <- as_num(arg(opts, "results-alpha", NULL), NULL)
if (!is.null(alpha) && !"alpha" %in% names(results_args)) {
  results_args$alpha <- alpha
}

contrast <- split_csv(arg(opts, "contrast", ""))
coef <- arg(opts, "coef", "")
result_call <- c(list(object = dds), results_args)
if (length(contrast) > 0) {
  if (length(contrast) != 3) {
    stop("--contrast must have exactly three comma-separated values: variable,treatment,control.", call. = FALSE)
  }
  validate_contrast(metadata, contrast)
  result_call$contrast <- contrast
} else if (!identical(coef, "")) {
  result_call$name <- resolve_results_name(dds, coef)
} else {
  rn <- DESeq2::resultsNames(dds)
  if (length(rn) < 2) {
    stop("Could not infer a DESeq2 coefficient. Provide --contrast or --coef.", call. = FALSE)
  }
  result_call$name <- rn[[length(rn)]]
  message("No contrast or coef supplied; using last coefficient: ", result_call$name)
}

res <- do.call(DESeq2::results, result_call)
res_df <- as.data.frame(res)

write_results_csv(res_df, file.path(outdir, "deseq2_results.csv"))
saveRDS(dds, file.path(outdir, "deseq2_dataset.rds"))
saveRDS(res, file.path(outdir, "deseq2_results.rds"))
writeLines(DESeq2::resultsNames(dds), file.path(outdir, "results_names.txt"))

normalized_counts <- DESeq2::counts(dds, normalized = TRUE)
write_matrix_csv(normalized_counts, file.path(outdir, "normalized_counts.csv"))
raw_counts_filtered <- DESeq2::counts(dds, normalized = FALSE)

sig_padj <- as_num(arg(opts, "sig-padj", arg(opts, "results-alpha", "0.05")))
sig_lfc <- as_num(arg(opts, "sig-lfc", "0"))
sig <- res_df[!is.na(res_df$padj) & res_df$padj <= sig_padj & abs(res_df$log2FoldChange) >= sig_lfc, , drop = FALSE]
sig <- sig[order(sig$padj, -abs(sig$log2FoldChange)), , drop = FALSE]
write_results_csv(sig, file.path(outdir, "deseq2_results_significant.csv"))

if (as_bool(arg(opts, "shrink-lfc", "false"))) {
  shrink_args <- parse_key_values(arg(opts, "lfc-shrink-args", ""))
  shrink_call <- c(list(dds = dds, res = res), shrink_args)
  shrink_coef <- arg(opts, "shrink-coef", coef)
  if (!identical(shrink_coef, "")) {
    shrink_coef_num <- suppressWarnings(as.integer(shrink_coef))
    shrink_call$coef <- if (!is.na(shrink_coef_num) && as.character(shrink_coef_num) == shrink_coef) shrink_coef_num else shrink_coef
  } else if (length(contrast) > 0) {
    shrink_call$contrast <- contrast
  } else if (!is.null(result_call$name)) {
    shrink_call$coef <- result_call$name
  }
  shrink_res <- do.call(DESeq2::lfcShrink, shrink_call)
  shrink_df <- as.data.frame(shrink_res)
  write_results_csv(shrink_df, file.path(outdir, "deseq2_results_lfc_shrunken.csv"))
  saveRDS(shrink_res, file.path(outdir, "deseq2_results_lfc_shrunken.rds"))
}

transform_args <- parse_key_values(arg(opts, "transform-args", ""))
if (!"blind" %in% names(transform_args)) {
  transform_args$blind <- as_bool(arg(opts, "transform-blind", "false"))
}

vst_obj <- NULL
if (as_bool(arg(opts, "vst", "true"))) {
  vst_obj <- do.call(DESeq2::vst, c(list(object = dds), transform_args))
  write_matrix_csv(SummarizedExperiment::assay(vst_obj), file.path(outdir, "vst_counts.csv"))
  saveRDS(vst_obj, file.path(outdir, "vst_dataset.rds"))
}

if (as_bool(arg(opts, "rlog", "false"))) {
  rlog_obj <- do.call(DESeq2::rlog, c(list(object = dds), transform_args))
  write_matrix_csv(SummarizedExperiment::assay(rlog_obj), file.path(outdir, "rlog_counts.csv"))
  saveRDS(rlog_obj, file.path(outdir, "rlog_dataset.rds"))
  if (is.null(vst_obj)) {
    vst_obj <- rlog_obj
  }
}

plot_obj <- vst_obj
pca_intgroup <- split_csv(arg(opts, "pca-intgroup", ""))
if (length(pca_intgroup) == 0) {
  design_vars <- all.vars(design)
  pca_intgroup <- design_vars[design_vars %in% names(metadata)]
}
if (!is.null(plot_obj) && length(pca_intgroup) > 0) {
  pca_mat <- t(SummarizedExperiment::assay(plot_obj))
  pca <- stats::prcomp(pca_mat, scale. = FALSE)
  percent_var <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
  pca_metadata <- as.data.frame(SummarizedExperiment::colData(plot_obj), stringsAsFactors = FALSE)
  pca_metadata <- pca_metadata[, setdiff(names(pca_metadata), sample_col), drop = FALSE]
  pca_data <- data.frame(
    sample_id = rownames(pca_metadata),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    pca_metadata,
    check.names = FALSE
  )
  utils::write.csv(pca_data, file.path(outdir, "pca_coordinates.csv"), row.names = TRUE)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    group_col <- pca_intgroup[[1]]
    shape_col <- arg(opts, "pca-shape-by", ifelse(length(pca_intgroup) >= 2, pca_intgroup[[2]], ""))
    pca_title <- arg(opts, "pca-title", "PCA: transformed expression")
    pca_ellipse <- as_bool(arg(opts, "pca-ellipse", "true"))
    pca_label_samples <- as_bool(arg(opts, "pca-label-samples", "false"))
    aes_args <- list(x = "PC1", y = "PC2", color = group_col)
    if (!identical(shape_col, "") && shape_col %in% names(pca_data)) {
      aes_args$shape <- shape_col
    }
    p <- ggplot2::ggplot(pca_data, do.call(ggplot2::aes_string, aes_args))
    if (pca_ellipse && group_col %in% names(pca_data) && min(table(pca_data[[group_col]])) >= 3) {
      p <- p + ggplot2::stat_ellipse(
        ggplot2::aes_string(group = group_col),
        type = "norm",
        linewidth = 0.5,
        alpha = 0.75,
        show.legend = FALSE
      )
    }
    p <- p +
      ggplot2::geom_point(size = 3.6, alpha = 0.92, stroke = 0.8) +
      ggplot2::scale_color_brewer(palette = "Dark2") +
      ggplot2::xlab(paste0("PC1: ", percent_var[[1]], "% variance")) +
      ggplot2::ylab(paste0("PC2: ", percent_var[[2]], "% variance")) +
      ggplot2::labs(
        title = pca_title,
        subtitle = paste("Color:", group_col, ifelse(!identical(shape_col, ""), paste("| Shape:", shape_col), "")),
        caption = paste("Transformed matrix:", ifelse(as_bool(arg(opts, "rlog", "false")), "rlog/vst", "vst"))
      ) +
      plot_theme()
    if (pca_label_samples) {
      p <- add_repel_labels(p, pca_data, "sample_id", size = 3)
    }
    save_ggplot(
      p,
      file.path(outdir, "pca"),
      width = as_num(arg(opts, "plot-width", "8")),
      height = as_num(arg(opts, "plot-height", "6"))
    )
  } else {
    safe_pdf(file.path(outdir, "pca.pdf"), {
      plot(pca_data$PC1, pca_data$PC2, xlab = "PC1", ylab = "PC2", pch = 19)
    })
  }
}

safe_pdf(file.path(outdir, "ma_plot.pdf"), {
  DESeq2::plotMA(res, ylim = c(-5, 5))
})

if (requireNamespace("ggplot2", quietly = TRUE)) {
  volcano_df <- res_df
  volcano_df$gene_id <- rownames(res_df)
  volcano_p_col <- arg(opts, "volcano-pvalue-column", "padj")
  if (!volcano_p_col %in% names(volcano_df)) {
    stop("--volcano-pvalue-column must be one of the DESeq2 result columns. Got: ", volcano_p_col, call. = FALSE)
  }
  volcano_df$plot_pvalue <- volcano_df[[volcano_p_col]]
  min_nonzero_p <- suppressWarnings(min(volcano_df$plot_pvalue[volcano_df$plot_pvalue > 0], na.rm = TRUE))
  if (!is.finite(min_nonzero_p)) {
    min_nonzero_p <- 1e-300
  }
  volcano_df$plot_pvalue[volcano_df$plot_pvalue == 0] <- min_nonzero_p
  volcano_df$minus_log10_pvalue <- -log10(volcano_df$plot_pvalue)
  volcano_df$minus_log10_pvalue[!is.finite(volcano_df$minus_log10_pvalue)] <- NA
  volcano_df$direction <- "Not significant"
  volcano_df$direction[!is.na(volcano_df[[volcano_p_col]]) &
    volcano_df[[volcano_p_col]] <= sig_padj &
    volcano_df$log2FoldChange >= sig_lfc] <- "Up"
  volcano_df$direction[!is.na(volcano_df[[volcano_p_col]]) &
    volcano_df[[volcano_p_col]] <= sig_padj &
    volcano_df$log2FoldChange <= -sig_lfc] <- "Down"
  volcano_df$significant <- !is.na(volcano_df[[volcano_p_col]]) &
    volcano_df[[volcano_p_col]] <= sig_padj &
    abs(volcano_df$log2FoldChange) >= sig_lfc
  volcano_label_top <- as_int(arg(opts, "volcano-label-top", "20"))
  volcano_labels <- volcano_df[volcano_df$significant & !is.na(volcano_df$minus_log10_pvalue), , drop = FALSE]
  if (nrow(volcano_labels) > 0 && volcano_label_top > 0) {
    volcano_labels$rank_score <- volcano_labels$minus_log10_pvalue * abs(volcano_labels$log2FoldChange)
    volcano_labels <- volcano_labels[order(volcano_labels$rank_score, decreasing = TRUE), , drop = FALSE]
    volcano_labels <- head(volcano_labels, volcano_label_top)
  } else {
    volcano_labels <- volcano_labels[FALSE, , drop = FALSE]
  }
  utils::write.csv(volcano_labels, file.path(outdir, "volcano_labeled_genes.csv"), row.names = FALSE)
  volcano_title <- arg(opts, "volcano-title", "Differential expression")
  subtitle <- paste0(
    "Thresholds: |log2FC| >= ", sig_lfc,
    ", ", volcano_p_col, " <= ", sig_padj,
    " | Significant genes: ", sum(volcano_df$significant, na.rm = TRUE)
  )
  p <- ggplot2::ggplot(
    volcano_df,
    ggplot2::aes(x = log2FoldChange, y = minus_log10_pvalue, color = direction)
  ) +
    ggplot2::geom_point(alpha = 0.72, size = 1.35, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = c(-sig_lfc, sig_lfc), linetype = "dashed", color = "#9CA3AF", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = -log10(sig_padj), linetype = "dashed", color = "#9CA3AF", linewidth = 0.4) +
    ggplot2::scale_color_manual(
      values = c("Down" = "#2563EB", "Not significant" = "#A3AAB5", "Up" = "#DC2626"),
      breaks = c("Up", "Down", "Not significant")
    ) +
    ggplot2::xlab("log2 fold change") +
    ggplot2::ylab(paste0("-log10(", volcano_p_col, ")")) +
    ggplot2::labs(title = volcano_title, subtitle = subtitle, color = NULL) +
    plot_theme()
  p <- add_repel_labels(p, volcano_labels, "gene_id", size = 3)
  save_ggplot(
    p,
    file.path(outdir, "volcano_plot"),
    width = as_num(arg(opts, "plot-width", "8")),
    height = as_num(arg(opts, "plot-height", "6"))
  )
}

sample_qc <- data.frame(
  sample_id = colnames(dds),
  library_size = colSums(DESeq2::counts(dds)),
  size_factor = DESeq2::sizeFactors(dds),
  row.names = NULL,
  check.names = FALSE
)
utils::write.csv(sample_qc, file.path(outdir, "sample_qc.csv"), row.names = FALSE)
utils::write.csv(
  sample_qc[, c("sample_id", "size_factor"), drop = FALSE],
  file.path(outdir, "size_factors.csv"),
  row.names = FALSE
)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_width <- as_num(arg(opts, "plot-width", "8"))
  plot_height <- as_num(arg(opts, "plot-height", "6"))
  qc_plot_height <- max(plot_height, 6)
  qc_plot_width <- max(plot_width, 8)

  qc_sample <- sample_qc
  qc_sample$library_size_millions <- qc_sample$library_size / 1e6
  write_plot_data(qc_sample, file.path(outdir, "qc_sample_library_size_factors.csv"))

  library_plot <- ggplot2::ggplot(qc_sample, ggplot2::aes(x = stats::reorder(sample_id, library_size), y = library_size_millions)) +
    ggplot2::geom_col(fill = "#2563EB", alpha = 0.85, width = 0.75) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Raw library sizes",
      subtitle = "Total filtered counts per sample",
      x = NULL,
      y = "Library size (millions of counts)"
    ) +
    plot_theme()
  save_ggplot(library_plot, file.path(outdir, "qc_library_sizes"), width = qc_plot_width, height = qc_plot_height)

  size_factor_plot <- ggplot2::ggplot(qc_sample, ggplot2::aes(x = stats::reorder(sample_id, size_factor), y = size_factor)) +
    ggplot2::geom_hline(yintercept = 1, color = "#6B7280", linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_col(fill = "#059669", alpha = 0.85, width = 0.75) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "DESeq2 size factors",
      subtitle = "Samples far from 1 may have different sequencing depth or composition",
      x = NULL,
      y = "Size factor"
    ) +
    plot_theme()
  save_ggplot(size_factor_plot, file.path(outdir, "qc_size_factors"), width = qc_plot_width, height = qc_plot_height)

  raw_long <- matrix_to_long(log2(raw_counts_filtered + 1), "log2_count")
  norm_long <- matrix_to_long(log2(normalized_counts + 1), "log2_count")
  raw_long$matrix <- "Raw counts"
  norm_long$matrix <- "DESeq2 normalized counts"
  count_dist <- rbind(raw_long, norm_long)
  write_plot_data(count_dist, file.path(outdir, "qc_count_distributions_long.csv"))

  count_boxplot <- ggplot2::ggplot(count_dist, ggplot2::aes(x = sample_id, y = log2_count, fill = matrix)) +
    ggplot2::geom_boxplot(outlier.size = 0.25, linewidth = 0.25, alpha = 0.85) +
    ggplot2::facet_wrap(~matrix, ncol = 1, scales = "free_y") +
    ggplot2::labs(
      title = "Raw vs DESeq2-normalized count distributions",
      subtitle = "Boxplots should become more comparable after size-factor normalization",
      x = NULL,
      y = "log2(count + 1)"
    ) +
    plot_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1)) +
    ggplot2::guides(fill = "none")
  save_ggplot(count_boxplot, file.path(outdir, "qc_raw_vs_normalized_boxplots"), width = max(10, qc_plot_width), height = max(8, qc_plot_height))

  mean_raw <- rowMeans(raw_counts_filtered)
  var_raw <- apply(raw_counts_filtered, 1, stats::var)
  mean_norm <- rowMeans(normalized_counts)
  var_norm <- apply(normalized_counts, 1, stats::var)
  mean_var <- rbind(
    data.frame(gene_id = rownames(raw_counts_filtered), mean = mean_raw, variance = var_raw, matrix = "Raw counts"),
    data.frame(gene_id = rownames(normalized_counts), mean = mean_norm, variance = var_norm, matrix = "DESeq2 normalized counts")
  )
  mean_var$log10_mean <- log10(mean_var$mean + 1)
  mean_var$log10_variance <- log10(mean_var$variance + 1)
  write_plot_data(mean_var, file.path(outdir, "qc_mean_variance.csv"))

  mean_var_plot <- ggplot2::ggplot(mean_var, ggplot2::aes(x = log10_mean, y = log10_variance)) +
    ggplot2::geom_point(alpha = 0.2, size = 0.7, color = "#374151", na.rm = TRUE) +
    ggplot2::facet_wrap(~matrix, ncol = 2) +
    ggplot2::labs(
      title = "Mean-variance relationship",
      subtitle = "RNA-seq counts are expected to show variance increasing with mean",
      x = "log10(mean + 1)",
      y = "log10(variance + 1)"
    ) +
    plot_theme()
  save_ggplot(mean_var_plot, file.path(outdir, "qc_mean_variance"), width = max(10, qc_plot_width), height = qc_plot_height)

  safe_pdf(file.path(outdir, "qc_dispersion_estimates.pdf"), {
    DESeq2::plotDispEsts(dds)
  })
  safe_png(file.path(outdir, "qc_dispersion_estimates.png"), {
    DESeq2::plotDispEsts(dds)
  })

  if (!is.null(plot_obj)) {
    transformed_mat <- SummarizedExperiment::assay(plot_obj)
    transformed_long <- matrix_to_long(transformed_mat, "transformed_count")
    write_plot_data(transformed_long, file.path(outdir, "qc_transformed_distributions_long.csv"))

    transformed_boxplot <- ggplot2::ggplot(transformed_long, ggplot2::aes(x = sample_id, y = transformed_count)) +
      ggplot2::geom_boxplot(fill = "#7C3AED", alpha = 0.82, outlier.size = 0.25, linewidth = 0.25) +
      ggplot2::labs(
        title = "Transformed count distributions",
        subtitle = "VST/rlog values should have broadly comparable sample distributions",
        x = NULL,
        y = "Transformed expression"
      ) +
      plot_theme() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1))
    save_ggplot(transformed_boxplot, file.path(outdir, "qc_transformed_boxplots"), width = max(10, qc_plot_width), height = qc_plot_height)

    pca_qc <- stats::prcomp(t(transformed_mat), scale. = FALSE)
    pca_var <- data.frame(
      PC = paste0("PC", seq_along(pca_qc$sdev)),
      component = seq_along(pca_qc$sdev),
      variance_percent = 100 * (pca_qc$sdev^2 / sum(pca_qc$sdev^2))
    )
    write_plot_data(pca_var, file.path(outdir, "qc_pca_variance_explained.csv"))

    scree_plot <- ggplot2::ggplot(head(pca_var, min(12, nrow(pca_var))), ggplot2::aes(x = component, y = variance_percent)) +
      ggplot2::geom_col(fill = "#F59E0B", alpha = 0.9, width = 0.7) +
      ggplot2::geom_line(color = "#92400E", linewidth = 0.6) +
      ggplot2::geom_point(color = "#92400E", size = 2) +
      ggplot2::scale_x_continuous(breaks = head(pca_var$component, min(12, nrow(pca_var))), labels = head(pca_var$PC, min(12, nrow(pca_var)))) +
      ggplot2::labs(
        title = "PCA variance explained",
        subtitle = "Large early PCs can indicate biology, batch effects, or outliers",
        x = NULL,
        y = "Variance explained (%)"
      ) +
      plot_theme()
    save_ggplot(scree_plot, file.path(outdir, "qc_pca_variance_explained"), width = qc_plot_width, height = qc_plot_height)
  }
}

summary_lines <- c(
  paste("counts:", normalizePath(counts_path, mustWork = FALSE)),
  paste("metadata:", normalizePath(metadata_path, mustWork = FALSE)),
  paste("design:", arg(opts, "design")),
  paste("samples:", ncol(dds)),
  paste("genes_after_filtering:", nrow(dds)),
  paste("significant_genes:", nrow(sig)),
  paste("matrix_type:", matrix_type),
  paste("contrast:", ifelse(length(contrast) > 0, paste(contrast, collapse = ","), "")),
  paste("coef:", ifelse(identical(coef, ""), ifelse(is.null(result_call$name), "", result_call$name), coef))
)
writeLines(summary_lines, file.path(outdir, "analysis_summary.txt"))

writeLines(utils::capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))

message("DESeq2 analysis complete: ", normalizePath(outdir, mustWork = FALSE))
