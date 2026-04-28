# Nextflow RNA-seq Workflow

This repository is now a general RNA-seq workflow for raw preprocessing,
TCGA count-matrix download, and downstream DESeq2 differential expression. The
active workflow entry point is:

```bash
nextflow run . --mode <raw|matrix|tcga>
```

## macOS Conda Setup

If Anaconda was installed with Homebrew on Apple Silicon, Nextflow may not see
`conda` until it is on `PATH`. For a one-off run:

```bash
export PATH="/opt/homebrew/anaconda3/bin:/opt/homebrew/anaconda3/condabin:$PATH"
conda --version
```

Then run the workflow from the same terminal. To make this permanent:

```bash
/opt/homebrew/anaconda3/bin/conda init zsh
conda config --set auto_activate_base false
```

Close and reopen the terminal after `conda init zsh`.

Recent Anaconda installers may also require accepting Terms of Service for the
default Anaconda channels before any environment can be created:

```bash
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
```

The workflow environment itself uses `conda-forge`, `bioconda`, and
`nodefaults`, but Anaconda can still enforce this once for the base installer
configuration.

## Modes

### `raw`

Use this when you have FASTQ files, or pipeline-generated BAM files that should
be reprocessed. This mode delegates raw processing to a pinned nf-core/rnaseq
release and keeps the raw-processing workflow reproducible instead of
reimplementing alignment and QC locally.

It supports the nf-core/rnaseq samplesheet columns:

```csv
sample,fastq_1,fastq_2,strandedness,seq_platform
```

Example:

```bash
nextflow run . \
  -profile conda \
  -c workflow/config/raw_nfcore.example.config
```

Replace the FASTQ paths, FASTA, and GTF in
`workflow/config/raw_nfcore.example.config` first. The child nf-core/rnaseq run
uses `--nfcore_profile docker` by default, so Docker or another nf-core-supported
runtime should be available for the raw branch.

Useful raw parameters:

```bash
--input samplesheet.csv
--fasta genome.fa
--gtf genes.gtf
--aligner star_salmon
--nf_core_version 3.25.0
--nfcore_params save_align_intermeds=true
--nfcore_extra_args '--skip_bigwig'
```

To run DESeq2 after nf-core/rnaseq finishes, provide sample metadata and design
variables, then set `--run_deseq2 true`. The workflow will wait for the raw
preprocessing process, auto-detect the nf-core merged gene-count matrix, and
feed it into DESeq2.

```bash
nextflow run . \
  -profile conda \
  --mode raw \
  --input samplesheet.csv \
  --fasta genome.fa \
  --gtf genes.gtf \
  --metadata metadata.csv \
  --design '~ batch + condition' \
  --contrast condition,treatment,control \
  --factor_columns condition,batch \
  --reference_levels condition=control \
  --run_deseq2 true \
  --outdir results/raw_with_dgea
```

Raw count auto-detection is controlled by:

```bash
--raw_deseq_counts gene_counts_length_scaled
```

Allowed values are `gene_counts`, `gene_counts_scaled`,
`gene_counts_length_scaled`, and `custom`. The default is
`gene_counts_length_scaled`, which matches nf-core/rnaseq's recommended
bias-corrected matrix for direct count-matrix downstream analysis. Use `custom`
with `--counts` if you want to point DESeq2 at a specific matrix yourself.

### `matrix`

Use this when you already have a gene-by-sample raw count matrix. This path
skips read QC, adapter trimming, alignment, and quantification, then runs DESeq2.

Example:

```bash
nextflow run . \
  -profile conda \
  -c workflow/config/matrix.example.config
```

Equivalent direct command:

```bash
nextflow run . \
  -profile conda \
  --mode matrix \
  --counts tests/fixtures/counts.csv \
  --metadata tests/fixtures/metadata.csv \
  --design '~ condition' \
  --contrast condition,treatment,control \
  --factor_columns condition \
  --reference_levels condition=control \
  --outdir results/matrix_run
```

The matrix must contain raw or estimated counts for DESeq2. TPM, FPKM, and
already-normalized counts are blocked by default because DESeq2 estimates its own
size factors and dispersion model from counts.

### `tcga`

Use this when you want to download TCGA GDC STAR count matrices with
TCGAbiolinks and optionally run DESeq2 immediately afterward.

Example:

```bash
nextflow run . \
  -profile conda \
  -c workflow/config/tcga.example.config
```

Useful TCGA parameters:

```bash
--projects TCGA-BRCA,TCGA-LUAD
--sample_types 'Primary Tumor,Solid Tissue Normal,Blood Derived Normal'
--workflow_type 'STAR - Counts'
--assay unstranded
--matched_tumor_normal true
--run_deseq2 true
```

By default `sample_types` is empty, so TCGA mode downloads every available
sample type for the selected project. The metadata builder then assigns
`condition` from the TCGA sample code: `01`-`09` and `40` are treated as tumor,
while `10`-`14` are treated as normal. Other sample types remain in the metadata
but are not silently treated as tumor or normal.

When `--run_deseq2 true` is used with a `condition,treatment,control` contrast,
TCGA mode checks that both requested condition levels exist before starting
DESeq2. For example, TCGA-ACC currently has tumor samples but no TCGA normal
samples, so `--contrast condition,tumor,normal` fails early with a message
listing the available condition counts.

TCGA outputs:

```text
tcga_counts.csv
tcga_metadata.csv
tcga_metadata_full.csv
tcga_download_summary.txt
```

## DESeq2 Customization

The workflow exposes the common DESeq2 decisions directly:

```bash
--design '~ batch + condition'
--contrast condition,tumor,normal
--coef condition_tumor_vs_normal
--factor_columns condition,batch
--numeric_columns age,purity
--reference_levels condition=normal,batch=A
--prefilter_min_count 10
--prefilter_min_samples 3
--results_alpha 0.05
--sig_lfc 1
```

Advanced DESeq2 options are passed through to the underlying DESeq2 calls:

```bash
--dataset_args 'ignoreRank=TRUE'
--deseq_args 'fitType=glmGamPoi,sfType=poscounts,minReplicatesForReplace=7'
--deseq_args 'test=LRT,reduced=~ batch'
--results_args 'independentFiltering=TRUE,pAdjustMethod=BH,cooksCutoff=TRUE,lfcThreshold=1'
--lfc_shrink_args 'type=apeglm,lfcThreshold=1'
--transform_args 'blind=FALSE'
--deseq2_extra_args '--quiet true'
```

This keeps the default command surface small while still allowing DESeq2's
specific parameters to be edited when needed.

Main DESeq2 outputs:

```text
deseq2_results.csv
deseq2_results_significant.csv
normalized_counts.csv
vst_counts.csv
pca_coordinates.csv
pca.pdf
pca.png
ma_plot.pdf
volcano_plot.pdf
volcano_plot.png
volcano_labeled_genes.csv
qc_library_sizes.pdf/png
qc_size_factors.pdf/png
qc_raw_vs_normalized_boxplots.pdf/png
qc_transformed_boxplots.pdf/png
qc_dispersion_estimates.pdf/png
qc_mean_variance.pdf/png
qc_pca_variance_explained.pdf/png
qc_sample_library_size_factors.csv
qc_mean_variance.csv
qc_pca_variance_explained.csv
deseq2_dataset.rds
session_info.txt
```

Plot controls:

```bash
--sig_lfc 1
--sig_padj 0.05
--volcano_pvalue_column padj
--volcano_label_top 25
--volcano_title 'TCGA-CHOL tumor vs normal'
--pca_intgroup condition
--pca_shape_by project_id
--pca_label_samples false
--pca_ellipse true
--pca_title 'TCGA-CHOL PCA'
--plot_width 8
--plot_height 6
```

## Reproducibility Notes

- Raw processing is pinned to `nf-core/rnaseq` `3.25.0` by default.
- Parent workflow R processes can use the conda environment in
  `workflow/envs/rnaseq-dgea.yml`.
- Reference files should be internally consistent. Do not mix Ensembl FASTA with
  UCSC/Gencode-style annotations unless chromosome names and gene IDs are known
  to match.
- For publication-grade runs, save the full Nextflow command, `nextflow.config`,
  conda package export, and `session_info.txt` from DESeq2 outputs.
