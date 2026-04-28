# SynLethalSexOmics

This is a general, reproducible Nextflow RNA-seq workflow for:

- raw FASTQ/BAM processing through pinned `nf-core/rnaseq`
- TCGA STAR count matrix download with `TCGAbiolinks`
- direct gene count matrix differential expression with DESeq2

The active workflow entry point is:

```bash
nextflow run . --mode <raw|matrix|tcga>
```

See [docs/NEXTFLOW_WORKFLOW.md](docs/NEXTFLOW_WORKFLOW.md) for usage.

## Quick Start

Run the bundled matrix example:

```bash
nextflow run . -profile conda -c workflow/config/matrix.example.config
```

Run a direct matrix DESeq2 analysis:

```bash
nextflow run . \
  -profile conda \
  --mode matrix \
  --counts path/to/counts.csv \
  --metadata path/to/metadata.csv \
  --design '~ batch + condition' \
  --contrast condition,tumor,normal \
  --factor_columns condition,batch \
  --reference_levels condition=normal \
  --outdir results/my_dgea
```

Raw read processing uses the pinned `nf-core/rnaseq` release configured
in `nextflow.config`:

```bash
nextflow run . -profile conda -c workflow/config/raw_nfcore.example.config
```

TCGA mode downloads all sample types by default and classifies tumor/normal from
TCGA sample codes, so projects with `Solid Tissue Normal`, `Blood Derived
Normal`, `Bone Marrow Normal`, or related normal categories can use the same
`condition,tumor,normal` contrast. Codes `01`-`09` and `40` are treated as
tumor; codes `10`-`14` are treated as normal. If the requested TCGA contrast is
not available, for example TCGA-ACC tumor-vs-normal, the workflow fails before
DESeq2 and reports the available condition counts.

Set `--run_deseq2 true` in raw mode to run DESeq2 after nf-core/rnaseq
completes. The workflow auto-detects the merged nf-core length-scaled gene-count
matrix unless you choose another `--raw_deseq_counts` option or use
`--raw_deseq_counts custom --counts path/to/counts.tsv`.

## Directory Structure

```
main.nf
    Nextflow workflow entry point

nextflow.config
    Default parameters and profiles

workflow/
    scripts/
        process-level R tools for DESeq2 and TCGA matrix download

    config/
        example Nextflow config files for raw, matrix, and TCGA modes

    envs/
        conda environment for DESeq2 and TCGAbiolinks

docs/
    Nextflow workflow documentation

tests/
    small count and metadata fixtures for syntax/test runs
```

## Important DESeq2 Note

DESeq2 expects raw or estimated counts. TPM, FPKM, and already-normalized
matrices are intentionally blocked by default because DESeq2 performs its own
normalization and dispersion estimation.

DESeq2 outputs include polished PCA and volcano plots in both PDF and PNG:
`pca.pdf`, `pca.png`, `volcano_plot.pdf`, and `volcano_plot.png`.
It also writes RNA-seq sanity-check plots for library sizes, size factors,
raw-vs-normalized count distributions, transformed count distributions,
dispersion estimates, mean-variance trends, and PCA variance explained.

Advanced DESeq2 settings can be passed through with `dataset_args`,
`deseq_args`, `results_args`, `lfc_shrink_args`, and `transform_args`.

## License

[MIT](https://choosealicense.com/licenses/mit/)
