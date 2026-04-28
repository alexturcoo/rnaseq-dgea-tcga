#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

def blank(value) {
    value == null || value.toString().trim() == ''
}

def requireParam(String name, value) {
    if (blank(value)) {
        throw new IllegalArgumentException("Missing required parameter: --${name}")
    }
}

def shellQuote(value) {
    if (value == null) {
        return "''"
    }
    "'${value.toString().replace("'", "'\\''")}'"
}

def opt(String name, value) {
    blank(value) ? '' : "--${name} ${shellQuote(value)}"
}

def boolOpt(String name, value) {
    value ? "--${name} true" : ''
}

def rawExtraParams(value) {
    blank(value) ? '' : value.toString()
}

def resolveDir(value, fallback) {
    def path = blank(value) ? fallback : value.toString()
    def f = new File(path)
    f.isAbsolute() ? path : "${projectDir}/${path}"
}

def kvParams(value) {
    if (blank(value)) {
        return ''
    }
    value.toString()
        .split(',')
        .collect { it.trim() }
        .findAll { it }
        .collect { item ->
            def parts = item.split('=', 2)
            if (parts.size() != 2 || blank(parts[0])) {
                throw new IllegalArgumentException("Expected key=value in --nfcore_params, got: ${item}")
            }
            def key = parts[0].trim().replaceFirst(/^--/, '')
            def val = parts[1].trim()
            val.equalsIgnoreCase('true') ? "--${key}" : "--${key} ${shellQuote(val)}"
        }
        .join(' ')
}

def deseq2Options(counts, metadata, matrixType) {
    [
        "--counts ${shellQuote(counts)}",
        "--metadata ${shellQuote(metadata)}",
        "--outdir deseq2",
        opt('design', params.design),
        opt('gene-id-column', params.gene_id_column),
        opt('sample-column', params.sample_column),
        opt('contrast', params.contrast),
        opt('coef', params.coef),
        opt('factor-columns', params.factor_columns),
        opt('numeric-columns', params.numeric_columns),
        opt('reference-levels', params.reference_levels),
        opt('matrix-type', matrixType),
        opt('prefilter-min-count', params.prefilter_min_count),
        opt('prefilter-min-samples', params.prefilter_min_samples),
        opt('prefilter-min-total-count', params.prefilter_min_total_count),
        opt('results-alpha', params.results_alpha),
        opt('sig-padj', params.sig_padj),
        opt('sig-lfc', params.sig_lfc),
        opt('round-counts', params.round_counts),
        opt('dataset-args', params.dataset_args),
        opt('deseq-args', params.deseq_args),
        opt('results-args', params.results_args),
        opt('lfc-shrink-args', params.lfc_shrink_args),
        opt('transform-args', params.transform_args),
        opt('pca-intgroup', params.pca_intgroup),
        opt('pca-shape-by', params.pca_shape_by),
        opt('pca-label-samples', params.pca_label_samples),
        opt('pca-ellipse', params.pca_ellipse),
        opt('pca-title', params.pca_title),
        opt('volcano-pvalue-column', params.volcano_pvalue_column),
        opt('volcano-label-top', params.volcano_label_top),
        opt('volcano-title', params.volcano_title),
        opt('plot-width', params.plot_width),
        opt('plot-height', params.plot_height),
        opt('vst', params.vst),
        boolOpt('rlog', params.rlog),
        boolOpt('shrink-lfc', params.shrink_lfc),
        boolOpt('force-deseq2-on-normalized', params.force_deseq2_on_normalized),
        rawExtraParams(params.deseq2_extra_args)
    ].findAll { !blank(it) }.join(' ')
}

def rawCountsPattern() {
    def choice = params.raw_deseq_counts.toString()
    def patterns = [
        gene_counts: '*.merged.gene_counts.tsv',
        gene_counts_scaled: '*.merged.gene_counts_scaled.tsv',
        gene_counts_length_scaled: '*.merged.gene_counts_length_scaled.tsv'
    ]
    if (patterns.containsKey(choice)) {
        return patterns[choice]
    }
    throw new IllegalArgumentException("--raw_deseq_counts must be one of: gene_counts, gene_counts_scaled, gene_counts_length_scaled, custom")
}

def rawMatrixType() {
    if (!blank(params.raw_matrix_type)) {
        return params.raw_matrix_type
    }
    params.raw_deseq_counts == 'gene_counts' || params.raw_deseq_counts == 'custom'
        ? params.matrix_type
        : 'estimated_counts'
}

def tcgaRequiredConditions() {
    if (!params.run_deseq2 || blank(params.contrast)) {
        return ''
    }
    def parts = params.contrast.toString().split(',').collect { it.trim() }.findAll { it }
    parts.size() == 3 && parts[0] == 'condition' ? "${parts[1]},${parts[2]}" : ''
}

def tcgaOptions() {
    [
        opt('projects', params.projects),
        "--outdir tcga",
        opt('sample-types', params.sample_types),
        opt('workflow-type', params.workflow_type),
        opt('assay', params.assay),
        opt('barcode-file', params.barcode_file),
        opt('metadata-fields', params.metadata_fields),
        opt('sample-column', params.sample_column),
        opt('require-conditions', tcgaRequiredConditions()),
        boolOpt('matched-tumor-normal', params.matched_tumor_normal),
        boolOpt('strip-gene-version', params.strip_gene_version),
        rawExtraParams(params.tcga_extra_args)
    ].findAll { !blank(it) }.join(' ')
}

def nfcoreOptions(inputSheet) {
    def outdir = resolveDir(params.raw_outdir, "${params.outdir}/raw_nfcore")
    [
        "--input ${shellQuote(inputSheet)}",
        "--outdir ${shellQuote(outdir)}",
        opt('fasta', params.fasta),
        opt('gtf', params.gtf),
        opt('gff', params.gff),
        opt('genome', params.genome),
        opt('aligner', params.aligner),
        opt('pseudo_aligner', params.pseudo_aligner),
        kvParams(params.nfcore_params),
        rawExtraParams(params.nfcore_extra_args)
    ].findAll { !blank(it) }.join(' ')
}

process RUN_DESEQ2 {
    tag "deseq2"
    label 'r_deseq2'
    publishDir { params.deseq2_outdir ?: "${params.outdir}/deseq2" }, mode: params.publish_mode

    input:
    path counts
    path metadata
    path deseq2_script
    val matrix_type

    output:
    path "deseq2", emit: outdir
    path "deseq2/deseq2_results.csv", emit: results
    path "deseq2/deseq2_results_significant.csv", emit: significant

    script:
    def opts = deseq2Options(counts, metadata, matrix_type)
    """
    Rscript ${deseq2_script} ${opts}
    """
}

process TCGA_DOWNLOAD_MATRIX {
    tag "tcga"
    label 'r_tcga'
    publishDir { params.tcga_outdir ?: "${params.outdir}/tcga" }, mode: params.publish_mode

    input:
    path tcga_script

    output:
    path "tcga", emit: outdir
    path "tcga/tcga_counts.csv", emit: counts
    path "tcga/tcga_metadata.csv", emit: metadata

    script:
    def opts = tcgaOptions()
    """
    Rscript ${tcga_script} ${opts}
    """
}

process NFCORE_RNASEQ {
    tag "nf-core-rnaseq"
    label 'raw_nfcore'

    input:
    path sample_sheet

    output:
    path "raw_nfcore.complete", emit: marker

    script:
    def opts = nfcoreOptions(sample_sheet)
    def resume = params.resume ? '-resume' : ''
    """
    nextflow run nf-core/rnaseq \\
        -r ${shellQuote(params.nf_core_version)} \\
        -profile ${shellQuote(params.nfcore_profile)} \\
        -work-dir nfcore_work \\
        ${resume} \\
        ${opts}

    touch raw_nfcore.complete
    """
}

process FIND_RAW_DGEA_COUNTS {
    tag "raw-dgea-counts"
    label 'raw_counts'
    publishDir { "${params.outdir}/raw_dgea_input" }, mode: params.publish_mode

    input:
    path marker

    output:
    path "raw_dgea_counts.tsv", emit: counts

    script:
    def rawDir = resolveDir(params.raw_outdir, "${params.outdir}/raw_nfcore")
    def customCounts = blank(params.counts) ? '' : resolveDir(params.counts, params.counts)
    def pattern = params.raw_deseq_counts == 'custom' ? '' : rawCountsPattern()
    def rawChoiceQ = shellQuote(params.raw_deseq_counts)
    def rawDirQ = shellQuote(rawDir)
    def customCountsQ = shellQuote(customCounts)
    def patternQ = shellQuote(pattern)
    """
    set -euo pipefail

    if [ ${rawChoiceQ} = 'custom' ]; then
        if [ -z ${customCountsQ} ]; then
            echo "ERROR: --raw_deseq_counts custom requires --counts" >&2
            exit 1
        fi
        cp ${customCountsQ} raw_dgea_counts.tsv
    else
        counts_file=\$(find ${rawDirQ} -type f -name ${patternQ} | sort | head -n 1)
        if [ -z "\${counts_file}" ]; then
            echo "ERROR: Could not find nf-core/rnaseq count matrix matching ${pattern} under ${rawDir}" >&2
            echo "Set --raw_deseq_counts custom --counts /path/to/counts.tsv if your output path differs." >&2
            exit 1
        fi
        cp "\${counts_file}" raw_dgea_counts.tsv
    fi
    """
}

workflow {
    def allowedModes = ['raw', 'matrix', 'tcga']
    if (!allowedModes.contains(params.mode)) {
        throw new IllegalArgumentException("Unknown --mode '${params.mode}'. Choose one of: ${allowedModes.join(', ')}")
    }

    log.info "SynLethalSexOmics RNA-seq workflow"
    log.info "mode          : ${params.mode}"
    log.info "publish mode  : ${params.publish_mode}"

    deseq2_script = Channel.value(file("${projectDir}/workflow/scripts/run_deseq2.R"))
    tcga_script = Channel.value(file("${projectDir}/workflow/scripts/tcga_download_matrix.R"))

    if (params.mode == 'matrix') {
        requireParam('counts', params.counts)
        requireParam('metadata', params.metadata)
        requireParam('design', params.design)

        counts_ch = Channel.value(file(params.counts))
        metadata_ch = Channel.value(file(params.metadata))
        RUN_DESEQ2(counts_ch, metadata_ch, deseq2_script, Channel.value(params.matrix_type))
    }

    if (params.mode == 'tcga') {
        requireParam('projects', params.projects)
        TCGA_DOWNLOAD_MATRIX(tcga_script)

        if (params.run_deseq2) {
            requireParam('design', params.design)
            RUN_DESEQ2(TCGA_DOWNLOAD_MATRIX.out.counts, TCGA_DOWNLOAD_MATRIX.out.metadata, deseq2_script, Channel.value(params.matrix_type))
        }
    }

    if (params.mode == 'raw') {
        requireParam('input', params.input)
        NFCORE_RNASEQ(Channel.value(file(params.input)))

        if (params.run_deseq2) {
            requireParam('metadata', params.metadata)
            requireParam('design', params.design)
            if (params.raw_deseq_counts == 'custom') {
                requireParam('counts', params.counts)
            }
            FIND_RAW_DGEA_COUNTS(NFCORE_RNASEQ.out.marker)
            RUN_DESEQ2(FIND_RAW_DGEA_COUNTS.out.counts, Channel.value(file(params.metadata)), deseq2_script, Channel.value(rawMatrixType()))
        }
    }
}
