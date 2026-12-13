#!/usr/bin/env nextflow
/*
 * Cowpea SPL re-quantification pipeline.
 *
 * Step order:
 *   DOWNLOAD entry (login node, internet):
 *     1. SRA_DOWNLOAD        per run, 147 runs, layout-aware
 *     2. PROTEOME_DOWNLOAD   seven comparison proteomes (pinned EnsemblPlants URLs)
 *   PIPELINE entry (offline, compute nodes):
 *     3. MAKE_TRANSCRIPTOME  gffread splice + decoys (paper build FD7K)
 *     4. SALMON_INDEX        decoy-aware, k=31
 *     5. SALMON_QUANT        per run; --seqBias --gcBias --posBias
 *     6. MULTIQC_REPORT      Salmon QC across runs
 *     7. TXIMPORT_DESEQ2     tximport counts WITH effective-length offsets;
 *                            published per-study designs; old-vs-new comparison
 *     8. WGCNA_SENSITIVITY   corrected counts, published 146-run cohort and
 *                            settings; batch-aware study-adjusted variant
 *     9. ORTHO_RUNNER        OrthoFinder, cowpea + seven proteomes
 *    10. SPL_SUMMARY         SPL orthogroup table
 */

include { SRA_DOWNLOAD; PROTEOME_DOWNLOAD }   from '../modules/local/download/main'
include { MAKE_TRANSCRIPTOME; SALMON_INDEX; SALMON_QUANT; MULTIQC_REPORT } from '../modules/local/quant/main'
include { TXIMPORT_DESEQ2; WGCNA_SENSITIVITY } from '../modules/local/de_wgcna/main'
include { ORTHO_RUNNER; SPL_SUMMARY }         from '../modules/local/orthology/main'

def require(param, name) {
    if (!param) error "Missing required parameter --${name}"
}

workflow DOWNLOAD {

    take:
    input /* samplesheet.csv */

    main:
    rows_ch = input.splitCsv(header: true, sep: ',')
    SRA_DOWNLOAD(rows_ch.map { row -> tuple([id: row.run, run: row.run, layout: row.layout], []) })
    // --skip_proteome_download: proteomes supplied out-of-band (e.g. pre-published
    // zip) directly into results/proteomes, when the login node cannot reach
    // the Ensembl hosts.
    if (!params.skip_proteome_download) {
        PROTEOME_DOWNLOAD(Channel.value([id: 'proteomes']))
    }

    emit:
    fastq     = SRA_DOWNLOAD.out.fastq
    proteomes = params.skip_proteome_download ? Channel.empty() : PROTEOME_DOWNLOAD.out.proteomes
}

workflow PIPELINE {

    take:
    input /* samplesheet.csv */

    main:
    require(params.ref_gff3, 'ref_gff3')
    require(params.ref_genome, 'ref_genome')
    require(params.ref_protein, 'ref_protein')
    require(params.baseline_modules, 'baseline_modules')

    rows_ch = input.splitCsv(header: true, sep: ',')

    // ------------------------------------------------------------------
    // FASTQ channel: from a previous download run (fastq_dir) or a fresh
    // SRA_DOWNLOAD when run_downloads is enabled (internet available).
    // ------------------------------------------------------------------
    def fastq_ch
    if (params.run_downloads) {
        // An empty staged file satisfies the tuple's second element offline-safe.
        SRA_DOWNLOAD(rows_ch.map { row -> tuple([id: row.run, run: row.run, layout: row.layout], []) })
        fastq_ch = SRA_DOWNLOAD.out.fastq
    } else {
        require(params.fastq_dir, 'fastq_dir')
        fastq_ch = rows_ch
            .map { row -> [id: row.run, run: row.run, layout: row.layout] }
            .map { meta -> tuple(meta, file("${params.fastq_dir}/${meta.run}", checkIfExists: true)) }
    }

    // ------------------------------------------------------------------
    // Index (paper build)
    // ------------------------------------------------------------------
    MAKE_TRANSCRIPTOME(
        file(params.ref_gff3, checkIfExists: true),
        file(params.ref_genome, checkIfExists: true)
    )
    SALMON_INDEX(
        MAKE_TRANSCRIPTOME.out.gentrome,
        MAKE_TRANSCRIPTOME.out.decoys,
        params.salmon_index_kmer
    )

    // ------------------------------------------------------------------
    // Quantify every run
    // ------------------------------------------------------------------
    SALMON_QUANT(fastq_ch, SALMON_INDEX.out.index)

    MULTIQC_REPORT(SALMON_QUANT.out.quant.map { meta, qdir -> qdir }.collect())

    // ------------------------------------------------------------------
    // Offset-corrected DE with the published designs
    // ------------------------------------------------------------------
    TXIMPORT_DESEQ2(
        SALMON_QUANT.out.quant.map { meta, qdir -> qdir }.collect(),
        file(params.input, checkIfExists: true),
        params.hist_tables ? file(params.hist_tables, checkIfExists: true) : [],
        params.vuspl_gene_table ? file(params.vuspl_gene_table, checkIfExists: true) : []
    )

    // ------------------------------------------------------------------
    // Corrected-count WGCNA sensitivity (published cohort and settings)
    // ------------------------------------------------------------------
    WGCNA_SENSITIVITY(
        SALMON_QUANT.out.quant.map { meta, qdir -> qdir }.collect(),
        file(params.input, checkIfExists: true),
        file(params.baseline_modules, checkIfExists: true)
    )

    // ------------------------------------------------------------------
    // Orthology (independent of RNA stages)
    // ------------------------------------------------------------------
    require(params.proteomes_dir, 'proteomes_dir')
    ORTHO_RUNNER(
        file(params.ref_protein, checkIfExists: true),
        file(params.proteomes_dir, checkIfExists: true),
        file(params.spl_loci, checkIfExists: true)
    )
    SPL_SUMMARY(
        ORTHO_RUNNER.out.orthogroups,
        file(params.spl_loci, checkIfExists: true)
    )

    emit:
    quant          = SALMON_QUANT.out.quant
    deseq2         = TXIMPORT_DESEQ2.out.tables
    wgcna          = WGCNA_SENSITIVITY.out.tables
    orthogroups    = ORTHO_RUNNER.out.orthogroups
    spl_orthogroup = SPL_SUMMARY.out.summary
    multiqc        = MULTIQC_REPORT.out.report
}
