#!/usr/bin/env nextflow
include { PIPELINE; DOWNLOAD } from './workflows/pipeline'

// Default entry: PIPELINE (offline; quantification, DE, WGCNA, orthology).
// Login-node entry:  nextflow run . -profile apptainer \
//                        -c conf/login_downloads.config \
//                        --run_downloads --input assets/samplesheet.csv \
//                        --outdir results
workflow {
    ch_input = Channel.fromPath(params.input, checkIfExists: true)
    if (params.run_downloads) {
        DOWNLOAD(ch_input)
    } else {
        PIPELINE(ch_input)
    }
}
