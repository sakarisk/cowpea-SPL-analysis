process TXIMPORT_DESEQ2 {
    label 'process_medium'

    input:
    path quant_dirs, stageAs: 'quant/*'
    path samplesheet
    path hist_tables
    path gene_table

    output:
    path "*.csv", emit: tables

    script:
    def hist = hist_tables ? "--hist ${hist_tables}" : ""
    def cat  = gene_table     ? "--gene_table ${gene_table}" : ""
    """
    tximport_deseq2.R --quant quant --samplesheet ${samplesheet} --out . ${hist} ${cat}
    """

    stub:
    """
    touch deseq2_stub.csv
    """
}

process WGCNA_SENSITIVITY {
    label 'process_medium'

    input:
    path quant_dirs, stageAs: 'quant/*'
    path samplesheet
    path baseline_modules

    output:
    path "*.csv"        , emit: tables
    path "settings.json", emit: settings

    script:
    """
    wgcna_sensitivity.R --quant quant --samplesheet ${samplesheet} --baseline ${baseline_modules} --out .
    """

    stub:
    """
    touch wgcna_stub.csv settings.json
    """
}
