process MAKE_TRANSCRIPTOME {
    label 'process_low'

    input:
    path gff3
    path genome

    output:
    path "transcripts.fa", emit: transcripts
    path "gentrome.fa"   , emit: gentrome
    path "decoy.txt"     , emit: decoys

    script:
    """
    gffread -w transcripts.fa -g ${genome} ${gff3}
    grep '^>' ${genome} | sed 's/^>//' | awk '{print \$1}' > decoy.txt
    cat transcripts.fa ${genome} > gentrome.fa
    """

    stub:
    """
    touch transcripts.fa gentrome.fa decoy.txt
    """
}

process SALMON_INDEX {
    tag "k${kmer}"
    label 'process_high'

    input:
    path gentrome
    path decoys
    val  kmer

    output:
    path "salmon_index", emit: index

    script:
    """
    salmon index -t ${gentrome} -d ${decoys} -i salmon_index -k ${kmer} -p ${task.cpus} --gencode
    """

    stub:
    """
    mkdir -p salmon_index && touch salmon_index/info.json
    """
}

process SALMON_QUANT {
    tag "${meta.run}"
    label 'process_low'

    input:
    tuple val(meta), path(fastq)
    path index

    output:
    tuple val(meta), path("${meta.run}"), emit: quant

    script:
    def fastq_args = meta.layout == "PAIRED" ? "-1 ${fastq}/${meta.run}_1.fastq.gz -2 ${fastq}/${meta.run}_2.fastq.gz" : "-r ${fastq}/${meta.run}.fastq.gz -l A"
    def ext_args   = task.ext.args ?: '--validateMappings --seqBias --gcBias --posBias'
    """
    salmon quant -i ${index} -p ${task.cpus} \\
        ${ext_args} \\
        ${fastq_args} \\
        -o ${meta.run}
    """

    stub:
    """
    mkdir -p "${meta.run}" && touch "${meta.run}/quant.sf"
    """
}

process MULTIQC_REPORT {
    label 'process_low'

    input:
    path quant_dirs

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data"       , emit: data

    script:
    """
    multiqc ${quant_dirs} --filename multiqc_report.html
    """

    stub:
    """
    touch multiqc_report.html && mkdir -p multiqc_data
    """
}
