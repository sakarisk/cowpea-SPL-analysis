process SRA_DOWNLOAD {
    tag "${meta.run}"
    label 'process_low'

    input:
    tuple val(meta), path(dummy)

    output:
    tuple val(meta), path("${meta.run}"), emit: fastq

    script:
    """
    run="${meta.run}"
    layout="${meta.layout}"

    if [ "\$layout" = "PAIRED" ]; then
        [ -s "\$run/\${run}_1.fastq.gz" ] && [ -s "\$run/\${run}_2.fastq.gz" ] && exit 0
        prefetch "\$run" -O "\$run" --max-size 100G
        fasterq-dump "\$run" -O "\$run" --split-files --threads ${task.cpus}
        pigz -f "\$run/\${run}_1.fastq" "\$run/\${run}_2.fastq"
        gzip -t "\$run/\${run}_1.fastq.gz" "\$run/\${run}_2.fastq.gz"
    else
        [ -s "\$run/\${run}.fastq.gz" ] && exit 0
        prefetch "\$run" -O "\$run" --max-size 100G
        fasterq-dump "\$run" -O "\$run" --threads ${task.cpus}
        pigz -f "\$run/\${run}.fastq"
        gzip -t "\$run/\${run}.fastq.gz"
    fi
    """

    stub:
    """
    mkdir -p "${meta.run}"
    if [ "${meta.layout}" = "PAIRED" ]; then
        touch "${meta.run}/${meta.run}_1.fastq.gz" "${meta.run}/${meta.run}_2.fastq.gz"
    else
        touch "${meta.run}/${meta.run}.fastq.gz"
    fi
    """
}

process PROTEOME_DOWNLOAD {
    label 'process_single'

    input:
    val(x)

    output:
    path "proteomes", emit: proteomes

    script:
    """
    mkdir -p proteomes
    tab=\$(printf '\\t')
    while IFS="\$tab" read -r name url; do
        [ -z "\$name" ] && continue
        case "\$name" in \\#*) continue ;; esac
        if [ ! -s "proteomes/\${name}.faa" ]; then
            # --insecure: some HPC login nodes lack a CA bundle or sit behind
            # SSL inspection; contents are public EnsemblGenomes FASTA files.
            curl -sL --retry 3 --retry-all-errors --insecure "\$url" -o "proteomes/\${name}.faa.gz"
            gunzip -f "proteomes/\${name}.faa.gz"
        fi
    done < ${params.proteome_urls}
    rm -f proteomes/*.faa.gz

    # Strip Ensembl per-transcript version suffixes for gene-level orthogroups.
    for f in proteomes/*.faa; do
        sed -E 's/^([^ ]+)\\.[0-9]+( .*)?/\\1\\2/' "\$f" > "\$f.tmp" && mv "\$f.tmp" "\$f"
    done
    """

    stub:
    """
    mkdir -p proteomes
    awk 'NF && \$1 !~ /^#/{print \$1}' ${params.proteome_urls} | while read -r name; do touch "proteomes/\$name.faa"; done
    """
}
