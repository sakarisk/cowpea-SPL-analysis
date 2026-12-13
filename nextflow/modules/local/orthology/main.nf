process ORTHO_RUNNER {
    label 'process_high'

    input:
    path cowpea_proteome
    path proteomes_dir
    path spl_loci

    output:
    path "orthofinder_out/Results_*/Orthogroups/Orthogroups.txt", emit: orthogroups

    script:
    """
    mkdir -p orthofinder_in
    cp -L ${cowpea_proteome} orthofinder_in/Vigna_unguiculata_paper_build.faa
    cp -L ${proteomes_dir}/*.faa orthofinder_in/
    orthofinder -f orthofinder_in -o orthofinder_out -t ${task.cpus} -S diamond -X
    """

    stub:
    """
    mkdir -p orthofinder_out/Results_stub/Orthogroups
    touch orthofinder_out/Results_stub/Orthogroups/Orthogroups.txt
    """
}

process SPL_SUMMARY {
    label 'process_single'

    input:
    path orthogroups
    path spl_loci

    output:
    path "spl_orthogroups.tsv", emit: summary

    script:
    """
    spl_orthogroups.py --orthogroups ${orthogroups} --species Vigna_unguiculata_paper_build --loci ${spl_loci} --out spl_orthogroups.tsv
    """

    stub:
    """
    touch spl_orthogroups.tsv
    """
}
