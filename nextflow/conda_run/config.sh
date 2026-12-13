#!/usr/bin/env bash
# Site settings read by grn_run/*.sbatch, grn_run/submit_grn.sh and the conda-based runs.
# Edit the first block for your system; the rest are derived from it. Keep this file in <project>/conda_run/.
SCRATCH=/path/to/your/scratch
PROJ=$SCRATCH/cowpea_SPL_requant_pipeline
ENVS=$SCRATCH/envs                                  # conda environments (spl_wgcna, spl_grn, spl_grnboost, ...)
CONDA_SH=/path/to/miniforge3/etc/profile.d/conda.sh
CLUSTER=YOUR_CLUSTER                                # SLURM cluster name (used for SLURM_CLUSTERS)

OUT=$PROJ/conda_results
SAMPLESHEET=$PROJ/assets/samplesheet.csv            # run,study,group,layout,genotype,tissue,condition,timepoint,replicate
FASTQ=$PROJ/results/sra
PROTEOMES=$PROJ/results/proteomes
SPL_LOCI=$PROJ/assets/spl_loci.txt
REF=$PROJ/assets/ref
GFF3=$REF/vigun.IT97K-499-35.gnm1.ann2.FD7K.gene_models_main.gff3.gz
GENOME=$REF/vigun.IT97K-499-35.gnm1.ann2.FD7K.genome.fa
PROTEIN=$REF/vigun.IT97K-499-35.gnm1.ann2.FD7K.protein.faa.gz
GENE_TABLE=$REF/VuSPL_gene_table.csv               # the 26 VuSPL genes (column 'locus' holds the gene IDs)
BASELINE=$REF/gene_modules.csv
HIST=$REF/hist_tables
export SCRATCH PROJ ENVS CONDA_SH CLUSTER OUT SAMPLESHEET FASTQ PROTEOMES SPL_LOCI REF GFF3 GENOME PROTEIN GENE_TABLE BASELINE HIST
