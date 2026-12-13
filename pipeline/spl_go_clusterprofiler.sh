#!/bin/bash
#SBATCH --job-name=spl_cp
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/spl_cp_%j.out
# spl_go_clusterprofiler.sh
# One-time environment build (run on the LOGIN node, it needs internet; everything goes to scratch):
#   S=${SCRATCH}
#   export CONDA_PKGS_DIRS=$S/conda_pkgs TMPDIR=$S/tmp; mkdir -p $CONDA_PKGS_DIRS $TMPDIR
#   conda create -y -p $S/envs/spl_cp -c conda-forge -c bioconda r-base=4.5 r-dplyr bioconductor-clusterprofiler bioconductor-go.db
#   $S/envs/spl_cp/bin/Rscript -e 'library(clusterProfiler); library(GO.db); cat("ok\n")'
# Then submit from the project folder:  mkdir -p logs && sbatch spl_go_clusterprofiler.sh
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
P=$S/cowpea_SPL_requant_pipeline
export TMPDIR=$S/tmp; mkdir -p $TMPDIR
cd $P
IN=$P/send/go_clusterprofiler_inputs      # put the six input files listed in the R script header here
OUT=$P/send                               # outputs land in send/ with descriptive names
$S/envs/spl_cp/bin/Rscript spl_go_clusterprofiler.R $IN $OUT 2>&1 | tee $OUT/GO_clusterProfiler_run.log
