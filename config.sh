#!/usr/bin/env bash
# Site settings for the cluster scripts. Edit the three paths below, then copy this file
# into the project folder (the scripts read ./config.sh from the folder you submit from,
# or the file named in $SPL_CONFIG).
SCRATCH=/path/to/your/scratch                  # big, writable disk; installs, caches and temp files go here
PROJ=$SCRATCH/cowpea_SPL_requant_pipeline      # project folder (Nextflow outputs, assets/, send/)
ENVS=$SCRATCH/envs                             # conda environments (spl_wgcna, spl_ortho, spl_cp, ...)
# short aliases used inside some scripts
S=$SCRATCH; P=$PROJ; E=$ENVS
export SCRATCH PROJ ENVS S P E
# Also set your SLURM account in the "#SBATCH --account=YOUR_ACCOUNT" line of each pipeline/*.sh script.
