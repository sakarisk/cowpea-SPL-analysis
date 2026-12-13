# Cowpea SPL (SBP-box) family: analysis code

Code for the computational analysis of the cowpea (*Vigna unguiculata*) SPL transcription factor family (26 VuSPL genes):
identification, phylogeny, gene structure and motifs, promoter cis-elements and miR156/157 sites, duplication and synteny,
expression atlas, stress and development responses, WGCNA, GRNBoost2 regulator inference, GO enrichment, PPI transfer,
GWAS/QTL overlap, and the manuscript figures.

Manuscript: *(title and DOI to be added)*. Archived release of this repository: *(Zenodo DOI to be added)*.

## Layout

| Folder | Contents |
|---|---|
| `nextflow/` | The project skeleton: Nextflow re-quantification pipeline (`main.nf`, `nextflow.config`, `conf/`, `modules/`, `workflows/`), analysis scripts in `bin/` (tximport, DESeq2, WGCNA sensitivity, GENIE3, GRNBoost2, orthology, specificity tests) and `grn_run/` (SLURM scripts for the GRN runs). Copy its contents into the project folder. |
| `pipeline/` | Cluster step scripts, run in numeric order (below). Kept flat because the scripts call each other by name. |
| `validation/` | GRN validation, GWAS permutation test, small-RNA search and a GRN sensitivity-run helper. |
| `figures/python/` | Figures 1 to 8 in Python (matplotlib), with the small input tables in `data/`. See its own README. |
| `figures/R/` | The same figures in R. See its own README. |
| `env/` | `export_envs.sh` records the exact conda package versions of each environment. |
| `config.sh` | The only file with site-specific paths. Edit it before running anything. |

## Setup

1. Edit `config.sh` (scratch folder, project folder, environments folder).
2. Put your SLURM account in the `#SBATCH --account=YOUR_ACCOUNT` line of each `pipeline/*.sh` script. Partition, time and memory lines are the values used on our cluster and may need changing.
3. Copy `config.sh`, the contents of `nextflow/` and the contents of `pipeline/` into the project folder and submit from there (`mkdir -p logs && sbatch spl_stepN_....sh`). The GRN scripts also read `conda_run/config.sh` (a template is provided; set the same paths and your SLURM cluster name).
4. Create the conda environments from `env/*.yml` (`conda env create -p /path/to/envs/NAME -f env/NAME.yml`).

## Run order

| Step | Script | What it does |
|---|---|---|
| 0 | `download_spl_inputs.sh`, `cowpea_sra_inventory.py` | Fetch reference proteomes and annotation; list the cowpea RNA-seq runs in the SRA |
| 1 | `spl_step1_identify.sh` | HMMER search for the SBP domain (PF03110) in cowpea and four comparison species |
| 2 | `spl_step2_tree.sh` | Alignment and maximum-likelihood tree |
| 3 | `spl_step3_structure_motifs.sh` | Gene structure and conserved motifs |
| 4 | `spl_step4_promoters_mirna.sh` / `.py` | Promoter cis-elements and miR156/157 target sites |
| 5 | `spl_step5_vst_per_study.sh` / `.R` | Variance-stabilised expression per study |
| 6 | `spl_step6_tpm.sh` / `.py` | TPM tables |
| 7 | `spl_step7_deseq2_contrasts.sh` / `.R` | DESeq2 contrasts per study |
| 8a to 8c | `spl_step8a_fetch_string.sh`, `spl_step8b_ppi_transfer.sh`, `spl_step8c_gwas_qtl_overlap.sh` | STRING-based PPI transfer, GWAS and QTL overlap |
| 9 | `spl_step9_salmon_all.sh` (with `spl_step9_salmon_gene.R`, `spl_step9b_tpm_tau.py`) | Salmon gene-level matrices (tximport), per-study VST, DESeq2 contrasts, TPM and Tau |
| GO | `spl_go_clusterprofiler.sh` / `.R` | GO enrichment with clusterProfiler (inputs listed in the R script header) |
| Figures | `figures/python/run_all.sh` or `figures/R/run_all.R` | Figures 1 to 8 |

Salmon quantification (`nextflow/main.nf`, Salmon 1.10.0 with decoy-aware index), the GENIE3 and GRNBoost2 runs (`nextflow/grn_run/`: `submit_grn.sh prep`
then `submit_grn.sh run` for GENIE3, `sbatch grnboost2.sbatch test|full` for GRNBoost2) and the WGCNA sensitivity run (`nextflow/bin/wgcna_sensitivity.R`,
power 14, signed network, minModuleSize 30, merge height 0.25, deepSplit 2, seed 54321) are in `nextflow/`.
`grn_run/grn_config.sh` is the 75-run GRN used in the paper; `grn_config_all146.sh` is the sensitivity run on all runs.

## Software

R 4.5.3, DESeq2 1.50.2, tximport 1.38.2, WGCNA 1.74, clusterProfiler 4.18.4, GO.db 3.22.0, GENIE3 1.32.0, DIAMOND 2.2.9, BLAST+ 2.17.0,
HMMER 3.4, MAFFT 7.526, trimAl 1.5.1, IQ-TREE 3.1.4, MEME 5.5.9, OrthoFinder 2.5.5, iTAK 2.0.7, Salmon 1.10.0, gffread 0.12.7, arboreto 0.1.6 (dask 2024.7.1).
Exact package lists for every environment are in `env/*.yml`.

## Data

The expression data are public (11 BioProjects, 261 Salmon runs, 260 used downstream). Accessions and run-level metadata are in
Additional file 2 of the manuscript. Raw reads, quantification outputs and large derived tables are not stored in this repository.

## Licence

MIT (see `LICENSE`).
