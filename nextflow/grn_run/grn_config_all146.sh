# GENIE3 settings: iTAK TFs as regulators, every expressed gene as a target
GRN_COUNTS=$PROJ/rnaseq_salmon/results/counts_matrix_salmon.csv
GRN_TF_LIST=$PROJ/itak_results/fd7k_TF_list.txt
GRN_WORK=$PROJ/grn_results_salmon_all146
GRN_EXCLUDE="SRR5648397"
GRN_BATCH=study
GRN_MIN_COUNT=10
GRN_MIN_SAMPLES=10
GRN_MAX_TARGETS=0
GRN_N_TREES=1000
GRN_TOP_EDGES=500000
