#!/usr/bin/env Rscript
# FPKM and TPM from a featureCounts count matrix.
#   fpkm_tpm.R counts_matrix.csv gene_lengths.tsv [assignment_summary.csv] [outdir]
args <- commandArgs(trailingOnly = TRUE)
cts <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
len <- read.delim(args[2], header = FALSE, row.names = 1)[, 1, drop = TRUE]
names(len) <- read.delim(args[2], header = FALSE)[, 1]
outdir <- if (length(args) >= 4) args[4] else "."
len <- len[rownames(cts)]
if (anyNA(len)) stop(sum(is.na(len)), " genes in the count matrix have no length")
if (any(len <= 0)) stop("non-positive gene lengths found")

lib <- colSums(cts)
if (length(args) >= 3 && file.exists(args[3])) {
    s <- read.csv(args[3], row.names = 1, check.names = FALSE)
    s$assigned_pct <- NULL
    lib <- rowSums(s)[colnames(cts)]
    message("library size = total alignments per run (assignment_summary.csv)")
} else message("library size = sum of assigned counts")
if (anyNA(lib)) stop("library size missing for some runs")

rpk  <- cts / (len / 1e3)
fpkm <- sweep(rpk, 2, lib / 1e6, "/")
tpm  <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
write.csv(round(fpkm, 4), file.path(outdir, "fpkm_matrix.csv"))
write.csv(round(tpm, 4),  file.path(outdir, "tpm_matrix.csv"))
message("genes: ", nrow(cts), "; runs: ", ncol(cts))
message("TPM column sums (should all be 1e6): ", paste(range(round(colSums(tpm))), collapse = " - "))
