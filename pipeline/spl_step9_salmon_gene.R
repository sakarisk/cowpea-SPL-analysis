#!/usr/bin/env Rscript
# spl_step9_salmon_gene.R
# Gene-level counts and TPM from the salmon quant.sf files (all 147 runs), via tximport (sum of transcripts per gene).
# usage: Rscript spl_step9_salmon_gene.R QUANT_DIR OUTDIR [HISAT_COUNTS.csv for a consistency check]
suppressPackageStartupMessages(library(tximport))
a <- commandArgs(trailingOnly=TRUE); qd <- a[1]; out <- a[2]; dir.create(out, showWarnings=FALSE, recursive=TRUE)
runs <- sort(list.dirs(qd, recursive=FALSE, full.names=FALSE)); runs <- runs[file.exists(file.path(qd, runs, "quant.sf"))]
files <- file.path(qd, runs, "quant.sf"); names(files) <- runs
cat("salmon runs:", length(runs), "\n")
tx <- read.delim(files[1])$Name
tx2gene <- data.frame(TXNAME=tx, GENEID=sub("\\.[0-9]+$", "", tx))
cat("transcripts:", length(tx), " genes:", length(unique(tx2gene$GENEID)), "\n")
txi <- tximport(files, type="salmon", tx2gene=tx2gene, countsFromAbundance="no")
write.csv(txi$counts,    file.path(out, "salmon_gene_counts.csv"))
write.csv(txi$abundance, file.path(out, "salmon_gene_TPM.csv"))
cat("gene x run matrix:", dim(txi$counts), "\n")
cat("TPM column sums (should be ~1e6):", head(round(colSums(txi$abundance)), 3), "\n")
cat("VuSPL12 (Vigun04g070166):\n"); g <- grep("Vigun04g070166$", rownames(txi$counts))
if (length(g)) cat("  total reads over runs:", round(sum(txi$counts[g, ]), 1), "| runs with >=5 reads:", sum(txi$counts[g, ] >= 5), "| max TPM:", round(max(txi$abundance[g, ]), 2), "\n")
if (length(a) >= 3 && file.exists(a[3])) {
  h <- read.csv(a[3], check.names=FALSE, row.names=1)
  gg <- intersect(rownames(h), rownames(txi$counts)); rr <- intersect(colnames(h), colnames(txi$counts))
  x <- log10(rowSums(h[gg, rr]) + 1); y <- log10(rowSums(txi$counts[gg, rr]) + 1)
  cat("consistency with HISAT2 counts: genes in both", length(gg), "| runs", length(rr), "| Pearson r of log10 total counts", round(cor(x, y), 3), "\n")
  cat("genes in salmon but not in the HISAT2 matrix:", length(setdiff(rownames(txi$counts), rownames(h))), "\n")
}
