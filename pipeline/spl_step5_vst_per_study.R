#!/usr/bin/env Rscript
# spl_step5_vst_per_study.R
# Per-study DESeq2 variance-stabilised matrices from the HISAT2 + featureCounts count matrix.
# Each study is transformed on its own (no cross-study comparison), blind to design.
suppressPackageStartupMessages({library(DESeq2)})
args <- commandArgs(trailingOnly=TRUE)
counts_f <- args[1]; sheet_f <- args[2]; outdir <- args[3]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
cnt <- read.csv(counts_f, check.names=FALSE, row.names=1)
ss  <- read.csv(sheet_f, stringsAsFactors=FALSE)
ss  <- ss[ss$run %in% colnames(cnt), ]
cat("count matrix:", nrow(cnt), "genes x", ncol(cnt), "runs; samplesheet runs found:", nrow(ss), "\n")
summ <- list()
for (st in unique(ss$study)) {
  d <- ss[ss$study==st, ]; grp <- unique(d$group)[1]
  m <- round(as.matrix(cnt[, d$run, drop=FALSE]))
  keep <- rowSums(m >= 10) >= min(3, ncol(m))          # expressed in at least 3 samples (or all, if fewer)
  m <- m[keep, , drop=FALSE]
  dds <- DESeqDataSetFromMatrix(m, data.frame(row.names=d$run, x=factor(rep("all", nrow(d)))), ~1)
  v <- tryCatch(assay(vst(dds, blind=TRUE)),
                error=function(e) assay(varianceStabilizingTransformation(dds, blind=TRUE)))
  f <- file.path(outdir, sprintf("vst_%s_%s.csv", grp, st))
  write.csv(v, f, quote=FALSE)
  summ[[st]] <- data.frame(study=st, group=grp, runs=ncol(m), genes_kept=nrow(m), genes_total=nrow(cnt), file=basename(f))
  cat(st, grp, ncol(m), "runs,", nrow(m), "genes kept\n")
}
write.csv(do.call(rbind, summ), file.path(outdir, "vst_per_study_summary.csv"), row.names=FALSE, quote=FALSE)
