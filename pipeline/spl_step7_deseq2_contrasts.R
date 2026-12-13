#!/usr/bin/env Rscript
# spl_step7_deseq2_contrasts.R
# Within-study DESeq2 contrasts for Fig. 6 (stress and developmental responses). Nothing is compared across studies.
# usage: Rscript spl_step7_deseq2_contrasts.R COUNTS.csv SAMPLESHEET.csv VuSPL_gene_table.csv OUTDIR
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly=TRUE); dir.create(a[4], showWarnings=FALSE, recursive=TRUE)
cnt <- read.csv(a[1], check.names=FALSE, row.names=1)
ss  <- read.csv(a[2], stringsAsFactors=FALSE); ss <- ss[ss$run %in% colnames(cnt), ]
cat_ <- read.csv(a[3])
out <- list(); log_ <- list()
de <- function(study, label, design, var, num, den, prep=function(d) d, keep=function(d) rep(TRUE, nrow(d))) {
  r <- tryCatch({
    d <- ss[ss$study == study, ]; d <- prep(d); d <- d[keep(d), ]
    vars <- all.vars(design); for (v in vars) d[[v]] <- factor(d[[v]])
    rownames(d) <- d$run
    d <- d[d[[var]] %in% c(num, den), ]; d <- droplevels(d)
    d[[var]] <- relevel(d[[var]], ref=den)
    m <- round(as.matrix(cnt[, d$run, drop=FALSE])); m <- m[rowSums(m >= 10) >= min(3, ncol(m)), , drop=FALSE]
    dds <- DESeq(DESeqDataSetFromMatrix(m, d[, vars, drop=FALSE], design), quiet=TRUE)
    res <- as.data.frame(results(dds, contrast=c(var, num, den))); res$gene <- rownames(res)
    res$study <- study; res$contrast <- label; res$n_num <- sum(d[[var]] == num); res$n_den <- sum(d[[var]] == den)
    res
  }, error=function(e) { log_[[label]] <<- conditionMessage(e); NULL })
  if (!is.null(r)) { out[[label]] <<- r; cat(sprintf("%-32s %d genes tested, %d with padj<0.05 (%d vs %d samples)\n", label, sum(!is.na(r$padj)), sum(r$padj < 0.05, na.rm=TRUE), r$n_num[1], r$n_den[1])) }
  else cat("FAILED", label, ":", log_[[label]], "\n")
}
# --- heat (PRJDB19806): 4 control vs 4 heat per day, all different genotypes
hp <- function(d) { d$day <- d$timepoint; d }
de("PRJDB19806", "heat_vs_control_all_days", ~ day + condition, "condition", "heat", "control", hp)
for (dd in c("day1","day3","day5")) local({ k <- dd
  de("PRJDB19806", paste0("heat_vs_control_", k), ~ condition, "condition", "heat", "control", hp, function(d) d$day == k) })
# --- humidity (PRJNA1169611): genotype as blocking factor
de("PRJNA1169611", "high_humidity_vs_control", ~ genotype + condition, "condition", "high_humidity", "control")
# --- salt (PRJNA427372): each time vs the 0 h control, genotype as blocking factor
sp <- function(d) { d$tp <- d$timepoint; d }
for (tt in c("6h","12h","24h","48h","78h")) local({ k <- tt
  de("PRJNA427372", paste0("salt_", k, "_vs_0h"), ~ genotype + tp, "tp", k, "0h", sp, function(d) d$tp %in% c("0h", k)) })
# --- germination (PRJNA1176698): propyl gallate vs control, and time in the control seeds
gp <- function(d) { d$tp <- d$timepoint; d }
de("PRJNA1176698", "propyl_gallate_vs_control", ~ tp + condition, "condition", "propyl_gallate", "control", gp)
for (tt in c("32h","48h")) local({ k <- tt
  de("PRJNA1176698", paste0("germination_", k, "_vs_16h_control"), ~ tp, "tp", k, "16h", gp, function(d) d$condition == "control" & d$tp %in% c("16h", k)) })
# --- leaf canopy (PRJNA1179878): growth stage and canopy position
cp <- function(d) { d$stage <- sub(" growth stage.*", "", d$timepoint); d$pos <- sub(" position", "", sub(".*\\|", "", d$timepoint)); d }
de("PRJNA1179878", "canopy_R3_vs_R1", ~ pos + stage, "stage", "R3", "R1", cp)
de("PRJNA1179878", "canopy_top_vs_bottom", ~ stage + pos, "pos", "Top", "Bottom", cp)
de("PRJNA1179878", "canopy_middle_vs_bottom", ~ stage + pos, "pos", "Middle", "Bottom", cp)
# --- not run: phosphate (condition labels are ambiguous: '#NAME?'), drought (1 vs 2 samples, no replication)
all <- do.call(rbind, out); all$gene_id <- sub("^.*\\.", "", all$gene)
write.csv(all[, c("study","contrast","gene_id","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","n_num","n_den")], gzfile(file.path(a[4], "deseq2_contrasts_all_genes.csv.gz")), row.names=FALSE)
v <- all[all$gene_id %in% cat_$locus, ]; v$VuSPL <- cat_$VuSPL[match(v$gene_id, cat_$locus)]
write.csv(v[, c("study","contrast","VuSPL","gene_id","baseMean","log2FoldChange","lfcSE","pvalue","padj","n_num","n_den")], file.path(a[4], "VuSPL_deseq2_contrasts.csv"), row.names=FALSE)
sm <- do.call(rbind, lapply(split(all, all$contrast), function(r) data.frame(study=r$study[1], contrast=r$contrast[1], n_tested=sum(!is.na(r$padj)), n_sig=sum(r$padj < 0.05, na.rm=TRUE), n_sig_lfc1=sum(r$padj < 0.05 & abs(r$log2FoldChange) > 1, na.rm=TRUE), n_num=r$n_num[1], n_den=r$n_den[1])))
write.csv(sm, file.path(a[4], "deseq2_contrast_summary.csv"), row.names=FALSE)
cat("\nVuSPL genes in results:", length(unique(v$VuSPL)), "\n")
