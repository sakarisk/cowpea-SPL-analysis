#!/usr/bin/env Rscript
# Offset-corrected differential expression for the cowpea SPL paper.
#
# Replaces the retained rounded counts (countsFromAbundance='no' supplied to
# DESeqDataSetFromMatrix WITHOUT effective-length offsets) with Salmon
# quantifications imported through tximport and analysed with normalization
# factors derived from abundance-derived effective lengths. Designs mirror the
# published per-study analyses exactly; only the count source and offsets change.

suppressMessages({ library(tximport); library(DESeq2) })

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
    i <- match(flag, args)
    if (!is.na(i) && length(args) >= i + 1) args[i + 1] else default
}
quant_dir  <- getarg("--quant")
sheet      <- getarg("--samplesheet")
outdir     <- getarg("--out", ".")
hist_dir   <- getarg("--hist", "")
gene_table    <- getarg("--gene_table", "")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(sheet, stringsAsFactors = FALSE)
stopifnot(nrow(meta) == 147)

files <- file.path(quant_dir, meta$run, "quant.sf")
stopifnot(all(file.exists(files)))
names(files) <- meta$run

txi <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no")
cts <- round(txi$counts)
colnames(txi$length) <- colnames(txi$counts) <- meta$run

vu <- NULL
if (nzchar(gene_table)) {
    cat0 <- read.csv(gene_table, stringsAsFactors = FALSE)
    vu <- cat0$locus
}

run_de <- function(study, formula_chr, contrast_var, ref_level, test_level,
                   out_prefix, extra = NULL, min_filter = 3) {
    d <- meta[meta$study == study, ]
    if (!is.null(extra)) d <- extra(d)
    stopifnot(!any(duplicated(d$run)))
    for (v in all.vars(as.formula(formula_chr)[-2])) {
        if (v %in% names(d)) d[[v]] <- factor(d[[v]])
    }
    d[[contrast_var]] <- relevel(factor(d[[contrast_var]]), ref = ref_level)

    ## filter mirrored from the original scripts: >=10 raw salmon counts in
    ## >=3 samples (canopy study used >=5 of 30 samples)
    sub  <- cts[, d$run]
    keep <- rowSums(sub >= 10) >= min_filter
    sub  <- sub[keep, ]

    lens <- txi$length[, d$run][keep, , drop = FALSE]
    rownames(lens) <- rownames(sub)
    dds <- DESeqDataSetFromMatrix(round(sub), d, as.formula(formula_chr))
    ## effective-length offsets. DESeq2 requires strictly positive
    ## normalization factors; zero-count entries get factor 1 (no offset),
    ## which is likelihood-neutral for an observation with count 0.
    nf <- sub / pmax(lens, 1)
    nf[nf <= 0] <- 1
    normalizationFactors(dds) <- nf
    dds <- DESeq(dds, quiet = TRUE)
    res <- results(dds, contrast = c(contrast_var, test_level, ref_level))
    resdf <- data.frame(gene = rownames(res), as.data.frame(res), check.names = FALSE)
    resdf <- resdf[order(resdf$padj), ]
    write.csv(resdf, file.path(outdir, paste0(out_prefix, "_DE_all.csv")),
              row.names = FALSE, quote = FALSE)
    if (!is.null(vu)) {
        vu_res <- resdf[resdf$gene %in% vu, ]
        write.csv(vu_res, file.path(outdir, paste0(out_prefix, "_DE_VuSPL.csv")),
                  row.names = FALSE, quote = FALSE)
        message(study, " ", test_level, " vs ", ref_level, ": VuSPL rows ",
                nrow(vu_res), "; genome-wide padj<0.05 & |LFC|>1: ",
                sum(resdf$padj < 0.05 & abs(resdf$log2FoldChange) > 1, na.rm = TRUE))
    }
    resdf
}

## Published designs, unchanged:
run_de("PRJDB19806", "~ timepoint + condition", "condition", "control", "heat",
       "PRJDB19806_heat")
run_de("PRJNA1169611", "~ genotype + condition", "condition", "control",
       "high_humidity", "PRJNA1169611_humidity")
run_de("PRJNA1176698", "~ timepoint + condition", "condition", "control",
       "propyl_gallate", "PRJNA1176698_pg")

canopy <- function(d) {
    d <- d[d$group == "dev_canopy", ]
    d$stage <- factor(sub(" growth stage.*", "", d$timepoint), levels = c("R1", "R3"))
    d$position <- factor(sub(" position", "", sub(".*\\|", "", d$timepoint)),
                         levels = c("Bottom", "Middle", "Top"))
    d
}
run_de("PRJNA1179878", "~ stage + position", "position", "Bottom", "Middle",
       "PRJNA1179878_canopy_mid", extra = canopy, min_filter = 5)
run_de("PRJNA1179878", "~ stage + position", "position", "Bottom", "Top",
       "PRJNA1179878_canopy_top", extra = canopy, min_filter = 5)
run_de("PRJNA1179878", "~ stage + position", "stage", "R1", "R3",
       "PRJNA1179878_canopy_stage", extra = canopy, min_filter = 5)

## Old-vs-new comparison: flag VuSPL calls whose padj / |LFC|>=1 status changes.
prefixes <- c("PRJDB19806_heat", "PRJNA1169611_humidity", "PRJNA1176698_pg",
              "PRJNA1179878_canopy_stage", "PRJNA1179878_canopy_mid",
              "PRJNA1179878_canopy_top")
if (nzchar(hist_dir)) {
    changes <- list()
    for (p in prefixes) {
        h_file <- file.path(hist_dir, paste0(p, "_DE_VuSPL.csv"))
        n_file <- file.path(outdir, paste0(p, "_DE_VuSPL.csv"))
        if (!file.exists(h_file) || !file.exists(n_file)) next
        h <- read.csv(h_file, stringsAsFactors = FALSE)
        n <- read.csv(n_file, stringsAsFactors = FALSE)
        ## Both tables key on the locus ID (column 'gene': Vigun0XgNNNNNN);
        ## the historical 'VuSPL' column is a display label (VuSPL25, ...)
        ## carried through to the output, never a merge key.
        hk <- if ("gene" %in% names(h)) "gene" else "VuSPL"
        h_cols <- c(hk, "log2FoldChange", "padj")
        if ("VuSPL" %in% names(h) && hk != "VuSPL") h_cols <- c(h_cols, "VuSPL")
        m <- merge(h[, h_cols],
                   n[, c("gene", "log2FoldChange", "padj")],
                   by.x = hk, by.y = "gene", suffixes = c("_old", "_new"))
        names(m)[names(m) == hk] <- "gene"
        st <- function(lfc, padj) {
            ifelse(is.na(padj), "NA",
            ifelse(padj < 0.05 & abs(lfc) >= 1, "call", "no_call"))
        }
        m$old_status <- st(m$log2FoldChange_old, m$padj_old)
        m$new_status <- st(m$log2FoldChange_new, m$padj_new)
        m$prefix <- rep_len(p, nrow(m))
        lab <- if ("VuSPL" %in% names(m)) "VuSPL" else "gene"
        changes[[p]] <- m[m$old_status != m$new_status,
                          c("prefix", lab, "log2FoldChange_old", "padj_old",
                            "old_status", "log2FoldChange_new", "padj_new", "new_status")]
        names(changes[[p]])[2] <- "VuSPL"
    }
    out <- do.call(rbind, changes)
    if (is.null(out)) out <- data.frame()
    write.csv(out, file.path(outdir, "old_vs_new_call_changes.csv"),
              row.names = FALSE, quote = FALSE)
    message("old-vs-new status changes: ", nrow(out))
}
message("DE stage complete: ", outdir)
