#!/usr/bin/env Rscript
# Corrected-count WGCNA sensitivity for the cowpea SPL paper.
#
# Rebuilds the matched network from offset-corrected Salmon/tximport counts on
# the published 146-run cohort (excludes the atlas QC mixture SRR5648397) using
# the published settings, matches modules to the published 19 non-grey modules,
# and adds one batch-aware variant (study as covariate). This is a sensitivity
# check, not a replacement network and not formal module preservation.

suppressMessages({ library(tximport); library(DESeq2); library(WGCNA); library(limma) })
options(stringsAsFactors = FALSE)
allowWGCNAThreads(2)
set.seed(54321)

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
    i <- match(flag, args)
    if (!is.na(i) && length(args) >= i + 1) args[i + 1] else default
}
quant_dir <- getarg("--quant")
sheet     <- getarg("--samplesheet")
baseline  <- getarg("--baseline")
outdir    <- getarg("--out", ".")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(sheet, stringsAsFactors = FALSE)
## Network cohort: exclude the atlas QC mixture run, as published.
meta_net <- meta[!(meta$run == "SRR5648397"), ]
stopifnot(nrow(meta_net) == 146)

files <- file.path(quant_dir, meta_net$run, "quant.sf")
stopifnot(all(file.exists(files)))
names(files) <- meta_net$run
txi <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no")
colnames(txi$counts) <- colnames(txi$abundance) <- colnames(txi$length) <- meta_net$run

build_net <- function(vst_mat, label) {
    dat <- data.frame(t(vst_mat))                      # samples x genes
    good <- goodSamplesGenes(dat, verbose = 0)
    if (!good$allOK) dat <- dat[good$goodSamples, good$goodGenes]
    message(label, ": kept ", ncol(dat), " genes and ", nrow(dat), " samples (dropped ",
            sum(!good$goodGenes), " genes, ", sum(!good$goodSamples), " samples)")
    ## Published settings: power 14 (signed), minModuleSize 30, merge 0.25,
    ## deepSplit 2, reassign 0, pamRespectsDendro FALSE, seed 54321.
    net <- blockwiseModules(
        dat, power = 14, networkType = "signed", TOMType = "signed",
        corType = "pearson", maxBlockSize = 5000, minModuleSize = 30,
        mergeCutHeight = 0.25, deepSplit = 2, reassignThreshold = 0,
        pamRespectsDendro = FALSE, numericLabels = TRUE, verbose = 0)
    mods <- data.frame(gene = colnames(dat), module = labels2colors(net$colors),
                       variant = label)
    eig <- net$MEs
    colnames(eig) <- sub("^ME", "", colnames(eig))
    list(modules = mods, eig = eig)
}

## Variant A: published cohort, no covariates. Offsets from effective lengths.
dds <- DESeqDataSetFromMatrix(round(txi$counts), meta_net, ~ 1)
nf_dds <- txi$counts / pmax(txi$length, 1)
nf_dds[nf_dds <= 0] <- 1   # zero counts get factor 1, as in tximport_deseq2.R
normalizationFactors(dds) <- nf_dds
dds <- estimateSizeFactors(dds)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
net_a <- build_net(assay(vsd), "corrected_counts")

## Variant B: batch-aware - study as covariate before transformation.
meta_net$study_f <- factor(meta_net$study)
dds_b <- DESeqDataSetFromMatrix(round(txi$counts), meta_net, ~ study_f)
nf_dds_b <- txi$counts / pmax(txi$length, 1)
nf_dds_b[nf_dds_b <= 0] <- 1   # zero counts get factor 1, as in tximport_deseq2.R
normalizationFactors(dds_b) <- nf_dds_b
dds_b <- estimateSizeFactors(dds_b)
vsd_b <- varianceStabilizingTransformation(dds_b, blind = FALSE)
mat_b <- removeBatchEffect(assay(vsd_b), vsd_b$study_f)
net_b <- build_net(mat_b, "study_adjusted")

mods <- rbind(net_a$modules, net_b$modules)
write.csv(mods, file.path(outdir, "modules.csv"), row.names = FALSE, quote = FALSE)

## Match to the published baseline: primary = max |eigencor|; Jaccard reported
## separately. Exact grey excluded from biological matching; grey60 retained.
base <- read.csv(baseline, stringsAsFactors = FALSE)
stopifnot(all(c("gene", "module") %in% names(base)))

match_out <- do.call(rbind, lapply(list(c("corrected_counts", net_a), c("study_adjusted", net_b)), function(spec) {
    lab <- spec[1]; nn <- spec[[2]]
    m <- mods[mods$variant == lab, ]
    eig <- nn$eig
    do.call(rbind, lapply(setdiff(unique(base$module), "grey"), function(bm) {
        bg <- base$gene[base$module == bm]
        elig <- unique(m$gene)
        bg_elig <- bg[bg %in% elig]
        if (length(bg_elig) == 0) return(NULL)
        j <- sapply(setdiff(unique(m$module), "grey"), function(nm) {
            ng <- m$gene[m$module == nm]
            length(intersect(bg_elig, ng)) / length(union(bg_elig, ng))
        })
        best_j <- names(which.max(j))
        cor_bm <- if (bm %in% colnames(eig)) abs(eig[, bm]) else NULL
        data.frame(variant = lab, baseline_module = bm,
                   best_jaccard_module = best_j, jaccard = max(j),
                   eigencor = if (is.null(cor_bm)) NA else cor_bm[best_j],
                   eligible_baseline_genes = length(bg_elig),
                   eligible_fraction = length(bg_elig) / length(bg))
    }))
}))
write.csv(match_out, file.path(outdir, "module_matches.csv"),
          row.names = FALSE, quote = FALSE)

## Module-trait tests, published eligibility rules: trait needs >=4 usable
## observations and nonzero variation; BH within each result table.
traits <- data.frame(run = meta_net$run, study = meta_net$study,
                     group = meta_net$group, check.names = FALSE)
grp <- model.matrix(~ 0 + factor(meta_net$group))
colnames(grp) <- sub("^factor\\(meta_net\\$group\\)", "", colnames(grp))
traits <- cbind(traits, grp)
eig_a <- net_a$eig
traits <- traits[match(rownames(eig_a), traits$run), ]
trait_names <- setdiff(names(traits), c("run", "study", "group"))
pvals <- lapply(trait_names, function(tr) {
    x <- traits[[tr]]
    ok <- !is.na(x)
    if (sum(ok) < 4 || length(unique(x[ok])) < 2) return(NULL)
    apply(eig_a, 2, function(e) {
        suppressWarnings(cor.test(as.numeric(e), as.numeric(x[ok]),
                                  method = "pearson")$p.value)
    })
})
names(pvals) <- trait_names
pvals <- Filter(Negate(is.null), pvals)
if (length(pvals)) {
    pmat <- do.call(cbind, pvals)
    qmat <- matrix(p.adjust(pmat, method = "BH"), nrow = nrow(pmat),
                   dimnames = dimnames(pmat))
    write.csv(data.frame(module = rownames(pmat), pmat, check.names = FALSE),
              file.path(outdir, "module_trait_tests_p.csv"),
              row.names = FALSE, quote = FALSE)
    write.csv(data.frame(module = rownames(qmat), qmat, check.names = FALSE),
              file.path(outdir, "module_trait_tests_q.csv"),
              row.names = FALSE, quote = FALSE)
}

settings <- c(power = "14", networkType = "signed", TOMType = "signed",
              minModuleSize = "30", mergeCutHeight = "0.25", deepSplit = "2",
              seed = "54321", cohort_runs = nrow(meta_net),
              excluded_run = "SRR5648397",
              note = "sensitivity check; not a replacement network or formal preservation")
writeLines(paste0("{\n", paste0('  "', names(settings), '": "', settings, '"',
                                collapse = ",\n"), "\n}"),
           file.path(outdir, "settings.json"))
message("WGCNA sensitivity complete: ", outdir)
