#!/usr/bin/env Rscript
# All evidence for the SPL-linked regulator candidates in one table.
P <- Sys.getenv("PROJ", unset = getwd())   # project folder (set by config.sh)
W <- file.path(P, "grn_results_itak")
cand <- c("Vigun01g156500", "Vigun03g122900", "Vigun03g220600", "Vigun03g266100", "Vigun03g396500", "Vigun04g036700",
          "Vigun04g037000", "Vigun05g129400", "Vigun05g212300", "Vigun05g262100", "Vigun07g045100", "Vigun07g239200",
          "Vigun07g264500", "Vigun08g106300", "Vigun10g193100")
spl <- trimws(read.csv(file.path(P, "assets/ref/VuSPL_gene_table.csv"))$locus)
expr <- as.matrix(read.csv(gzfile(file.path(W, "expression_input.csv.gz")), row.names = 1, check.names = FALSE))
inp <- readRDS(file.path(W, "grn_input.rds"))
regs <- intersect(inp$regs, rownames(expr)); spl <- intersect(spl, rownames(expr))
meta <- read.csv(file.path(P, "assets/samplesheet.csv")); meta <- meta[match(colnames(expr), meta$run), ]
tb <- table(meta$study); st <- names(tb[tb >= 8])
cat("studies with >= 8 runs:", paste(sprintf("%s (%d)", st, tb[st]), collapse = ", "), "\n")
nonspl <- setdiff(regs, spl)
R <- sapply(st, function(s) {
    k <- meta$study == s
    rowMeans(suppressWarnings(cor(t(expr[nonspl, k]), t(expr[spl, k]))), na.rm = TRUE)
})
med <- apply(R, 1, median, na.rm = TRUE); n03 <- rowSums(R > 0.3, na.rm = TRUE)
rk <- rank(-med, ties.method = "min")
g3 <- read.csv(file.path(W, "final/SPL_regulator_specificity.csv"))
g3 <- g3[order(g3$p_value, -g3$spl_genes_with_regulator), ]; g3$rank <- seq_len(nrow(g3))
gb <- read.csv(file.path(W, "final/SPL_regulator_specificity_grnboost2.csv"))
pcs <- read.csv(file.path(W, "final/SPL_shared_axis_test.csv"))
pcr <- function(k) pcs$rank[pcs$k == k][match(cand, pcs$regulator[pcs$k == k])]
tab <- data.frame(regulator = cand, family = g3$itak_family[match(cand, g3$regulator)],
                  genie3_rank = g3$rank[match(cand, g3$regulator)], grnboost2_rank = gb$rank_gb[match(cand, gb$regulator)],
                  PC0 = pcr(0), PC1 = pcr(1), PC3 = pcr(3), PC10 = pcr(10),
                  within_study_median_r = round(med[cand], 2), studies_over_0.3 = n03[cand], within_study_rank = rk[cand])
tab <- tab[order(tab$within_study_rank), ]
write.csv(tab, file.path(W, "final/SPL_candidate_summary.csv"), row.names = FALSE, quote = FALSE)
cat(sprintf("\nnon-SPL regulators ranked: %d.  PC columns = rank of the mean correlation with the SPL genes after removing 0/1/3/10 PCs.\n", length(nonspl)))
print(tab, row.names = FALSE)
top <- names(sort(med, decreasing = TRUE))[1:12]
cat("\ntop 12 by within-study median r (regulator, median r, studies over 0.3, GENIE3 rank, GRNBoost2 rank):\n")
for (g in top) cat(sprintf("  %s  %.2f  %d  %s  %s  %s\n", g, med[g], n03[g], g3$rank[match(g, g3$regulator)], gb$rank_gb[match(g, gb$regulator)], g3$itak_family[match(g, g3$regulator)]))
