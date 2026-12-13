#!/usr/bin/env Rscript
# Which studies carry the SPL co-expression signal, and where do the candidates correlate with the SPL genes?
P <- Sys.getenv("PROJ", unset = getwd())   # project folder (set by config.sh)
W <- file.path(P, "grn_results_itak")
spl <- trimws(read.csv(file.path(P, "assets/ref/VuSPL_gene_table.csv"))$locus)
expr <- as.matrix(read.csv(gzfile(file.path(W, "expression_input.csv.gz")), row.names = 1, check.names = FALSE))
meta <- read.csv(file.path(P, "assets/samplesheet.csv")); meta <- meta[match(colnames(expr), meta$run), ]
spl <- intersect(spl, rownames(expr)); X <- expr[spl, , drop = FALSE]
cand <- intersect(c("Vigun04g037000", "Vigun03g266100", "Vigun05g212300", "Vigun05g129400", "Vigun03g220600", "Vigun05g262100",
                    "Vigun10g151200", "Vigun06g093900", "Vigun11g099100", "Vigun06g031100", "Vigun01g243700"), rownames(expr))
studies <- sort(unique(meta$study)); n <- as.integer(table(meta$study)[studies])
ss <- sapply(studies, function(s) { Z <- X[, meta$study == s, drop = FALSE]; sum((Z - rowMeans(Z))^2) })
pairs <- sapply(studies, function(s) {
    k <- meta$study == s; if (sum(k) < 8) return(NA_real_)
    C <- cor(t(X[, k, drop = FALSE])); median(C[upper.tri(C)], na.rm = TRUE) })
tab <- data.frame(study = studies, runs = n, share_of_SPL_within_study_variance_pct = round(100 * ss / sum(ss), 1),
                  median_pairwise_r_among_SPL_genes = round(pairs, 2))
cat("SPL genes in the matrix:", length(spl), "\n\n"); print(tab, row.names = FALSE)
M <- sapply(studies, function(s) {
    k <- meta$study == s
    if (sum(k) < 8) return(setNames(rep(NA_real_, length(cand)), cand))
    rowMeans(suppressWarnings(cor(t(expr[cand, k, drop = FALSE]), t(X[, k, drop = FALSE]))), na.rm = TRUE) })
M <- cbind(M, pooled = rowMeans(suppressWarnings(cor(t(expr[cand, , drop = FALSE]), t(X))), na.rm = TRUE))
cat("\nmean correlation of each candidate with the SPL genes, by study (NA = fewer than 8 runs):\n")
print(round(M, 2))
write.csv(tab, file.path(W, "final/SPL_by_study.csv"), row.names = FALSE, quote = FALSE)
