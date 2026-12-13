#!/usr/bin/env Rscript
# Direction and cross-study consistency of the candidate regulator -> SPL links.
P <- Sys.getenv("PROJ", unset = getwd())   # project folder (set by config.sh)
W <- file.path(P, "grn_results_itak"); topk <- 50; qcut <- 0.05; min_n <- 8
spec <- read.csv(file.path(W, "final/SPL_regulator_specificity.csv"))
cand <- spec$regulator[spec$q_value < qcut]
spl <- trimws(read.csv(file.path(P, "assets/ref/VuSPL_gene_table.csv"))$locus)
cat("candidate regulators (q <", qcut, "):", length(cand), "\n")
links <- list()
for (f in sort(list.files(file.path(W, "chunks"), pattern = "^chunk_.*\\.rds$", full.names = TRUE))) {
    ll <- readRDS(f); ll$regulatoryGene <- as.character(ll$regulatoryGene); ll$targetGene <- as.character(ll$targetGene)
    ll <- ll[ll$targetGene %in% spl, ]
    if (!nrow(ll)) next
    ll <- ll[order(ll$targetGene, -ll$weight), ]
    ll$rank <- ave(seq_len(nrow(ll)), ll$targetGene, FUN = seq_along)
    links[[length(links) + 1]] <- ll[ll$rank <= topk & ll$regulatoryGene %in% cand, ]
}
links <- do.call(rbind, links)
expr <- as.matrix(read.csv(gzfile(file.path(W, "expression_input.csv.gz")), row.names = 1, check.names = FALSE))
meta <- read.csv(file.path(P, "assets/samplesheet.csv")); meta <- meta[match(colnames(expr), meta$run), ]
st <- names(which(table(meta$study) >= min_n))
cat("expression matrix:", nrow(expr), "genes x", ncol(expr), "runs; studies with >=", min_n, "runs:", length(st), "\n")
rows <- lapply(seq_len(nrow(links)), function(i) {
    r <- links$regulatoryGene[i]; t <- links$targetGene[i]
    if (!(r %in% rownames(expr)) || !(t %in% rownames(expr))) return(NULL)
    x <- expr[r, ]; y <- expr[t, ]; pooled <- cor(x, y)
    w <- sapply(st, function(s) { k <- meta$study == s; if (sd(x[k]) == 0 || sd(y[k]) == 0) NA else cor(x[k], y[k]) })
    data.frame(regulator = r, target = t, rank = links$rank[i], weight = round(links$weight[i], 5), pooled_r = round(pooled, 3),
               studies_tested = sum(!is.na(w)), studies_same_sign = sum(sign(w) == sign(pooled), na.rm = TRUE),
               median_within_study_r = round(median(w, na.rm = TRUE), 3))
})
res <- do.call(rbind, rows)
tf <- read.delim(file.path(P, "itak_results/fd7k_TF_list.txt"), header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
res$itak_family <- tf$V2[match(res$regulator, tf$V1)]
res <- res[order(res$regulator, res$rank), ]
write.csv(res, file.path(W, "final/SPL_candidate_edges_support.csv"), row.names = FALSE, quote = FALSE)
writeLines(unique(c(cand, spl)), file.path(P, "annotation/spl_candidates_loci.txt"))
agg <- do.call(rbind, lapply(split(res, res$regulator), function(d)
    data.frame(regulator = d$regulator[1], family = d$itak_family[1], n_SPL_links = nrow(d),
               positive_links = sum(d$pooled_r > 0), median_pooled_r = round(median(d$pooled_r), 2),
               studies_agreeing = paste0(sum(d$studies_same_sign), "/", sum(d$studies_tested)))))
print(agg[order(-agg$n_SPL_links), ], row.names = FALSE)
cat("links:", nrow(res), "; with pooled |r| >= 0.5:", sum(abs(res$pooled_r) >= 0.5), "; with a majority of studies agreeing:",
    sum(res$studies_same_sign / res$studies_tested > 0.5, na.rm = TRUE), "\n")
