#!/usr/bin/env Rscript
# Which regulators are enriched among the top-50 regulators of the SPL genes, given how often each appears for any gene?
P <- Sys.getenv("PROJ", unset = getwd())   # project folder (set by config.sh)
W <- file.path(P, "grn_results_itak")
topk <- 50
spl <- trimws(read.csv(file.path(P, "assets/ref/VuSPL_gene_table.csv"))$locus)
files <- sort(list.files(file.path(W, "chunks"), pattern = "^chunk_.*\\.rds$", full.names = TRUE))
cat("chunk files:", length(files), "\n")
add <- function(a, b) {
    n <- union(names(a), names(b)); r <- setNames(numeric(length(n)), n)
    r[names(a)] <- r[names(a)] + a; r[names(b)] <- r[names(b)] + b; r
}
tab <- function(x) { t <- table(x); setNames(as.numeric(t), names(t)) }
base <- setNames(numeric(0), character(0)); sp <- base; nt <- 0; spl_t <- character(0)
for (f in files) {
    ll <- readRDS(f)
    ll$regulatoryGene <- as.character(ll$regulatoryGene); ll$targetGene <- as.character(ll$targetGene)
    ll <- ll[order(ll$targetGene, -ll$weight), ]
    ll <- ll[ave(seq_len(nrow(ll)), ll$targetGene, FUN = seq_along) <= topk, ]
    nt <- nt + length(unique(ll$targetGene))
    base <- add(base, tab(ll$regulatoryGene))
    s <- ll[ll$targetGene %in% spl, ]
    if (nrow(s)) { sp <- add(sp, tab(s$regulatoryGene)); spl_t <- union(spl_t, unique(s$targetGene)) }
}
n_spl <- length(spl_t)
cat("targets:", nt, "; SPL targets in the network:", n_spl, "\n")
regs <- names(base)
p0 <- base[regs] / nt
k <- ifelse(regs %in% names(sp), sp[regs], 0)
expected <- n_spl * p0
pv <- ifelse(k >= 1, pbinom(k - 1, n_spl, p0, lower.tail = FALSE), 1)
hub <- read.csv(file.path(W, "final/grn_hub_regulators.csv"))
tf <- read.delim(file.path(P, "itak_results/fd7k_TF_list.txt"), header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
res <- data.frame(regulator = regs, targets_with_regulator_in_top50 = base[regs], base_rate = round(p0, 4),
                  spl_genes_with_regulator = k, expected_by_base_rate = round(expected, 2),
                  enrichment = round(ifelse(expected > 0, k / expected, NA), 2), p_value = signif(pv, 3),
                  q_value = signif(p.adjust(pv, "BH"), 3),
                  hub_edges_top500k = hub$n_edges_in_top[match(regs, hub$regulator)],
                  itak_family = tf$V2[match(regs, tf$V1)], is_SPL_gene = regs %in% spl)
res <- res[order(res$p_value, -res$spl_genes_with_regulator), ]
write.csv(res, file.path(W, "final/SPL_regulator_specificity.csv"), row.names = FALSE, quote = FALSE)
cat("regulators with q < 0.05:", sum(res$q_value < 0.05), " (optimistic: the SPL genes are not independent)\n")
cat("correlation between a regulator's base rate and its count in the SPL lists:", round(cor(p0, k), 2), "\n")
print(head(res[, c("regulator", "spl_genes_with_regulator", "expected_by_base_rate", "enrichment", "q_value", "hub_edges_top500k", "itak_family", "is_SPL_gene")], 20), row.names = FALSE)
