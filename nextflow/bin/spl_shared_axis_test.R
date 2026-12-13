#!/usr/bin/env Rscript
# Do regulator-SPL correlations survive removal of the dominant expression axes (top principal components)?
P <- Sys.getenv("PROJ", unset = getwd())   # project folder (set by config.sh)
W <- file.path(P, "grn_results_itak")
spl <- trimws(read.csv(file.path(P, "assets/ref/VuSPL_gene_table.csv"))$locus)
inp <- readRDS(file.path(W, "grn_input.rds")); regs <- inp$regs
expr <- as.matrix(read.csv(gzfile(file.path(W, "expression_input.csv.gz")), row.names = 1, check.names = FALSE))
spl <- intersect(spl, rownames(expr)); regs <- intersect(regs, rownames(expr))
core <- c("Vigun05g129400", "Vigun05g212300", "Vigun03g266100", "Vigun03g220600", "Vigun05g262100")
cat("genes:", nrow(expr), " runs:", ncol(expr), " SPL genes:", length(spl), " regulators:", length(regs), "\n")
v <- apply(expr, 1, var); top <- names(sort(v, decreasing = TRUE))[1:5000]
pc <- prcomp(t(expr[top, ]), center = TRUE, scale. = FALSE)
cat("variance explained by PC1-PC10 (%):", paste(round(100 * pc$sdev[1:10]^2 / sum(pc$sdev^2), 1), collapse = " "), "\n")
res_k <- function(k) {
    Y <- t(expr[unique(c(regs, spl)), ])                        # samples x genes
    if (k > 0) { Q <- qr.Q(qr(cbind(1, pc$x[, 1:k]))); Y <- Y - Q %*% crossprod(Q, Y) }
    Y
}
out <- list()
for (k in c(0, 1, 3, 5, 10)) {
    Y <- res_k(k)
    C <- cor(Y[, regs], Y[, spl])                                # regulators x SPL genes
    for (g in intersect(regs, spl)) C[g, g] <- NA                # no self-correlation
    m <- rowMeans(C, na.rm = TRUE)
    nonspl <- m[!(names(m) %in% spl)]
    rk <- rank(-nonspl)
    out[[as.character(k)]] <- data.frame(k = k, regulator = names(nonspl), mean_r = round(nonspl, 3), rank = as.integer(rk))
    cat(sprintf("\nPCs removed: %d   (non-SPL regulators ranked by mean correlation with the SPL genes, n = %d)\n", k, length(nonspl)))
    cat("  core candidates (mean r, rank):", paste(sprintf("%s %.2f #%d", core, nonspl[core], rk[core]), collapse = "; "), "\n")
    cat("  top 8:", paste(sprintf("%s %.2f", names(sort(nonspl, decreasing = TRUE))[1:8], sort(nonspl, decreasing = TRUE)[1:8]), collapse = "; "), "\n")
}
all <- do.call(rbind, out)
write.csv(all, file.path(W, "final/SPL_shared_axis_test.csv"), row.names = FALSE, quote = FALSE)
cat("\nfull table:", file.path(W, "final/SPL_shared_axis_test.csv"), "\n")
