#!/usr/bin/env Rscript
# GENIE3 gene regulatory network from the HISAT2/featureCounts matrix.
#   grn_genie3.R prep  : expression matrix, regulators, targets, timing benchmark
#   grn_genie3.R run   : one chunk of targets (array task)
#   grn_genie3.R merge : combine chunks, rank edges, write tables
suppressMessages({ library(DESeq2); library(limma); library(GENIE3) })
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
step <- args[1]
getarg <- function(flag, default = NULL) {
    i <- match(flag, args)
    if (!is.na(i) && length(args) >= i + 1) args[i + 1] else default
}
work <- getarg("--work")
stopifnot(!is.null(work), nzchar(work))
dir.create(work, recursive = TRUE, showWarnings = FALSE)
norm1 <- function(x) sub(".*\\.(Vigun[0-9A-Za-z]+)(\\..*)?$", "\\1", x)
read_ids <- function(f) {
    x <- trimws(readLines(f, warn = FALSE))
    x <- x[nzchar(x) & !grepl("^#", x)]
    unique(sub("[[:space:],;].*$", "", x))
}

if (step == "prep") {
    counts_file <- getarg("--counts"); sheet <- getarg("--samplesheet")
    tf_file <- getarg("--tf_list", ""); gene_table <- getarg("--gene_table", "")
    exclude <- strsplit(getarg("--exclude", "SRR5648397"), ",")[[1]]
    batch   <- getarg("--batch", "study")
    min_cts <- as.numeric(getarg("--min_count", "10"))
    min_samp <- as.numeric(getarg("--min_samples", "10"))
    max_targets <- as.integer(getarg("--max_targets", "20000"))
    n_trees <- as.integer(getarg("--n_trees", "1000"))
    cores   <- as.integer(getarg("--cores", "8"))
    bench_n <- as.integer(getarg("--bench", "60"))
    all_reg <- getarg("--allow_all_regulators", "0") == "1"
    set.seed(54321)

    meta <- read.csv(sheet, stringsAsFactors = FALSE)
    meta <- meta[!(meta$run %in% exclude), ]
    rownames(meta) <- meta$run
    cm <- read.csv(counts_file, row.names = 1, check.names = FALSE)
    miss <- setdiff(meta$run, colnames(cm))
    if (length(miss)) stop("runs missing from the count matrix: ", paste(miss, collapse = ", "))
    cts <- round(as.matrix(cm[, meta$run]))
    message("runs used: ", ncol(cts), "; genes in matrix: ", nrow(cts))

    vu <- character(0)
    if (nzchar(gene_table) && file.exists(gene_table)) vu <- unique(trimws(read.csv(gene_table)$locus))
    tfs <- character(0)
    if (nzchar(tf_file)) tfs <- unique(norm1(read_ids(tf_file)))

    ## gene ID format: shorten to the first dot-separated token if that matches the references better
    ids <- rownames(cts); refs <- unique(c(vu, tfs))
    if (length(refs) && sum(refs %in% norm1(ids)) > sum(refs %in% ids)) {
        newid <- norm1(ids)
        if (anyDuplicated(newid)) cts <- rowsum(cts, newid) else rownames(cts) <- newid
        message("gene IDs shortened to the first dot-separated token")
    }
    if (length(tfs)) {
        message("TF list: ", length(tfs), " unique loci; ", sum(tfs %in% rownames(cts)), " present in the count matrix")
        if (sum(tfs %in% rownames(cts)) < 0.5 * length(tfs))
            warning("fewer than half of the TF IDs match the count matrix; check the ID format / annotation version")
    }
    if (length(vu)) message("gene_table loci present: ", sum(vu %in% rownames(cts)), " of ", length(vu))

    keep <- rowSums(cts >= min_cts) >= min_samp
    cts <- cts[keep, ]
    message("genes with >= ", min_cts, " counts in >= ", min_samp, " samples: ", nrow(cts))

    meta$study_f <- factor(meta$study)
    print(table(meta$study))
    design <- if (batch == "study") ~ study_f else ~ 1
    dds <- DESeqDataSetFromMatrix(cts, meta, design)
    dds <- estimateSizeFactors(dds, type = "poscounts")
    vsd <- varianceStabilizingTransformation(dds, blind = (batch != "study"))
    expr <- assay(vsd)
    if (batch == "study") expr <- removeBatchEffect(expr, batch = vsd$study_f)
    v <- apply(expr, 1, var)
    expr <- expr[is.finite(v) & v > 0, ]
    v <- v[rownames(expr)]
    genes <- rownames(expr)

    if (!length(tfs)) {
        if (!all_reg) stop("No TF list given (--tf_list). Every gene as a candidate regulator is extremely slow and not recommended; use --allow_all_regulators 1 to force it.")
        regs <- genes
    } else regs <- intersect(unique(c(tfs, vu)), genes)
    if (length(regs) < 20) stop("only ", length(regs), " candidate regulators among the expressed genes; check the TF ID format")

    targets <- genes
    if (max_targets > 0 && length(genes) > max_targets)
        targets <- names(sort(v, decreasing = TRUE))[seq_len(max_targets)]
    targets <- unique(c(targets, regs))
    expr_sub <- expr[targets, ]
    message("regulators: ", length(regs), "; targets: ", length(targets), "; runs: ", ncol(expr_sub))

    saveRDS(list(expr = expr_sub, regs = regs, targets = targets, vu = vu,
                 n_trees = n_trees, runs = colnames(expr_sub)),
            file.path(work, "grn_input.rds"))
    write.csv(round(expr_sub, 4), gzfile(file.path(work, "expression_input.csv.gz")))

    nb <- min(bench_n, length(targets))
    if (nb > 0) tryCatch({
        tb <- sample(targets, nb)
        t0 <- Sys.time()
        invisible(GENIE3(expr_sub, regulators = regs, targets = tb, nTrees = n_trees, nCores = cores))
        sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        per <- sec / nb
        message(sprintf("BENCHMARK: %d targets in %.0f s on %d cores", nb, sec, cores))
        message(sprintf("ESTIMATE: all %d targets = %.1f hours on %d cores = %.0f core-hours",
                        length(targets), per * length(targets) / 3600, cores, per * length(targets) * cores / 3600))
        message("Chunk time ~ core-hours / (chunks x cores per chunk), then add a 30 percent margin.")
    }, error = function(e) message("benchmark failed: ", conditionMessage(e)))
    message("prep complete: ", work)
}

if (step == "run") {
    chunk <- as.integer(getarg("--chunk")); nchunks <- as.integer(getarg("--nchunks"))
    cores <- as.integer(getarg("--cores", "8")); topk <- as.integer(getarg("--keep_per_target", "200"))
    inp <- readRDS(file.path(work, "grn_input.rds"))
    out <- file.path(work, "chunks", sprintf("chunk_%03d.rds", chunk))
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    if (file.exists(out)) { message("already done: chunk ", chunk); quit(save = "no") }
    set.seed(54321 + chunk)
    tg <- inp$targets[((seq_along(inp$targets) - 1) %% nchunks) == (chunk - 1)]
    message("chunk ", chunk, " of ", nchunks, ": ", length(tg), " targets, ", length(inp$regs), " regulators, ", cores, " cores")
    t0 <- Sys.time()
    wm <- GENIE3(inp$expr, regulators = inp$regs, targets = tg, nTrees = inp$n_trees, nCores = cores)
    ll <- getLinkList(wm, threshold = 1e-8)
    ll$regulatoryGene <- as.character(ll$regulatoryGene)
    ll$targetGene <- as.character(ll$targetGene)
    ll <- ll[order(ll$targetGene, -ll$weight), ]
    rk <- ave(seq_len(nrow(ll)), ll$targetGene, FUN = seq_along)
    ll <- ll[rk <= topk, ]
    tmp <- paste0(out, ".tmp"); saveRDS(ll, tmp); file.rename(tmp, out)
    message(sprintf("chunk %d done in %.1f min, %d edges kept", chunk,
                    as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(ll)))
}

if (step == "merge") {
    nchunks <- as.integer(getarg("--nchunks")); top_edges <- as.integer(getarg("--top_edges", "500000"))
    per_target <- as.integer(getarg("--per_target", "10"))
    inp <- readRDS(file.path(work, "grn_input.rds"))
    fs <- file.path(work, "chunks", sprintf("chunk_%03d.rds", seq_len(nchunks)))
    miss <- fs[!file.exists(fs)]
    if (length(miss)) stop(length(miss), " chunk files missing, e.g. ", miss[1])
    ll <- do.call(rbind, lapply(fs, readRDS))
    nt <- length(unique(ll$targetGene))
    message("edges read: ", nrow(ll), "; targets with edges: ", nt, " of ", length(inp$targets))
    ll <- ll[order(-ll$weight), ]
    ll$rank <- seq_len(nrow(ll))
    fin <- file.path(work, "final"); dir.create(fin, showWarnings = FALSE)
    nm <- function(d) { names(d)[1:2] <- c("regulator", "target"); d }

    top <- ll[seq_len(min(top_edges, nrow(ll))), ]
    write.csv(nm(top), file.path(fin, "grn_top_edges.csv"), row.names = FALSE, quote = FALSE)

    pt <- ll[order(ll$targetGene, ll$rank), ]
    pt <- pt[ave(seq_len(nrow(pt)), pt$targetGene, FUN = seq_along) <= per_target, ]
    write.csv(nm(pt), file.path(fin, "grn_top_regulators_per_target.csv"), row.names = FALSE, quote = FALSE)

    n_e <- table(top$regulatoryGene); s_w <- tapply(top$weight, top$regulatoryGene, sum)
    hub <- data.frame(regulator = names(n_e), n_edges_in_top = as.integer(n_e),
                      sum_weight = as.numeric(s_w[names(n_e)]))
    hub <- hub[order(-hub$n_edges_in_top, -hub$sum_weight), ]
    write.csv(hub, file.path(fin, "grn_hub_regulators.csv"), row.names = FALSE, quote = FALSE)

    vu <- inp$vu
    if (length(vu)) {
        a <- ll[ll$regulatoryGene %in% vu, ]
        a <- do.call(rbind, lapply(split(a, a$regulatoryGene), function(x) head(x, 200)))
        if (!is.null(a)) write.csv(nm(a), file.path(fin, "VuSPL_as_regulator_top_targets.csv"), row.names = FALSE, quote = FALSE)
        b <- ll[ll$targetGene %in% vu, ]
        b <- do.call(rbind, lapply(split(b, b$targetGene), function(x) head(x, 50)))
        if (!is.null(b)) write.csv(nm(b), file.path(fin, "VuSPL_as_target_top_regulators.csv"), row.names = FALSE, quote = FALSE)
    }
    writeLines(c(paste("runs:", length(inp$runs)), paste("regulators:", length(inp$regs)),
                 paste("targets:", length(inp$targets)), paste("trees:", inp$n_trees),
                 paste("edges kept per target:", per_target, "(per-target table), global top:", top_edges)),
               file.path(fin, "grn_run_info.txt"))
    message("merge complete: ", fin)
}
