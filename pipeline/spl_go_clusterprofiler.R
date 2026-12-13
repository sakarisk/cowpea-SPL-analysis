#!/usr/bin/env Rscript
# spl_go_clusterprofiler.R
# GO enrichment of the VuSPL genes, SPL-regulator regulons and WGCNA modules with clusterProfiler::enricher
# (hypergeometric test on a custom TERM2GENE table, Benjamini-Hochberg within each gene set).
# usage: Rscript spl_go_clusterprofiler.R IN_DIR OUT_DIR
#   IN_DIR must hold: fd7k_gene2go.tsv, go-basic.obo.gz, grn260_top50_targets_of_SPL_and_top15_regulators.tsv,
#                     grn260_universe_targets.txt, wgcna_260run_modules.csv, VuSPL_gene_table.csv
suppressPackageStartupMessages({library(dplyr)})
a <- commandArgs(trailingOnly=TRUE); IN <- a[1]; OUT <- a[2]; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
SKIP <- nzchar(Sys.getenv("SKIP_ENRICH"))
if (!SKIP) suppressPackageStartupMessages(library(clusterProfiler))
f <- function(x) file.path(IN, x)
# ---- ontology: is_a and part_of parents, namespaces, names
L <- readLines(gzfile(f("go-basic.obo.gz")))
id <- NULL; parents <- list(); nm <- c(); ns <- c(); obs <- character(0); inTerm <- FALSE
for (l in L) {
  if (l == "[Term]") { inTerm <- TRUE; id <- NULL; next }
  if (startsWith(l, "[")) { inTerm <- FALSE; next }
  if (!inTerm) next
  if (startsWith(l, "id: ")) { id <- substring(l, 5) }
  else if (startsWith(l, "name: ")) nm[id] <- substring(l, 7)
  else if (startsWith(l, "namespace: ")) ns[id] <- substring(l, 12)
  else if (startsWith(l, "is_obsolete: true")) obs <- c(obs, id)
  else if (startsWith(l, "is_a: ")) parents[[id]] <- c(parents[[id]], strsplit(substring(l, 7), " ")[[1]][1])
  else if (startsWith(l, "relationship: part_of ")) parents[[id]] <- c(parents[[id]], strsplit(l, " ")[[1]][3])
}
anc <- new.env()
ancestors <- function(t) {
  if (!is.null(anc[[t]])) return(anc[[t]])
  s <- t; for (p in parents[[t]]) s <- union(s, ancestors(p)); anc[[t]] <- s; s
}
# ---- annotation, propagated to parent terms
g2 <- read.delim(f("fd7k_gene2go.tsv"), header=FALSE, stringsAsFactors=FALSE, col.names=c("gene","go"))
rows <- vector("list", nrow(g2))
roots <- c("GO:0003674","GO:0005575","GO:0008150")
for (i in seq_len(nrow(g2))) {
  ts <- strsplit(g2$go[i], ",")[[1]]; ts <- ts[ts %in% names(nm)]
  s <- unique(unlist(lapply(ts, ancestors))); s <- setdiff(s[s %in% names(nm)], c(obs, roots))
  if (length(s)) rows[[i]] <- data.frame(term=s, gene=g2$gene[i], stringsAsFactors=FALSE)
}
TERM2GENE <- unique(bind_rows(rows)); TERM2NAME <- data.frame(term=names(nm), name=unname(nm), stringsAsFactors=FALSE)
ontmap <- ns
cat("annotated genes:", length(unique(TERM2GENE$gene)), " terms:", length(unique(TERM2GENE$term)), "\n")
# ---- gene sets and universes
vc <- read.csv(f("VuSPL_gene_table.csv")); l2v <- setNames(vc$VuSPL, vc$locus)
tg <- read.delim(f("grn260_top50_targets_of_SPL_and_top15_regulators.tsv"), stringsAsFactors=FALSE)
mo <- read.csv(f("wgcna_260run_modules.csv"), stringsAsFactors=FALSE); mo <- mo[mo$variant == "corrected_counts", ]
mo$g <- sub("\\.\\d+$", "", sub("^.*ann2\\.", "", mo$gene))
uni <- list(annotated=unique(g2$gene), network=readLines(f("grn260_universe_targets.txt")), modbg=unique(mo$g))
sets <- list(); sets[["VuSPL26_family"]] <- list(g=vc$locus, u="annotated")
for (r in unique(tg$regulator)) { nmx <- paste0("regulon_", ifelse(is.na(l2v[r]), r, l2v[r])); sets[[nmx]] <- list(g=unique(tg$target[tg$regulator == r]), u="network") }
for (m in sort(unique(mo$module[mo$g %in% vc$locus]))) sets[[paste0("module_", m)]] <- list(g=unique(mo$g[mo$module == m]), u="modbg")
cat("gene sets:", length(sets), "  universes:", paste(names(uni), lengths(uni), collapse="; "), "\n")
if (SKIP) { cat("SKIP_ENRICH set: parsing and set building checked only\n"); quit(save="no") }
res <- list()
for (s in names(sets)) {
  e <- enricher(sets[[s]]$g, universe=uni[[sets[[s]]$u]], TERM2GENE=TERM2GENE, TERM2NAME=TERM2NAME, pvalueCutoff=1, qvalueCutoff=1,
                pAdjustMethod="BH", minGSSize=5, maxGSSize=ifelse(sets[[s]]$u == "annotated", 20000, 500))
  if (is.null(e)) next; r <- as.data.frame(e); if (!nrow(r)) next
  r$set <- s; r$n_set <- length(unique(sets[[s]]$g)); r$ont <- ontmap[r$ID]; res[[s]] <- r
  cat(sprintf("%-26s n=%-5d terms=%-5d q<0.05: %d\n", s, r$n_set[1], nrow(r), sum(r$p.adjust < 0.05)))
}
out <- bind_rows(res)[, c("set","n_set","ID","Description","ont","GeneRatio","BgRatio","pvalue","p.adjust","qvalue","Count","geneID")]
write.csv(out, file.path(OUT, "GO_enrichment_clusterProfiler_all_sets.csv"), row.names=FALSE)
write.csv(out[out$p.adjust < 0.05, ], file.path(OUT, "GO_enrichment_clusterProfiler_significant.csv"), row.names=FALSE)
writeLines(c(paste("clusterProfiler", as.character(packageVersion("clusterProfiler"))), R.version.string), file.path(OUT, "GO_clusterProfiler_versions.txt"))
cat("done:", nrow(out), "rows,", sum(out$p.adjust < 0.05), "significant\n")
