#!/usr/bin/env Rscript
# spl_figures.R tables <dir>   -> Fig1 (orthogroup copy number), Fig2 (best-hit identity)
# spl_figures.R tree   <dir>   -> Fig3 (SPL family tree)
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]; d <- args[2]
fig <- file.path(d, "figures"); dir.create(fig, showWarnings = FALSE)
suppressMessages(library(ggplot2))
pretty <- function(x) gsub("_", " ", sub("_paper_build", "", x))
save_plot <- function(p, name, w, h) {
  ggsave(file.path(fig, paste0(name, ".pdf")), p, width = w, height = h)
  tryCatch(ggsave(file.path(fig, paste0(name, ".png")), p, width = w, height = h, dpi = 300, device = ragg::agg_png),
           error = function(e) message("PNG failed: ", conditionMessage(e)))
  message("wrote ", name)
}

if (mode == "tables") {
  cnt <- read.csv(file.path(d, "SPL_orthogroup_gene_counts.csv"), check.names = FALSE)
  sp <- setdiff(names(cnt), c("orthogroup", "vuspl_loci", "vuspl_labels"))
  cnt$row <- paste0(cnt$orthogroup, "   ", cnt$vuspl_labels)
  long <- do.call(rbind, lapply(sp, function(s) data.frame(row = cnt$row, species = pretty(s), n = cnt[[s]])))
  long$row <- factor(long$row, levels = rev(cnt$row))
  long$species <- factor(long$species, levels = pretty(sp))
  p1 <- ggplot(long, aes(species, row, fill = pmin(n, 12))) +
    geom_tile(color = "white") +
    geom_text(aes(label = ifelse(n > 0, n, "")), size = 2.8) +
    scale_fill_gradient(low = "#f3f6fb", high = "#2b5c8a", name = "genes\n(capped at 12)") +
    labs(x = NULL, y = NULL, title = "SPL orthogroups: genes per species") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  save_plot(p1, "Fig1_SPL_orthogroup_copy_number", 6.8, 0.26 * nrow(cnt) + 2)

  bh <- read.csv(file.path(d, "SPL_best_hits_RBH.csv"))
  bh$label <- factor(bh$label, levels = rev(unique(bh$label)))
  bh$species <- factor(pretty(bh$species), levels = unique(pretty(bh$species)))
  bh$txt <- ifelse(is.na(bh$pident), "", paste0(round(bh$pident), ifelse(bh$reciprocal == 1, "*", "")))
  p2 <- ggplot(bh, aes(species, label, fill = pident)) +
    geom_tile(color = "white") +
    geom_text(aes(label = txt), size = 2.5) +
    scale_fill_gradient(low = "#fdf1e3", high = "#b5421f", name = "% identity\nof best hit", na.value = "grey90") +
    labs(x = NULL, y = NULL, title = "Best hit of each cowpea SPL in the other species",
         subtitle = "* = reciprocal best hit") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  save_plot(p2, "Fig2_SPL_best_hit_identity", 5.5, 0.22 * nlevels(bh$label) + 2)
}

if (mode == "tree") {
  suppressMessages({ library(ape); library(ggtree); library(phangorn) })
  tr <- read.tree(file.path(d, "tree", "spl_tree.treefile"))
  tm <- read.csv(file.path(d, "tip_map.csv"))
  tr2 <- tryCatch(phangorn::midpoint(tr, node.labels = "support"),
                  error = function(e) { message("midpoint rooting failed; drawing as given"); tr })
  sps <- unique(tm$species)
  pal <- setNames(scales::hue_pal()(length(sps)), sps)
  ok <- tryCatch({
    p <- ggtree(tr2, layout = "fan", open.angle = 10, size = 0.25) %<+% tm
    p$data$support <- suppressWarnings(as.numeric(p$data$label))
    p <- p + geom_tippoint(aes(color = species), size = 1.1) +
      geom_tiplab2(aes(label = display, color = species), size = 1.6, offset = 0.01) +
      geom_point2(aes(subset = (!isTip & !is.na(support) & support >= 95)), size = 0.5, color = "grey25") +
      scale_color_manual(values = pal, name = "Species") +
      labs(title = "SPL family tree (IQ-TREE, midpoint rooted)",
           subtitle = "dots mark nodes with ultrafast bootstrap >= 95") +
      theme(legend.position = "right")
    save_plot(p, "Fig3_SPL_family_tree", 11, 11)
    TRUE
  }, error = function(e) { message("ggtree figure failed: ", conditionMessage(e)); FALSE })
  if (!ok) {
    pdf(file.path(fig, "Fig3_SPL_family_tree_basic.pdf"), width = 11, height = 11)
    cols <- pal[tm$species[match(tr2$tip.label, tm$tip)]]
    plot(tr2, type = "fan", cex = 0.35, tip.color = cols)
    dev.off()
    message("wrote the basic (ape) version of the tree figure")
  }
}
