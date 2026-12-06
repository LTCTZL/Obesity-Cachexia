library(CellChat)
library(ComplexHeatmap)
library(ggplot2)

data_dir <- Sys.getenv("OBESITY_CACHEXIA_DATA", "data")
objects <- file.path(data_dir, "mouse/RROH/analysis_RRHO2_enrichment/results",
                     "figure4_cellchat_TNF_CCL_CAC_vs_Control_20260818", "objects")
cac <- readRDS(file.path(objects, "cellchat_CAC_no_sampling.rds"))
merged <- readRDS(file.path(objects, "cellchat_merged_Control_CAC_no_sampling.rds"))
stopifnot(identical(names(merged@net), c("Control", "CAC")))

group_colors <- c(
  "ASPC" = "#C99F86", "B_cells" = "#9BA5B8", "Ccl+ mac" = "#A8B4AD",
  "Endothelial" = "#A69BA7", "Fibroblast" = "#C6B38A", "Hsp1+ mac" = "#E3C9B7",
  "Monocytes" = "#BFB2A2", "Mrc1+ mac" = "#BDA684", "Neutrophils" = "#89A2B2",
  "T_NK" = "#5F6B80", "Trem2+ mac" = "#A8B4AD"
)
group_colors <- group_colors[levels(cac@idents)]
stopifnot(!anyNA(group_colors))

##A##

global_networks <- list(count = cac@net$count, weight = cac@net$weight)
panel_a <- function() {
  for (values in global_networks) {
    CellChat::netVisual_circle(values, weight.scale = TRUE, color.use = unname(group_colors))
  }
}

##B##

focused_network <- cac@net$weight
focus <- rownames(focused_network) %in% c("ASPC", "Trem2+ mac")
focused_network[!outer(focus, focus, "|")] <- 0
panel_b <- function() {
  CellChat::netVisual_circle(focused_network, weight.scale = TRUE, color.use = unname(group_colors))
}

##C##

cac <- CellChat::netAnalysis_computeCentrality(cac, slot.name = "netP")

pathways <- c("CCL", "TNF", "MIF", "CXCL", "COMPLEMENT", "GALECTIN", "CSF", "TGFb")
stopifnot(all(pathways %in% cac@netP$pathways))
role_heatmap <- function(pattern) {
  CellChat::netAnalysis_signalingRole_heatmap(
    cac, pattern = pattern, signaling = pathways, color.use = unname(group_colors),
    color.heatmap = "Greys", title = "",
    cluster.rows = FALSE, cluster.cols = FALSE
  )
}
panel_c <- role_heatmap("outgoing")

##D##

panel_d <- role_heatmap("incoming")

##E##

panel_e <- CellChat::rankNet(
  merged, mode = "comparison", comparison = c(1, 2), stacked = TRUE,
  do.stat = TRUE, color.use = c("#C99F86", "#89A2B2")
)

##F##

pathway_heatmap <- function(pathway) {
  CellChat::netVisual_heatmap(
    cac, signaling = pathway, slot.name = "netP", measure = "weight",
    color.use = unname(group_colors), color.heatmap = c("#FAF7F4", "#896756"),
    cluster.rows = FALSE, cluster.cols = FALSE
  )
}
panel_f <- pathway_heatmap("TNF")

##G##

panel_g <- pathway_heatmap("CCL")

##H##

gene_violins <- function(genes) {
  expression <- cac@data[genes, , drop = FALSE]
  stopifnot(identical(colnames(expression), rownames(cac@meta)))
  plot_data <- as.data.frame(as.table(as.matrix(expression)), stringsAsFactors = FALSE)
  names(plot_data) <- c("gene", "cell", "expression")
  label <- setNames(as.character(cac@idents), rownames(cac@meta))
  plot_data$cell_type <- factor(label[plot_data$cell], levels = names(group_colors))
  plot_data$gene <- factor(plot_data$gene, levels = genes)
  ggplot(plot_data, aes(cell_type, expression, fill = cell_type)) +
    geom_violin(scale = "width", linewidth = 0.2, trim = TRUE) +
    facet_grid(gene ~ ., scales = "free_y", switch = "y") +
    scale_fill_manual(values = group_colors, name = NULL) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_family = "Arial") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          strip.background = element_blank(), strip.text.y.left = element_text(angle = 0))
}
panel_h <- gene_violins(c("Tnf", "Tnfrsf1a", "Tnfrsf1b"))

##I##

panel_i <- gene_violins(c("Ccl5", "Ccl3", "Ccl8", "Ccl9", "Ccl6", "Ccl7", "Ccl2",
                          "Ccl12", "Ccl4", "Ccl11", "Ccr1", "Ccr2", "Ccr5", "Ackr1"))

