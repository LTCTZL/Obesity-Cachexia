suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
})

source(file.path("R", "utils.R"), local = TRUE)

cac <- readRDS(figure_input(7, "cellchat_cac.rds"))
merged <- readRDS(figure_input(7, "cellchat_control_cac.rds"))
if (!identical(names(merged@net), c("Control", "CAC"))) {
  stop("The merged CellChat object must contain Control and CAC in that order.", call. = FALSE)
}

cell_type_colors <- c(
  "ASPC" = "#C99F86", "B_cells" = "#9BA5B8", "Ccl+ mac" = "#A8B4AD",
  "Endothelial" = "#A69BA7", "Fibroblast" = "#C6B38A", "Hsp1+ mac" = "#E3C9B7",
  "Monocytes" = "#BFB2A2", "Mrc1+ mac" = "#BDA684", "Neutrophils" = "#89A2B2",
  "T_NK" = "#5F6B80", "Trem2+ mac" = "#758A79"
)
group_colors <- cell_type_colors[levels(cac@idents)]
if (anyNA(group_colors)) stop("No color defined for some CellChat identities.", call. = FALSE)

# Panel A. Network counts and strengths in cachexia

draw_circle <- function(values, title, edge_max = max(values)) {
  CellChat::netVisual_circle(
    values, weight.scale = TRUE, edge.weight.max = edge_max,
    vertex.weight = as.numeric(table(cac@idents)[rownames(values)]),
    color.use = unname(group_colors), title.name = title
  )
}

panel_a <- list(
  count = function() draw_circle(cac@net$count, "Number of interactions"),
  strength = function() draw_circle(cac@net$weight, "Interaction strength")
)

# Panel B. Outgoing networks of ASPCs and Trem2-positive macrophages

draw_sender <- function(sender) {
  weights <- cac@net$weight
  if (!sender %in% rownames(weights)) stop("Missing CellChat sender: ", sender, call. = FALSE)
  outgoing <- weights
  outgoing[rownames(weights) != sender, ] <- 0
  draw_circle(outgoing, sender, edge_max = max(weights))
}
panel_b <- list(
  ASPC = function() draw_sender("ASPC"),
  Trem2_mac = function() draw_sender("Trem2+ mac")
)

# Panel C. Outgoing signaling roles

cac <- CellChat::netAnalysis_computeCentrality(cac, slot.name = "netP")

pathways <- c("CCL", "TNF", "MIF", "CXCL", "COMPLEMENT", "GALECTIN", "CSF", "TGFb")
missing_pathways <- setdiff(pathways, cac@netP$pathways)
if (length(missing_pathways)) {
  stop("Missing CellChat pathways: ", paste(missing_pathways, collapse = ", "), call. = FALSE)
}
role_heatmap <- function(pattern) {
  CellChat::netAnalysis_signalingRole_heatmap(
    cac, pattern = pattern, signaling = pathways, color.use = unname(group_colors),
    color.heatmap = "Greys", title = "",
    cluster.rows = FALSE, cluster.cols = FALSE
  )
}
panel_c <- role_heatmap("outgoing")

# Panel D. Incoming signaling roles

panel_d <- role_heatmap("incoming")

# Panel E. Control and cachexia pathway information flow

panel_e <- CellChat::rankNet(
  merged, mode = "comparison", comparison = c(1, 2), stacked = TRUE,
  do.stat = TRUE, color.use = c("#C99F86", "#89A2B2")
)

# Panel F. TNF communication probabilities

pathway_heatmap <- function(pathway) {
  CellChat::netVisual_heatmap(
    cac, signaling = pathway, slot.name = "netP", measure = "weight",
    color.use = unname(group_colors), color.heatmap = c("#FAF7F4", "#896756"),
    cluster.rows = FALSE, cluster.cols = FALSE
  )
}
panel_f <- pathway_heatmap("TNF")

# Panel G. CCL communication probabilities

panel_g <- pathway_heatmap("CCL")

# Panel H. Expression of TNF ligands and receptors

gene_violins <- function(genes) {
  expression <- cac@data[genes, , drop = FALSE]
  if (!identical(colnames(expression), rownames(cac@meta))) {
    stop("CellChat expression and metadata are not in the same cell order.", call. = FALSE)
  }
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

# Panel I. Expression of CCL ligands and receptors

panel_i <- gene_violins(c("Ccl5", "Ccl3", "Ccl8", "Ccl9", "Ccl6", "Ccl7", "Ccl2",
                          "Ccl12", "Ccl4", "Ccl11", "Ccr1", "Ccr2", "Ccr5", "Ackr1"))

figure7_panels <- list(A = panel_a, B = panel_b, C = panel_c, D = panel_d, E = panel_e, F = panel_f, G = panel_g, H = panel_h, I = panel_i)
if (sys.nframe() == 0) export_panels(figure7_panels, 7)
