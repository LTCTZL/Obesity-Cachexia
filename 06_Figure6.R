suppressPackageStartupMessages({
  library(monocle)
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(grid)
})

source(file.path("R", "utils.R"), local = TRUE)

set.seed(1)

# Panel A. Differential expression of Trem2-positive macrophages

de_path <- figure_input(6, "trem2_mac_differential_expression.tsv")
markers <- readr::read_tsv(de_path, show_col_types = FALSE)
markers$minus_log10_fdr <- -log10(pmax(markers$p_val_adj, .Machine$double.xmin))
markers$direction <- with(markers, ifelse(p_val_adj < 0.05,
                                         ifelse(avg_log2FC > 0, "Higher", "Lower"),
                                         "FDR >= 0.05"))
panel_a <- ggplot(markers, aes(avg_log2FC, minus_log10_fdr, color = direction)) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_color_manual(values = c(Higher = "#BB837B", Lower = "#899BB1", "FDR >= 0.05" = "#C6C1BA")) +
  labs(x = "Log2 fold change", y = "-log10(FDR)", color = NULL) +
  theme_classic(base_family = "Arial")

# Panel B. GO and KEGG enrichment of displayed terms

morandi_red <- "#BB837B"
morandi_red_edge <- "#9F6B65"
ink <- "#1F1F1F"

theme_final_enrichment <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.text = element_text(color = ink),
      axis.title.x = element_text(color = ink, size = 8, margin = margin(t = 4)),
      axis.title.y = element_blank(),
      axis.line = element_line(color = ink, linewidth = 0.4),
      axis.ticks = element_line(color = ink, linewidth = 0.35),
      legend.title = element_text(color = ink, size = 8),
      legend.text = element_text(color = ink, size = 7),
      legend.key = element_blank(),
      legend.key.width = grid::unit(0.28, "in"),
      legend.key.height = grid::unit(0.19, "in"),
      legend.spacing.y = grid::unit(0.02, "in"),
      legend.position = "right",
      plot.margin = margin(6, 6, 4, 4)
    )
}

plot_bubble <- function(df, x_limits, x_breaks, size_breaks) {
  df <- df %>%
    mutate(term = factor(term, levels = rev(term)))

  ggplot(df, aes(x = score, y = term)) +
    geom_point(
      aes(size = gene_count),
      shape = 21,
      fill = morandi_red,
      colour = morandi_red_edge,
      stroke = 0.18,
      alpha = 0.96
    ) +
    scale_size_continuous(
      name = "Gene count",
      range = c(2.2, 6.2),
      breaks = size_breaks
    ) +
    scale_x_continuous(
      limits = x_limits,
      breaks = x_breaks,
      expand = expansion(mult = c(0.02, 0.04))
    ) +
    labs(x = "-log10(FDR)") +
    guides(size = guide_legend(override.aes = list(fill = morandi_red, colour = morandi_red_edge))) +
    theme_final_enrichment(base_size = 7)
}

# The archived plot uses a fixed set of displayed terms and rounded scores.
enrichment <- read_tsv(require_input(file.path("source_data", "figure6b_displayed_terms.tsv")),
                       show_col_types = FALSE) %>%
  rename(score = minus_log10_fdr)
go_df <- filter(enrichment, database == "GO")
kegg_df <- filter(enrichment, database == "KEGG")

p_go <- plot_bubble(
  go_df,
  x_limits = c(4.72, 5.86),
  x_breaks = c(4.75, 5.00, 5.25, 5.50, 5.75),
  size_breaks = c(7, 9, 11, 13, 15)
)

p_kegg <- plot_bubble(
  kegg_df,
  x_limits = c(1.05, 4.30),
  x_breaks = c(2, 3, 4),
  size_breaks = c(4, 6, 8, 10, 12, 14)
)

panel_b <- list(GO = p_go, KEGG = p_kegg)

# Panel C. Monocle2 trajectory

cds_path <- figure_input(6, "monocle2_trajectory.rds")

morandi <- c(
  red = "#BB837B",
  blue = "#687C95",
  blue_light = "#899BB1",
  green = "#95A897",
  green_dark = "#758A79",
  warm = "#A88C72",
  rose = "#CB9E97",
  blush = "#DBB8B2",
  purple = "#8F7F99",
  pale = "#F7F2EE",
  mid = "#EDE0DA",
  cool = "#BBC4CC",
  ink = "#38393B",
  muted = "#69686B",
  grid = "#D8CCC6"
)

label_cols <- c(
  "Ccl+ mac" = morandi[["red"]],
  "Hsp1+ mac" = morandi[["purple"]],
  "Trem2+ mac" = morandi[["warm"]],
  "Mrc1+ mac" = morandi[["green_dark"]],
  "Monocytes" = morandi[["blue"]]
)

state_cols <- c(
  "1" = morandi[["red"]],
  "2" = morandi[["blue"]],
  "3" = morandi[["warm"]],
  "4" = morandi[["purple"]],
  "5" = morandi[["green_dark"]]
)

pseudotime_cols <- c(
  morandi[["pale"]],
  morandi[["cool"]],
  morandi[["blue_light"]],
  morandi[["blue"]],
  morandi[["red"]]
)

heat_cols <- colorRampPalette(c(
  "#465971",
  morandi[["blue"]],
  morandi[["cool"]],
  morandi[["pale"]],
  morandi[["blush"]],
  morandi[["red"]],
  "#9F6B65"
))(101)

cluster_cols <- c(
  "Cluster 1" = morandi[["green"]],
  "Cluster 2" = morandi[["rose"]],
  "Cluster 3" = morandi[["blue_light"]],
  "Cluster 4" = morandi[["purple"]]
)

signature_cols <- c(
  "HSP_stress" = morandi[["red"]],
  "Inflammatory" = morandi[["warm"]],
  "LAM_lipid" = morandi[["blue"]],
  "Monocyte" = morandi[["green_dark"]]
)

clean_label <- function(x) {
  x <- as.character(x)
  x[x == "Ccl7+ Mac"] <- "Ccl+ mac"
  x[x == "Hspa1b+ Mac"] <- "Hsp1+ mac"
  x[x == "Gpnmb+ LAM-like Mac"] <- "Trem2+ mac"
  x[x == "Mac_inflammatory"] <- "Ccl+ mac"
  x[x == "Mac_Hspa1_stress"] <- "Hsp1+ mac"
  x[x == "Mac_lipid_Gpnmb"] <- "Trem2+ mac"
  x[x == "Mac_resident_Mrc1"] <- "Mrc1+ mac"
  x
}

theme_final <- function(base_size = 11, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.36, colour = morandi[["ink"]]),
      axis.ticks = element_line(linewidth = 0.32, colour = morandi[["ink"]]),
      axis.title = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size - 1, colour = morandi[["ink"]]),
      legend.title = element_text(size = base_size, colour = "black"),
      legend.text = element_text(size = base_size - 1, colour = morandi[["ink"]]),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 1, face = "bold", colour = morandi[["ink"]]),
      plot.title = element_text(size = base_size + 1, face = "bold", colour = "black"),
      panel.grid = element_blank()
    )
}

cds <- readRDS(cds_path)

pd <- as.data.frame(pData(cds))
label_column <- "trajectory_label"
if (!label_column %in% names(pd)) {
  stop("Missing trajectory label column: ", label_column, call. = FALSE)
}

pd$label_display <- factor(
  clean_label(pd[[label_column]]),
  levels = c("Ccl+ mac", "Hsp1+ mac", "Trem2+ mac", "Mrc1+ mac", "Monocytes")
)
pData(cds)$label_display <- pd$label_display
pData(cds)$State <- factor(pData(cds)$State)

meta <- as.data.frame(pData(cds)) %>%
  rownames_to_column("cell_id") %>%
  filter(!is.na(Pseudotime), !is.na(label_display))

plot_traj_common <- function(p) {
  p +
    theme_final(base_size = 13) +
    theme(
      legend.position = "top",
      legend.justification = "center",
      legend.key.width = unit(9, "pt"),
      legend.key.height = unit(8, "pt"),
      plot.title = element_blank(),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 11)
    )
}

p_state <- plot_traj_common(
  plot_cell_trajectory(
    cds,
    color_by = "State",
    cell_size = 0.8,
    cell_link_size = 0.5,
    show_branch_points = TRUE
  ) +
    scale_color_manual(values = state_cols, drop = FALSE, name = "State") +
    guides(color = guide_legend(override.aes = list(size = 3)))
)

p_pseudotime <- plot_traj_common(
  plot_cell_trajectory(
    cds,
    color_by = "Pseudotime",
    cell_size = 0.8,
    cell_link_size = 0.5,
    show_branch_points = TRUE
  ) +
    scale_color_gradientn(colors = pseudotime_cols, breaks = c(0, 10, 20), name = "Pseudotime") +
    guides(color = guide_colorbar(barwidth = unit(58, "pt"), barheight = unit(6, "pt")))
)

p_label <- plot_traj_common(
  plot_cell_trajectory(
    cds,
    color_by = "label_display",
    cell_size = 0.8,
    cell_link_size = 0.5,
    show_branch_points = TRUE
  ) +
    scale_color_manual(values = label_cols, drop = FALSE, name = NULL) +
    guides(color = guide_legend(nrow = 1, byrow = TRUE, override.aes = list(size = 3)))
)

panel_c <- list(state = p_state, time = p_pseudotime, annotation = p_label)

# Panel D. Gene programs across pseudotime

expr <- Biobase::exprs(cds)
sf <- pData(cds)$Size_Factor
if (is.null(sf) || any(is.na(sf))) {
  sf <- colSums(expr) / median(colSums(expr))
}
log_norm <- log1p(t(t(expr) / sf))

final_heatmap_genes <- c(
  "S100a8", "Coro1a", "Plac8", "Saa3", "S100a11", "S100a4", "Cd52", "Cytip",
  "S100a9", "Cd44", "Lgals3", "S100a6",
  "Il1b", "Tmsb10", "Fabp5", "Gpnmb", "Cxcl1", "Tnfaip2",
  "Klf2", "Fos", "Hmox1", "P2rx7", "Dnajb1", "Jun", "Atf3", "Ubc", "Hspb1",
  "Hsp90aa1", "Hspe1", "Dnaja1", "Ifitm10", "Hsph1", "Bag3",
  "Il1rn", "Nfkb1", "Tmem267", "Cdk8", "Ccl8", "C1qc", "Pf4", "C1qa", "Apoe",
  "Ccl4", "Ccl7", "Eps8", "Arhgap10", "Eif4e", "Oasl1", "Hk2", "Mt2"
)

heatmap_genes <- intersect(final_heatmap_genes, rownames(log_norm))
if (length(heatmap_genes) < 10) {
  stop("Too few heatmap genes found in the Monocle2 expression matrix.", call. = FALSE)
}

ord_cells <- meta %>%
  arrange(Pseudotime) %>%
  pull(cell_id)

pt_bins <- cut(meta[match(ord_cells, meta$cell_id), "Pseudotime"], breaks = 60, include.lowest = TRUE)
bin_expr <- sapply(levels(pt_bins), function(bin) {
  cells <- ord_cells[pt_bins == bin]
  if (length(cells) == 0) {
    return(rep(NA_real_, length(heatmap_genes)))
  }
  rowMeans(as.matrix(log_norm[heatmap_genes, cells, drop = FALSE]), na.rm = TRUE)
})
rownames(bin_expr) <- heatmap_genes
bin_expr <- bin_expr[, colSums(is.na(bin_expr)) < nrow(bin_expr), drop = FALSE]

bin_z <- t(scale(t(bin_expr)))
bin_z[is.na(bin_z)] <- 0
bin_z <- pmax(pmin(bin_z * 1.35, 3), -3)

cluster_sizes <- c(12, 6, 15, 17)
gene_clusters <- setNames(rep(paste("Cluster", seq_along(cluster_sizes)), cluster_sizes),
                          final_heatmap_genes)
row_clusters <- gene_clusters[heatmap_genes]

row_ann <- data.frame(
  Cluster = factor(row_clusters, levels = paste0("Cluster ", 1:4)),
  row.names = heatmap_genes
)

gaps_row <- cumsum(tabulate(as.integer(row_ann$Cluster), nbins = 4))
gaps_row <- gaps_row[gaps_row > 0 & gaps_row < nrow(bin_z)]

ph <- pheatmap::pheatmap(
  bin_z,
  color = heat_cols,
  breaks = seq(-3, 3, length.out = length(heat_cols) + 1),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = gaps_row,
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 6.0,
  fontsize_col = 6,
  border_color = NA,
  annotation_row = row_ann,
  annotation_colors = list(Cluster = cluster_cols),
  main = "",
  silent = TRUE
)
panel_d <- ph

# Panel E. Cell-state composition across pseudotime

meta_bins <- meta %>%
  mutate(pt_bin = cut(Pseudotime, breaks = 20, include.lowest = TRUE)) %>%
  count(pt_bin, label_display, name = "n") %>%
  group_by(pt_bin) %>%
  mutate(
    frac = n / sum(n),
    pt_index = as.integer(pt_bin)
  ) %>%
  ungroup()

p_stack <- ggplot(meta_bins, aes(pt_index, frac, fill = label_display)) +
  geom_col(width = 0.94, colour = NA) +
  scale_fill_manual(values = label_cols, drop = FALSE, name = NULL) +
  scale_x_continuous(breaks = c(0, 5, 10, 15, 20), limits = c(0, 21), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Pseudotime bin", y = "Fraction", title = "Cell-state composition") +
  theme_final(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)
  )
panel_e <- p_stack

# Panel F. Signature scores across pseudotime

score_df <- read_tsv(
  figure_input(6, "pseudotime_signature_scores.tsv"),
  show_col_types = FALSE
)

score_df <- score_df %>%
  mutate(signature = factor(signature, levels = c("HSP_stress", "Inflammatory", "LAM_lipid", "Monocyte"))) %>%
  filter(!is.na(signature), !is.na(Pseudotime), !is.na(score))

p_score <- ggplot(score_df, aes(Pseudotime, score, colour = signature, fill = signature)) +
  geom_point(alpha = 0.10, size = 0.22, stroke = 0) +
  geom_smooth(method = "loess", span = 0.45, se = TRUE, linewidth = 0.78, alpha = 0.20) +
  facet_wrap(~signature, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = signature_cols, drop = FALSE) +
  scale_fill_manual(values = signature_cols, drop = FALSE) +
  labs(x = "Pseudotime", y = "Module score", title = "Functional programs along pseudotime") +
  theme_final(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.spacing.x = unit(10, "pt")
  )
panel_f <- p_score

figure6_panels <- list(A = panel_a, B = panel_b, C = panel_c, D = panel_d, E = panel_e, F = panel_f)
if (sys.nframe() == 0) export_panels(figure6_panels, 6)
