suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(igraph)
  library(ggraph)
  library(grid)
})

source(file.path("R", "utils.R"), local = TRUE)

nichenet_rds <- figure_input(8, "nichenet_aspc.rds")

ligand_colors <- list(
  ink = "#2B2926",
  grid = "#E8E1DB",
  offwhite = "#F7F3EF",
  pale = "#EFE1DC",
  rose = "#D7A29B",
  red = "#B75E57",
  red_dark = "#8F3F3A",
  blue = "#778AA6",
  blue_dark = "#526A86",
  lavender = "#B8A8C8"
)

theme_ligand <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = ligand_colors$ink),
      axis.ticks = element_line(linewidth = 0.28, colour = ligand_colors$ink),
      axis.text = element_text(colour = ligand_colors$ink, size = base_size),
      axis.title = element_text(colour = ligand_colors$ink, size = base_size + 0.4),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 1.2, colour = ligand_colors$ink),
      legend.title = element_text(size = base_size, colour = ligand_colors$ink),
      legend.text = element_text(size = base_size - 0.3, colour = ligand_colors$ink),
      panel.grid.major = element_line(colour = ligand_colors$grid, linewidth = 0.22),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5, 5, 5, 5)
    )
}

x <- readRDS(nichenet_rds)

top_ligands <- x$top_ligands
top_targets <- x$top_targets
ligand_order <- rev(top_ligands)

ligand_activities <- as_tibble(x$ligand_activities) %>%
  arrange(desc(aupr_corrected), desc(pearson)) %>%
  mutate(test_ligand = factor(test_ligand, levels = rev(test_ligand)))

# Panel A. NicheNet ligand activity

p_rank <- ligand_activities %>%
  head(15) %>%
  ggplot(aes(aupr_corrected, test_ligand, fill = aupr_corrected)) +
  geom_col(width = 0.72, colour = ligand_colors$ink, linewidth = 0.15) +
  scale_fill_gradient(low = ligand_colors$pale, high = ligand_colors$red_dark, guide = "none") +
  labs(x = "AUPR corrected", y = NULL, title = "Trem2+ Mac -> ASPC ligand activity") +
  theme_ligand(6.8)

# Panel B. Ligand-target regulatory potential

target_mat <- x$ligand_target_matrix[
  intersect(top_ligands, rownames(x$ligand_target_matrix)),
  intersect(top_targets, colnames(x$ligand_target_matrix)), drop = FALSE
]
target_long <- as.data.frame(as.table(target_mat), stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rename(ligand = Var1, target = Var2, regulatory_potential = Freq) %>%
  mutate(
    ligand = factor(ligand, levels = ligand_order),
    target = factor(target, levels = top_targets)
  )

p_target <- ggplot(target_long, aes(target, ligand, fill = regulatory_potential)) +
  geom_tile(colour = "white", linewidth = 0.18) +
  scale_fill_gradient(low = ligand_colors$offwhite, high = ligand_colors$red_dark, name = "Regulatory\npotential") +
  labs(x = "Predicted target genes", y = "Prioritized ligands", title = "Ligand-target regulatory potential") +
  theme_ligand(6.4) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid = element_blank()
  )

# Panel C. Ligand and receptor differential expression

lfc_path <- figure_input(8, "ligand_receptor_fold_changes.tsv")
diff_long <- read_tsv(lfc_path, show_col_types = FALSE) %>%
  mutate(
    row_label = factor(row_label, levels = rev(unique(row_label))),
    measure = factor(measure, levels = c("LFC in Trem2+ Mac ligand", "LFC in Receptor"))
  )
p_diff <- ggplot(diff_long, aes(measure, row_label, fill = pmax(pmin(lfc, 3), -3))) +
  geom_tile(colour = "white", linewidth = 0.18) +
  scale_fill_gradient2(
    low = ligand_colors$blue_dark,
    mid = ligand_colors$offwhite,
    high = ligand_colors$red_dark,
    midpoint = 0,
    limits = c(-3, 3),
    name = "log2FC"
  ) +
  labs(x = NULL, y = NULL, title = "Ligand and receptor differential expression") +
  theme_ligand(6.3) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
    panel.grid = element_blank()
  )

theme_regulon <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      axis.text = element_text(color = "#2F2F2F", size = base_size - 1),
      axis.title = element_text(color = "#2F2F2F", size = base_size),
      axis.line = element_line(color = "#3A3A3A", linewidth = 0.3),
      axis.ticks = element_line(color = "#3A3A3A", linewidth = 0.25),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      strip.background = element_rect(fill = "white", color = "#3A3A3A", linewidth = 0.25),
      strip.text = element_text(face = "bold", size = base_size - 1),
      panel.grid.major = element_line(color = "#E9E4DF", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

regulon_colors <- list(
  red = "#B75E57",
  red_dark = "#8F3F3A",
  rose = "#D8A19C",
  blue = "#526A86",
  blue_light = "#A9B8C8",
  warm_grey = "#D8D1C9",
  offwhite = "#F7F3EF"
)

scale_rows <- function(mat) {
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

read_auc_metadata <- function(auc_csv, metadata_tsv) {
  auc <- read.csv(auc_csv, check.names = FALSE)
  stopifnot("Cell" %in% colnames(auc))
  meta <- read_tsv(metadata_tsv, show_col_types = FALSE)
  stopifnot("cell_id" %in% colnames(meta))
  list(auc = auc, meta = meta)
}

make_average_activity_heatmap <- function(
  auc_csv,
  metadata_tsv,
  diff_tsv,
  group_col,
  group_map,
  group_order,
  top_n = 22,
  title = NULL
) {
  dat <- read_auc_metadata(auc_csv, metadata_tsv)
  auc <- dat$auc
  meta <- dat$meta
  diff <- read_tsv(diff_tsv, show_col_types = FALSE)

  selected <- diff %>%
    arrange(desc(delta_mean_auc)) %>%
    head(top_n) %>%
    pull(regulon) %>%
    unique()
  selected <- intersect(selected, colnames(auc))

  joined <- meta %>%
    select(cell_id, group = all_of(group_col)) %>%
    inner_join(auc, by = c("cell_id" = "Cell")) %>%
    mutate(group = recode(as.character(group), !!!group_map, .default = as.character(group))) %>%
    filter(group %in% group_order)

  mean_tbl <- joined %>%
    group_by(group) %>%
    summarise(across(all_of(selected), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

  mat <- as.matrix(mean_tbl[, selected, drop = FALSE])
  rownames(mat) <- mean_tbl$group
  mat <- t(mat)
  mat <- mat[, group_order[group_order %in% colnames(mat)], drop = FALSE]
  z <- scale_rows(mat)

  long <- as.data.frame(z) %>%
    rownames_to_column("regulon") %>%
    pivot_longer(-regulon, names_to = "group", values_to = "scaled_auc") %>%
    mutate(
      regulon = factor(regulon, levels = rev(rownames(z))),
      group = factor(group, levels = group_order)
    )

  ggplot(long, aes(group, regulon, fill = pmax(pmin(scaled_auc, 2.5), -2.5))) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_gradient2(
      low = regulon_colors$blue,
      mid = regulon_colors$offwhite,
      high = regulon_colors$red_dark,
      midpoint = 0,
      limits = c(-2.5, 2.5),
      name = "Scaled\nAUCell"
    ) +
    labs(x = NULL, y = NULL, title = title) +
    theme_regulon(8) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid = element_blank()
    )
}

make_regulon_violin <- function(
  auc_csv,
  metadata_tsv,
  diff_tsv,
  group_col,
  group_map,
  group_order,
  top_n = 8,
  title = NULL
) {
  dat <- read_auc_metadata(auc_csv, metadata_tsv)
  auc <- dat$auc
  meta <- dat$meta
  diff <- read_tsv(diff_tsv, show_col_types = FALSE)

  selected <- diff %>%
    arrange(desc(delta_mean_auc)) %>%
    head(top_n) %>%
    pull(regulon) %>%
    unique()
  selected <- intersect(selected, colnames(auc))

  long <- meta %>%
    select(cell_id, group = all_of(group_col)) %>%
    inner_join(auc[, c("Cell", selected), drop = FALSE], by = c("cell_id" = "Cell")) %>%
    mutate(group = recode(as.character(group), !!!group_map, .default = as.character(group))) %>%
    filter(group %in% group_order) %>%
    pivot_longer(all_of(selected), names_to = "regulon", values_to = "AUCell") %>%
    mutate(
      regulon = factor(regulon, levels = selected),
      group = factor(group, levels = group_order)
    )

  ggplot(long, aes(regulon, AUCell, fill = group)) +
    geom_violin(scale = "width", linewidth = 0.15, alpha = 0.82, trim = TRUE, color = "#3A3A3A") +
    geom_boxplot(
      width = 0.12,
      outlier.size = 0,
      linewidth = 0.12,
      alpha = 0.75,
      color = "#3A3A3A",
      position = position_dodge(width = 0.9)
    ) +
    scale_fill_manual(values = setNames(c(regulon_colors$blue, regulon_colors$red), group_order)) +
    labs(x = NULL, y = "AUCell", title = title) +
    coord_flip() +
    theme_regulon(8) +
    theme(panel.grid.major.y = element_blank())
}

make_rss_dotplot <- function(
  auc_csv,
  metadata_tsv,
  group_col,
  group_map,
  group_order,
  top_n_each = 5,
  title = NULL
) {
  dat <- read_auc_metadata(auc_csv, metadata_tsv)
  auc <- dat$auc
  meta <- dat$meta

  common <- intersect(meta$cell_id, auc$Cell)
  auc <- auc[match(common, auc$Cell), , drop = FALSE]
  meta <- meta[match(common, meta$cell_id), , drop = FALSE]
  cell_groups <- recode(as.character(meta[[group_col]]), !!!group_map, .default = as.character(meta[[group_col]]))
  keep <- cell_groups %in% group_order
  auc <- auc[keep, , drop = FALSE]
  cell_groups <- cell_groups[keep]

  auc_mat <- as.matrix(auc[, setdiff(colnames(auc), "Cell"), drop = FALSE])
  rownames(auc_mat) <- auc$Cell
  rss <- SCENIC::calcRSS(AUC = t(auc_mat), cellAnnotation = cell_groups)
  rss_tbl <- as.data.frame(rss) %>%
    rownames_to_column("regulon") %>%
    pivot_longer(-regulon, names_to = "group", values_to = "RSS") %>%
    group_by(group) %>%
    slice_max(RSS, n = top_n_each, with_ties = FALSE) %>%
    ungroup()

  rss_tbl <- rss_tbl %>%
    mutate(
      regulon = factor(regulon, levels = rev(unique(regulon[order(group, RSS)]))),
      group = factor(group, levels = group_order)
    )

  ggplot(rss_tbl, aes(group, regulon, size = RSS, color = RSS)) +
    geom_point(alpha = 0.92) +
    scale_color_gradient(low = regulon_colors$blue_light, high = regulon_colors$red_dark, name = "RSS") +
    scale_size(range = c(1.2, 4.8), name = "RSS") +
    labs(x = NULL, y = NULL, title = title) +
    theme_regulon(8) +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    )
}
aspc_auc <- figure_input(8, "aspc_aucell.csv")
aspc_meta <- figure_input(8, "aspc_metadata.tsv")
aspc_diff <- figure_input(8, "aspc_regulon_differential_activity.tsv")

aspc_group_map <- c("WT_CAC" = "CAC ASPC", "CTRL" = "Control ASPC")
aspc_group_order <- c("Control ASPC", "CAC ASPC")

# Panel D. SCENIC regulon specificity

aspc_rss <- make_rss_dotplot(
  aspc_auc, aspc_meta,
  group_col = "condition_WTplusCAC",
  group_map = aspc_group_map,
  group_order = aspc_group_order,
  top_n_each = 8,
  title = "ASPC SCENIC RSS"
)

# Panel E. Mean regulon activity by condition

aspc_heat <- make_average_activity_heatmap(
  aspc_auc, aspc_meta, aspc_diff,
  group_col = "condition_WTplusCAC",
  group_map = aspc_group_map,
  group_order = aspc_group_order,
  top_n = 24,
  title = "ASPC SCENIC regulon activity"
)

# Panel F. Cell-level regulon activity

aspc_vln <- make_regulon_violin(
  aspc_auc, aspc_meta, aspc_diff,
  group_col = "condition_WTplusCAC",
  group_map = aspc_group_map,
  group_order = aspc_group_order,
  top_n = 8,
  title = "Selected regulon AUCell in ASPC"
)

# Panel G. CellOracle Rela and Nfkb1 target responses

network_colors <- list(
  red = "#B65A54",
  red_dark = "#8F3F3A",
  blue = "#6F89A6",
  blue_dark = "#526A86",
  green = "#7E9976",
  rose = "#C9A0A0",
  taupe = "#B8A79C",
  cream = "#F2EEE9",
  grey = "#CFC7BF",
  dark = "#2D2D2D"
)

theme_target_response <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(family = "Arial", colour = network_colors$dark),
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1, colour = network_colors$dark),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_rect(fill = "white", colour = network_colors$grey, linewidth = 0.25),
      strip.text = element_text(face = "bold", size = base_size - 1),
      panel.grid.major = element_line(colour = "#E8E2DD", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )
}

cap_value <- function(x, limit) {
  pmax(pmin(x, limit), -limit)
}

format_label <- function(x, digits = 2) {
  ifelse(is.na(x), "", sprintf(paste0("%.", digits, "f"), x))
}

perturb_label <- function(condition, perturbation, TF) {
  paste(condition, perturbation, TF)
}

target_gene_path <- figure_input(8, "celloracle_nfkb_target_response.csv")
gene_order <- c("Ccl2", "Cxcl1", "Cxcl2", "Il6", "Nfkbia", "Ccl7", "Tnfaip3", "Pparg")
pert_order <- c("CAC KO Rela", "CAC KO Nfkb1", "CTRL OE Rela", "CTRL OE Nfkb1")

target_gene <- read.csv(target_gene_path, check.names = FALSE, stringsAsFactors = FALSE) %>%
  mutate(
    pert_label = perturb_label(condition, perturbation, TF),
    gene = factor(gene, levels = gene_order),
    pert_label = factor(pert_label, levels = pert_order),
    mean_delta_capped = cap_value(mean_delta, 2.5)
  ) %>%
  filter(n_propagation == 3, !is.na(gene), pert_label %in% pert_order)

panel_g <- ggplot(target_gene, aes(x = pert_label, y = gene, fill = mean_delta_capped)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = format_label(mean_delta, 2)), size = 1.65, family = "Arial", colour = network_colors$dark) +
  scale_fill_gradient2(
    low = network_colors$blue,
    mid = network_colors$cream,
    high = network_colors$red,
    midpoint = 0,
    name = "Mean delta"
  ) +
  labs(x = NULL, y = NULL, title = "CellOracle ASPC target-gene response") +
  theme_target_response(7)

# Panel H. Nfkb1-centered knockout network

remove_low_information_genes <- function(genes) {
  genes[!grepl("^(mt-|Mt-|Rpl|Rps|Gm[0-9])", genes)]
}

knockout_graph <- function(rds_path, ko_gene, top_n_extra = 28, q = 0.99) {
  obj <- readRDS(rds_path)
  dr <- as.data.frame(obj$diffRegulation)
  dr <- dr %>% mutate(sig = p.adj < 0.05)
  g_list <- unique(c(
    ko_gene,
    dr %>%
      filter(distance > 1e-10, p.adj < 0.05) %>%
      arrange(desc(distance)) %>%
      pull(gene)
  ))
  g_list <- remove_low_information_genes(g_list)
  g_list <- head(g_list, top_n_extra + 1)
  g_list <- intersect(g_list, rownames(obj$tensorNetworks$WT))
  if (!ko_gene %in% g_list) {
    g_list <- c(ko_gene, g_list)
  }
  wt <- as.matrix(obj$tensorNetworks$WT[g_list, g_list, drop = FALSE])
  ko_info <- wt[ko_gene, , drop = FALSE]
  wt[abs(wt) <= stats::quantile(abs(wt), q, na.rm = TRUE)] <- 0
  wt[ko_gene, ] <- ko_info
  diag(wt) <- 0
  edge_df <- as.data.frame(as.table(wt), stringsAsFactors = FALSE)
  colnames(edge_df) <- c("from", "to", "weight")
  edge_df <- edge_df %>%
    filter(from != to, is.finite(weight), weight != 0) %>%
    mutate(
      signed_weight = weight,
      sign = ifelse(weight > 0, "Positive", "Negative"),
      abs_weight = abs(weight),
      weight = abs_weight
    )
  if (nrow(edge_df) == 0) {
    edge_df <- tibble::tibble(from = ko_gene, to = ko_gene, weight = 0, sign = "Positive", abs_weight = 0)
  }
  vertices <- tibble::tibble(
    name = unique(c(edge_df$from, edge_df$to)),
    role = ifelse(name == ko_gene, "KO gene", "Selected differential gene")
  )
  graph_from_data_frame(edge_df, directed = TRUE, vertices = vertices)
}

plot_knockout_network <- function(rds_path, ko_gene) {
  graph <- knockout_graph(rds_path, ko_gene)
  ggraph(graph, layout = "fr") +
    geom_edge_link(
      aes(edge_colour = sign, edge_width = abs_weight),
      arrow = arrow(length = unit(1.2, "mm"), type = "closed"),
      end_cap = circle(1.6, "mm"),
      alpha = 0.72
    ) +
    geom_node_point(aes(fill = role), shape = 21, size = 3.1, colour = "white", stroke = 0.25) +
    geom_node_text(aes(label = name), repel = TRUE, size = 1.8, family = "Arial", colour = network_colors$dark) +
    scale_edge_colour_manual(values = c("Positive" = network_colors$red_dark, "Negative" = network_colors$blue_dark)) +
    scale_edge_width(range = c(0.2, 1.0), guide = "none") +
    scale_fill_manual(values = c("KO gene" = network_colors$red, "Selected differential gene" = network_colors$taupe)) +
    labs(title = paste0("ASPC ", ko_gene, " KO network")) +
    theme_void(base_size = 7) +
    theme(
      text = element_text(family = "Arial", colour = network_colors$dark),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 8),
      legend.position = "bottom",
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 5)
    )
}

set.seed(1)
panel_h <- plot_knockout_network(
  figure_input(8, "sctenifold_nfkb_network.rds"),
  "Nfkb1"
)

# Panel I. scTenifoldKnk Rela and Nfkb1 perturbation

significance_colors <- list(
  red = "#B75E57",
  red_dark = "#8F3F3A",
  blue = "#526A86",
  warm_grey = "#D8D1C9",
  grid = "#E9E4DF",
  offwhite = "#F7F3EF",
  charcoal = "#2F2F2F"
)

theme_perturbation_significance <- function(base_size = 7.2) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 1.2, color = "#202020"),
      axis.title = element_text(size = base_size, color = significance_colors$charcoal),
      axis.text = element_text(size = base_size - 0.8, color = significance_colors$charcoal),
      axis.line = element_line(linewidth = 0.30, color = significance_colors$charcoal),
      axis.ticks = element_line(linewidth = 0.25, color = significance_colors$charcoal),
      legend.title = element_text(size = base_size - 0.7, color = significance_colors$charcoal),
      legend.text = element_text(size = base_size - 1.0, color = significance_colors$charcoal),
      panel.grid.major = element_line(linewidth = 0.15, color = significance_colors$grid),
      panel.grid.minor = element_blank(),
      plot.margin = margin(3, 4, 3, 3),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}
aspc_gene_order <- c("Ccl2", "Cxcl1", "Cxcl2", "Il6", "Nfkbia", "Ccl7", "Tnfaip3", "Pparg")
nfkb_tests <- figure_input(8, "sctenifold_nfkb_target_stability.csv")

aspc_sct_gene <- read_csv(nfkb_tests, show_col_types = FALSE) %>%
  filter(target_set %in% c("chemokine_inflammatory", "adipogenic"), gene %in% aspc_gene_order) %>%
  group_by(KO_gene, gene) %>%
  summarise(
    median_p_adj = suppressWarnings(min(median_p_adj, na.rm = TRUE)),
    median_rank_p_adj = suppressWarnings(min(median_rank_p_adj, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    median_p_adj = if_else(is.infinite(median_p_adj) | is.na(median_p_adj), 1, median_p_adj),
    median_rank_p_adj = if_else(is.infinite(median_rank_p_adj) | is.na(median_rank_p_adj), NA_real_, median_rank_p_adj)
  ) %>%
  complete(
    KO_gene = c("Rela", "Nfkb1"),
    gene = aspc_gene_order,
    fill = list(median_p_adj = 1, median_rank_p_adj = NA_real_)
  ) %>%
  mutate(
    KO_gene = factor(KO_gene, levels = c("Rela", "Nfkb1")),
    gene = factor(gene, levels = rev(aspc_gene_order)),
    neglog10_adj_p = -log10(pmax(median_p_adj, .Machine$double.xmin)),
    neglog10_adj_p_plot = pmin(neglog10_adj_p, 5),
    label = sprintf("%.2f", neglog10_adj_p)
  )

panel_i <- ggplot(aspc_sct_gene, aes(x = KO_gene, y = gene, fill = neglog10_adj_p_plot)) +
  geom_tile(color = "white", linewidth = 0.24) +
  geom_text(aes(label = label), size = 2.0, color = significance_colors$charcoal) +
  scale_fill_gradient(
    low = significance_colors$offwhite,
    high = significance_colors$red_dark,
    limits = c(0, 5),
    name = "-log10(adj.P)"
  ) +
  labs(title = "ASPC scTenifoldKnk KO perturbation", x = NULL, y = NULL) +
  theme_perturbation_significance() +
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

# Panel J. Jun-centered knockout network

set.seed(1)
panel_j <- plot_knockout_network(
  figure_input(8, "sctenifold_jun_network.rds"),
  "Jun"
)

# Panel K. scTenifoldKnk Jun knockout response

jun_gene_groups <- data.frame(
  gene_group = c(
    rep("AP-1/stress", 5),
    rep("Inflammatory", 5)
  ),
  gene = c(
    "Fos", "Fosb", "Jund", "Atf3", "Ier3",
    "Ccl2", "Cxcl1", "Cxcl2", "Il6", "Ptgs2"
  ),
  stringsAsFactors = FALSE
)

gene_order <- jun_gene_groups$gene
group_order <- c("AP-1/stress", "Inflammatory")

# Compare the same three archived runs used for the median response.
seed_files <- figure_input(8, paste0("sctenifold_jun_run", 1:3, ".csv"))

sct_direction <- lapply(seed_files, read.csv, check.names = FALSE, stringsAsFactors = FALSE) %>%
  bind_rows() %>%
  mutate(log2_FC = log2(pmax(FC, .Machine$double.xmin))) %>%
  inner_join(jun_gene_groups, by = "gene") %>%
  group_by(KO_gene, gene_group, gene) %>%
  summarise(
    n_seeds = dplyr::n(),
    median_Z = median(Z, na.rm = TRUE),
    median_FC = median(FC, na.rm = TRUE),
    median_log2FC = median(log2_FC, na.rm = TRUE),
    n_sig_seeds = sum(p.adj < 0.05, na.rm = TRUE),
    median_p_adj = median(p.adj, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    KO_gene = factor(KO_gene, levels = "Jun"),
    gene_group = factor(gene_group, levels = group_order),
    gene = factor(gene, levels = rev(gene_order)),
    stable = n_sig_seeds >= 2,
    median_log2FC_capped = cap_value(median_log2FC, 8)
  )

panel_k <- ggplot(sct_direction, aes(x = KO_gene, y = gene, fill = median_log2FC_capped)) +
  geom_tile(aes(linewidth = stable), colour = "white") +
  geom_text(aes(label = format_label(median_log2FC, 2)), size = 1.75, family = "Arial", colour = network_colors$dark) +
  facet_grid(gene_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_linewidth_manual(values = c(`TRUE` = 0.45, `FALSE` = 0.22), guide = "none") +
  scale_fill_gradient2(
    low = network_colors$blue,
    mid = network_colors$cream,
    high = network_colors$red,
    midpoint = 0,
    limits = c(-8, 8),
    oob = scales::squish,
    name = "Median log2FC"
  ) +
  labs(x = NULL, y = NULL, title = "scTenifoldKnk Jun KO response") +
  theme_target_response(7) +
  theme(
    strip.placement = "outside",
    panel.spacing.y = grid::unit(0.08, "in")
  )

# Panel L. CellOracle Jun knockout response

celloracle_delta <- read.csv(
  figure_input(8, "celloracle_jun_target_response.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  filter(
    n_propagation == 3,
    gene_group != "Adipogenic",
    perturbation == "KO"
  ) %>%
  mutate(
    pert_label = paste(condition, perturbation, TF),
    gene = factor(gene, levels = rev(gene_order)),
    gene_group = factor(gene_group, levels = group_order),
    pert_label = factor(pert_label, levels = "CAC KO Jun"),
    in_model_flag = in_model %in% c(TRUE, "TRUE", "True", "true"),
    mean_delta_capped = cap_value(mean_delta, 0.8)
  ) %>%
  filter(!is.na(gene), !is.na(pert_label), in_model_flag)

panel_l <- ggplot(celloracle_delta, aes(x = pert_label, y = gene, fill = mean_delta_capped)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = format_label(mean_delta, 2)), size = 1.75, family = "Arial", colour = network_colors$dark) +
  facet_grid(gene_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(
    low = network_colors$blue,
    mid = network_colors$cream,
    high = network_colors$red,
    midpoint = 0,
    limits = c(-0.8, 0.8),
    oob = scales::squish,
    name = "Mean delta"
  ) +
  labs(x = NULL, y = NULL, title = "CellOracle ASPC Jun KO target-gene response") +
  theme_target_response(7) +
  theme(
    strip.placement = "outside",
    panel.spacing.y = grid::unit(0.08, "in")
  )

figure8_panels <- list(
  A = p_rank,
  B = p_target,
  C = p_diff,
  D = aspc_rss,
  E = aspc_heat,
  F = aspc_vln,
  G = panel_g,
  H = panel_h,
  I = panel_i,
  J = panel_j,
  K = panel_k,
  L = panel_l
)
if (sys.nframe() == 0) export_panels(figure8_panels, 8)
