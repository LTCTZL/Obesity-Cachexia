suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

project_root <- Sys.getenv("OBESITY_CACHEXIA_DATA", "data")
analysis_dir <- file.path(project_root, "mouse", "RROH", "analysis_RRHO2_enrichment")
root_dir <- project_root
rrho_dir <- file.path(root_dir, "mouse", "RROH", "analysis_RRHO2_enrichment")
result_dir <- file.path(rrho_dir, "results", "figure1_revised")
module_dir <- file.path(result_dir, "module_preservation_crossWGCNA")
ora_dir <- file.path(module_dir, "module_target_enrichment")
hub_dir <- file.path(module_dir, "turquoise_hub_rrho2_integration")
hub_ora_dir <- file.path(hub_dir, "visceral_turquoise_hub_class_local_ORA")

read_tsv <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required input: ", path)
  }
  data.table::fread(path, sep = "\t", data.table = TRUE)
}

neglog10 <- function(x) {
  -log10(pmax(as.numeric(x), 1e-300))
}

module_label <- function(x) {
  map <- c(
    subcutaneous_turquoise = "Subcut. turquoise\nimmune",
    visceral_turquoise = "Visceral turquoise\nimmune",
    visceral_blue = "Visceral blue\nlipid",
    subcutaneous_brown = "Subcut. brown\nmyogenic"
  )
  out <- unname(map[as.character(x)])
  out[is.na(out)] <- as.character(x)[is.na(out)]
  out
}

module_id_from_pair <- function(pair_id, module) {
  fifelse(
    pair_id == "main_subcutaneous_obesity_scWAT_to_cachexia_iWAT",
    paste0("subcutaneous_", module),
    paste0("visceral_", module)
  )
}

strip_term_key <- function(x, width = 29) {
  x <- sub("^.*___[0-9]{2}___", "", x)
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

morandi_red <- "#BB837B"
morandi_red_dark <- "#9F6B65"
morandi_blue <- "#899BB1"
morandi_blue_dark <- "#687C95"
morandi_teal <- "#95A897"
morandi_teal_dark <- "#758A79"
morandi_warm <- "#CB9E97"
morandi_purple <- "#8F7F99"
morandi_neutral <- "#B9AAA3"
morandi_mid <- "#EDE0DA"
morandi_paper <- "#F7F2EE"
ink <- "#38393B"
muted <- "#69686B"
grid_col <- "#D8CCC6"

target_module_cols <- c(
  subcutaneous_turquoise = morandi_teal,
  visceral_turquoise = morandi_teal,
  visceral_blue = morandi_blue_dark,
  subcutaneous_brown = morandi_red_dark
)

class_order <- c(
  "common_hub",
  "obesity_specific_hub",
  "cachexia_specific_hub",
  "not_top_hub"
)
class_labs <- c(
  common_hub = "Common",
  obesity_specific_hub = "Obesity-specific",
  cachexia_specific_hub = "Cachexia-specific",
  not_top_hub = "Not top"
)
class_cols <- c(
  common_hub = "#343638",
  obesity_specific_hub = morandi_blue_dark,
  cachexia_specific_hub = morandi_red,
  not_top_hub = "#C8C6C2"
)
class_cols_by_label <- c(
  Common = class_cols[["common_hub"]],
  `Obesity-specific` = class_cols[["obesity_specific_hub"]],
  `Cachexia-specific` = class_cols[["cachexia_specific_hub"]]
)

target_modules <- c(
  "subcutaneous_turquoise",
  "visceral_turquoise",
  "visceral_blue",
  "subcutaneous_brown"
)
fdr_cap <- 4.5

theme_fig <- function(base_size = 8) {
  theme_minimal(base_size = base_size, base_family = "Arial") +
    theme(
      text = element_text(color = ink),
      axis.title = element_text(size = base_size, color = ink),
      axis.text = element_text(size = base_size - 0.7, color = muted),
      axis.line = element_line(linewidth = 0.32, color = "#BEB5AF"),
      axis.ticks = element_line(linewidth = 0.28, color = "#BEB5AF"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.22, color = grid_col),
      strip.background = element_rect(fill = "white", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.1, color = ink),
      legend.title = element_text(size = base_size - 0.7, color = ink),
      legend.text = element_text(size = base_size - 0.7, color = ink),
      plot.margin = margin(5, 6, 5, 6),
      plot.tag = element_text(face = "bold", size = base_size + 6, color = "black"),
      plot.tag.position = c(0, 1)
    )
}

##A##

pres <- read_tsv(file.path(module_dir, "module_preservation_all_stats.tsv"))
pres[, target_id := module_id_from_pair(pair_id, module)]
pres[, pair_short := fifelse(grepl("^Visceral", pair_label), "Visceral", "Subcutaneous")]
pres[, rank_z := frank(-Zsummary.pres, ties.method = "first"), by = pair_short]
pres_plot <- pres[rank_z <= 8 | target_id %chin% target_modules]
pres_plot[, target_highlight := target_id %chin% target_modules]
pres_plot[, fill_col := fifelse(
  target_highlight,
  target_module_cols[as.character(target_id)],
  "#D1CFCA"
)]
pres_plot[is.na(fill_col), fill_col := "#D1CFCA"]
pres_plot <- pres_plot[order(pair_short, Zsummary.pres)]
pres_plot[, y_id := paste(pair_short, module, sep = "__")]
pres_plot[, y_id := factor(y_id, levels = unique(y_id))]
pres_labels <- setNames(pres_plot$module, pres_plot$y_id)

p_a <- ggplot(pres_plot, aes(Zsummary.pres, y_id, fill = fill_col)) +
  geom_col(width = 0.72, color = "#59514E", linewidth = 0.15) +
  geom_vline(xintercept = 2, linetype = "dashed", linewidth = 0.35, color = "#A69D98") +
  geom_vline(xintercept = 10, linetype = "dashed", linewidth = 0.35, color = "#BEB5AF") +
  geom_text(aes(label = sprintf("%.1f", Zsummary.pres)), hjust = -0.12, size = 2.1, color = ink, family = "Arial") +
  facet_wrap(~pair_short, ncol = 1, scales = "free_y") +
  scale_y_discrete(labels = pres_labels) +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0, max(pres_plot$Zsummary.pres, na.rm = TRUE) + 1.4)) +
  labs(tag = "A", x = "Zsummary preservation", y = NULL) +
  theme_fig(base_size = 8)

##B##

dir_plot <- pres[target_id %chin% target_modules, .(
  target_id,
  obesity_cor = as.numeric(ref_condition_cor),
  cachexia_cor = as.numeric(test_condition_cor)
)]
dir_long <- melt(
  dir_plot,
  id.vars = "target_id",
  measure.vars = c("obesity_cor", "cachexia_cor"),
  variable.name = "condition",
  value.name = "correlation"
)
dir_long[, condition := fifelse(condition == "obesity_cor", "Obesity", "Cachexia")]
dir_long[, target_label := factor(module_label(target_id), levels = rev(module_label(target_modules)))]
dir_long[, condition := factor(condition, levels = c("Obesity", "Cachexia"))]
dir_long[, tile_label := sprintf("%.2f", correlation)]

p_b <- ggplot(dir_long, aes(condition, target_label, fill = correlation)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = tile_label), size = 2.55, color = ink, family = "Arial") +
  scale_fill_gradient2(
    low = morandi_blue_dark,
    mid = morandi_paper,
    high = morandi_red_dark,
    midpoint = 0,
    limits = c(-1, 1),
    name = "Disease\ncor."
  ) +
  labs(tag = "B", x = NULL, y = NULL) +
  theme_fig(base_size = 8) +
  guides(fill = "none") +
  theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold", color = ink))

##C##

module_ora <- read_tsv(file.path(ora_dir, "module_genes_msigdb_ORA_top20.tsv"))
module_ora[, p.adjust := as.numeric(p.adjust)]
module_ora[, Count := as.numeric(Count)]

selected_module_terms <- rbindlist(list(
  data.table(
    module = "subcutaneous_turquoise",
    Description = c(
      "HALLMARK_IL6_JAK_STAT3_SIGNALING",
      "HALLMARK_INTERFERON_GAMMA_RESPONSE",
      "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
      "KEGG_CHEMOKINE_SIGNALING_PATHWAY",
      "REACTOME_SIGNALING_BY_INTERLEUKINS",
      "REACTOME_TNF_SIGNALING"
    ),
    display_term = c(
      "IL6/JAK/STAT3",
      "IFN-gamma response",
      "TNF-alpha/NF-kB",
      "Chemokine signaling",
      "Interleukin signaling",
      "TNF signaling"
    )
  ),
  data.table(
    module = "visceral_turquoise",
    Description = c(
      "HALLMARK_COMPLEMENT",
      "HALLMARK_INFLAMMATORY_RESPONSE",
      "KEGG_FC_GAMMA_R_MEDIATED_PHAGOCYTOSIS",
      "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",
      "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES"
    ),
    display_term = c(
      "Complement",
      "Inflammatory response",
      "Fc-gamma phagocytosis",
      "TLR signaling",
      "TLR cascades"
    )
  ),
  data.table(
    module = "visceral_blue",
    Description = c(
      "KEGG_PYRUVATE_METABOLISM",
      "REACTOME_CHREBP_ACTIVATES_METABOLIC_GENE_EXPRESSION",
      "REACTOME_FATTY_ACID_METABOLISM",
      "REACTOME_REGULATION_OF_CHOLESTEROL_BIOSYNTHESIS_BY_SREBP_SREBF"
    ),
    display_term = c(
      "Pyruvate metabolism",
      "ChREBP metabolic genes",
      "Fatty acid metabolism",
      "SREBP cholesterol"
    )
  ),
  data.table(
    module = "subcutaneous_brown",
    Description = c(
      "HALLMARK_MYOGENESIS",
      "REACTOME_MUSCLE_CONTRACTION"
    ),
    display_term = c("Myogenesis", "Muscle contraction")
  )
))
selected_module_terms[, term_rank := .I]
selected_module_terms[, module_label := module_label(module)]
selected_module_terms[, term_key := paste(module_label, sprintf("%02d", term_rank), display_term, sep = "___")]

module_terms <- merge(
  selected_module_terms,
  module_ora,
  by = c("module", "Description"),
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(module_terms$p.adjust)) {
  stop("Selected module ORA terms not found.")
}
module_terms[, neg_log_fdr := neglog10(p.adjust)]
module_terms[, capped_fdr := pmin(neg_log_fdr, fdr_cap)]
module_terms[, module_label := factor(module_label, levels = module_label(target_modules))]
module_terms[, term_key := factor(term_key, levels = rev(selected_module_terms$term_key))]

p_c <- ggplot(module_terms, aes(y = term_key)) +
  geom_segment(
    aes(x = 0, xend = capped_fdr, yend = term_key),
    color = morandi_neutral,
    linewidth = 0.62,
    lineend = "round"
  ) +
  geom_point(aes(x = capped_fdr, fill = capped_fdr), shape = 21, size = 3.25, color = "#6F625E", stroke = 0.22) +
  facet_grid(module_label ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = strip_term_key) +
  scale_fill_gradientn(
    colors = c(morandi_paper, morandi_mid, morandi_warm, morandi_red_dark),
    limits = c(0, fdr_cap),
    breaks = c(0, 1.5, 3, fdr_cap),
    labels = c("0", "1.5", "3.0", paste0(">=", fdr_cap)),
    name = "Capped\n-log10 FDR"
  ) +
  coord_cartesian(xlim = c(0, fdr_cap + 0.15), clip = "off") +
  labs(tag = "C", x = paste0("Capped -log10 FDR (cap=", fdr_cap, ")"), y = NULL) +
  theme_fig(base_size = 7.8) +
  theme(strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank())

##D##

hub <- read_tsv(file.path(hub_dir, "visceral_turquoise_hub_metrics_obesity_cachexia.tsv"))
hub[, hub_score_obesity := as.numeric(hub_score_obesity)]
hub[, hub_score_cachexia := as.numeric(hub_score_cachexia)]
hub[, common_score := as.numeric(common_score)]
hub[, cachexia_gain_score := as.numeric(cachexia_gain_score)]
hub[, obesity_loss_score := as.numeric(obesity_loss_score)]
hub[, hub_class := factor(hub_class, levels = class_order)]
label_genes <- unique(c(
  hub[hub_class == "common_hub"][order(-common_score)][seq_len(min(.N, 4L)), gene],
  hub[hub_class == "cachexia_specific_hub"][order(-cachexia_gain_score)][seq_len(min(.N, 5L)), gene],
  hub[hub_class == "obesity_specific_hub"][order(-obesity_loss_score)][seq_len(min(.N, 3L)), gene]
))
hub[, label := fifelse(gene %chin% label_genes, gene, "")]

p_d <- ggplot(hub, aes(hub_score_obesity, hub_score_cachexia, color = hub_class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.32, color = "#AAA29D") +
  geom_point(alpha = 0.82, size = 1.52) +
  ggrepel::geom_text_repel(
    data = hub[label != ""],
    aes(label = label),
    size = 2.08,
    family = "Arial",
    min.segment.length = 0,
    max.overlaps = Inf,
    box.padding = 0.25,
    show.legend = FALSE
  ) +
  scale_color_manual(values = class_cols, labels = class_labs, name = "Hub class") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = TRUE) +
  labs(tag = "D", x = "Obesity hub score", y = "Cachexia hub score") +
  theme_fig(base_size = 8) +
  guides(color = "none")

##E##

hub_class <- read_tsv(file.path(hub_dir, "visceral_turquoise_hub_class_summary.tsv"))
hub_class[, hub_class := factor(hub_class, levels = class_order)]
hub_class_plot <- hub_class[hub_class != "not_top_hub"]

p_e_bar <- ggplot(hub_class_plot, aes(hub_class, n_genes, fill = hub_class)) +
  geom_col(width = 0.68, color = "#59514E", linewidth = 0.2) +
  geom_text(aes(label = n_genes), vjust = -0.25, size = 2.35, family = "Arial", color = ink) +
  scale_x_discrete(labels = class_labs) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = class_cols, guide = "none") +
  labs(tag = "E", x = NULL, y = "Genes") +
  theme_fig(base_size = 7.2) +
  theme(axis.text.x = element_text(angle = 22, hjust = 1, color = ink))

hub_ora <- read_tsv(file.path(hub_ora_dir, "visceral_turquoise_hub_class_local_ORA_top20.tsv"))
hub_ora[, p.adjust := as.numeric(p.adjust)]
hub_ora[, Count := as.numeric(Count)]

selected_hub_terms <- rbindlist(list(
  data.table(
    hub_class = "common_hub",
    database = c("GO_BP", "GO_BP", "GO_BP", "Reactome", "Reactome"),
    Description = c(
      "myeloid leukocyte migration",
      "myeloid leukocyte activation",
      "positive regulation of macrophage migration",
      "Complement cascade",
      "Toll-like Receptor Cascades"
    ),
    display_term = c(
      "Myeloid migration",
      "Myeloid activation",
      "Macrophage migration",
      "Complement cascade",
      "TLR cascades"
    )
  ),
  data.table(
    hub_class = "obesity_specific_hub",
    database = c("Reactome", "GO_BP", "GO_BP", "Reactome", "Reactome"),
    Description = c(
      "RHO GTPases Activate NADPH Oxidases",
      "leukocyte activation involved in immune response",
      "phagocytosis",
      "Cross-presentation of particulate exogenous antigens (phagosomes)",
      "Degradation of the extracellular matrix"
    ),
    display_term = c(
      "NADPH oxidase",
      "Leukocyte activation",
      "Phagocytosis",
      "Phagosome cross-presentation",
      "ECM degradation"
    )
  ),
  data.table(
    hub_class = "cachexia_specific_hub",
    database = c("GO_BP", "GO_BP", "GO_BP", "Reactome", "Reactome", "Reactome"),
    Description = c(
      "leukocyte activation involved in immune response",
      "myeloid leukocyte mediated immunity",
      "myeloid leukocyte migration",
      "Detoxification of Reactive Oxygen Species",
      "RHO GTPases Activate NADPH Oxidases",
      "VEGFA-VEGFR2 Pathway"
    ),
    display_term = c(
      "Immune-response activation",
      "Myeloid immunity",
      "Myeloid migration",
      "ROS detoxification",
      "NADPH oxidase",
      "VEGF signaling"
    )
  )
))
selected_hub_terms[, term_rank := .I]
selected_hub_terms[, class_label := class_labs[as.character(hub_class)]]
selected_hub_terms[, term_key := paste(class_label, sprintf("%02d", term_rank), display_term, sep = "___")]

hub_terms <- merge(
  selected_hub_terms,
  hub_ora,
  by = c("hub_class", "database", "Description"),
  all.x = TRUE,
  sort = FALSE
)
if ("class_label.x" %in% names(hub_terms)) {
  setnames(hub_terms, "class_label.x", "class_label")
}
if ("class_label.y" %in% names(hub_terms)) {
  hub_terms[, class_label.y := NULL]
}
if (anyNA(hub_terms$p.adjust)) {
  stop("Selected hub ORA terms not found.")
}
hub_terms[, capped_fdr := pmin(neglog10(p.adjust), fdr_cap)]
hub_terms[, class_label := factor(class_label, levels = c("Common", "Obesity-specific", "Cachexia-specific"))]
hub_terms[, term_key := factor(term_key, levels = rev(selected_hub_terms$term_key))]

p_e_ora <- ggplot(hub_terms, aes(y = term_key)) +
  geom_segment(
    aes(x = 0, xend = capped_fdr, yend = term_key, color = class_label),
    linewidth = 0.62,
    alpha = 0.58,
    lineend = "round"
  ) +
  geom_point(aes(x = capped_fdr, fill = capped_fdr), shape = 21, size = 2.8, color = "#6F625E", stroke = 0.22) +
  facet_grid(class_label ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = strip_term_key) +
  scale_color_manual(values = class_cols_by_label, guide = "none") +
  scale_fill_gradientn(
    colors = c(morandi_paper, morandi_mid, morandi_warm, morandi_red_dark),
    limits = c(0, fdr_cap),
    breaks = c(0, 1.5, 3, fdr_cap),
    labels = c("0", "1.5", "3.0", paste0(">=", fdr_cap)),
    name = "Capped\n-log10 FDR"
  ) +
  coord_cartesian(xlim = c(0, fdr_cap + 0.15), clip = "off") +
  labs(x = paste0("Capped -log10 FDR (cap=", fdr_cap, ")"), y = NULL) +
  theme_fig(base_size = 7.1) +
  guides(fill = "none") +
  theme(strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank(), plot.tag = element_blank())

p_e <- p_e_bar / p_e_ora + plot_layout(heights = c(0.36, 1.1))

##F##

fisher <- read_tsv(file.path(hub_dir, "module_RRHO2_quadrant_fisher_all.tsv"))
fisher[, fdr_global := as.numeric(fdr_global)]
fisher[, odds_ratio := as.numeric(odds_ratio)]
fisher[, overlap_n := as.numeric(overlap_n)]
panel_f_targets <- c("subcutaneous_turquoise", "visceral_blue", "visceral_turquoise")
panel_f_quadrants <- c("uu", "dd", "du")
fisher <- fisher[target_id %chin% panel_f_targets & quadrant %chin% panel_f_quadrants]
quadrant_order <- panel_f_quadrants
quadrant_labels <- c(
  uu = "UU\nboth up",
  dd = "DD\nboth down",
  du = "DU\nobesity down\ncachexia up",
  ud = "UD\nobesity up\ncachexia down"
)
fisher[, quadrant := factor(quadrant, levels = quadrant_order)]
fisher[, target_label := factor(
  module_label(target_id),
  levels = rev(module_label(panel_f_targets))
)]
fisher[, sig_score := fifelse(fdr_global < 0.05, pmin(neglog10(fdr_global), 50), 0)]
fisher[, fdr_text := fifelse(
  fdr_global < 0.001,
  "FDR<0.001",
  fifelse(fdr_global < 0.05, paste0("FDR=", signif(fdr_global, 2)), "n.s.")
)]
fisher[, or_text := fifelse(is.infinite(odds_ratio), "Inf", as.character(signif(odds_ratio, 2)))]
fisher[, tile_label := paste0("OR=", or_text, "\n", "n=", overlap_n, "\n", fdr_text)]

p_f <- ggplot(fisher, aes(quadrant, target_label)) +
  geom_tile(aes(fill = sig_score), color = "white", linewidth = 0.7) +
  geom_tile(data = fisher[is_expected_quadrant == TRUE], fill = NA, color = ink, linewidth = 0.75) +
  geom_text(aes(label = tile_label), size = 2.35, lineheight = 0.9, color = ink, family = "Arial") +
  scale_x_discrete(labels = quadrant_labels[quadrant_order]) +
  scale_fill_gradient(low = morandi_paper, high = morandi_red_dark, name = "-log10\nRRHO2 FDR", guide = "none") +
  labs(tag = "F", x = "RRHO2 quadrant", y = NULL) +
  theme_fig(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold", color = ink),
    axis.text.y = element_text(face = "bold", color = ink)
  )
