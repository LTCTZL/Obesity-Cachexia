suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(miloR)
  library(SingleCellExperiment)
  library(monocle)
  library(Biobase)
  library(pheatmap)
  library(RColorBrewer)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(msigdbr)
  library(ggrepel)
  library(grid)
})
project_root <- Sys.getenv("OBESITY_CACHEXIA_DATA", "data")
analysis_dir <- file.path(project_root, "mouse", "RROH", "analysis_RRHO2_enrichment")
fig5_cat_palette <- c(
  "#BB837B", "#899BB1", "#95A897", "#CB9E97", "#687C95", "#758A79",
  "#DBB8B2", "#BBC4CC", "#A88C72", "#8F7F99", "#B7A178", "#6F9297",
  "#AD9A8E", "#7E8C93", "#B08B8A", "#9AAEBC"
)

morandi_hex <- function(x, ...) {
  source <- toupper(as.character(x))
  map <- c(
    "#B40426" = "#BB837B", "#C44E52" = "#BB837B", "#E15759" = "#BB837B",
    "#E64B35" = "#BB837B", "#D7301F" = "#BB837B", "#F25B55" = "#CB9E97",
    "#3B4CC0" = "#899BB1", "#4C72B0" = "#899BB1", "#2E86FF" = "#899BB1",
    "#4DBBD5" = "#BBC4CC", "#A7C7D6" = "#BBC4CC", "#00AEB8" = "#BBC4CC",
    "#1A9850" = "#95A897", "#55A868" = "#758A79", "#00A087" = "#95A897",
    "#3A7F6B" = "#95A897", "#7A9A01" = "#95A897", "#008F4F" = "#95A897",
    "#6D62A8" = "#8F7F99", "#8172B2" = "#8F7F99", "#7A4CC2" = "#8F7F99",
    "#DD8452" = "#CB9E97", "#F07C12" = "#A88C72", "#D98500" = "#A88C72",
    "#E69F00" = "#B7A178", "#A98F00" = "#B7A178", "#8B5A1C" = "#A88C72",
    "#8C564B" = "#AD9A8E", "#9467BD" = "#8F7F99", "#C77CFF" = "#DBB8B2",
    "#F7FBFF" = "#F7F2EE", "#C6DBEF" = "#BBC4CC", "#6BAED6" = "#899BB1",
    "#2171B5" = "#687C95", "#08306B" = "#465971", "#2F3F4A" = "#465971",
    "#667F90" = "#899BB1", "#1F2A44" = "#465971", "#8B95AC" = "#899BB1",
    "#F2EEE9" = "#EDE0DA", "#BBA29D" = "#DBB8B2", "#9A514F" = "#9F6B65"
  )
  out <- unname(map[source])
  missing <- is.na(out)
  if (any(missing)) {
    out[missing] <- rep(fig5_cat_palette, length.out = length(out))[missing]
  }
  out
}

morandi_named <- function(x) {
  stats::setNames(rep(fig5_cat_palette, length.out = length(x)), names(x))
}

morandi_red <- "#BB837B"
morandi_blue <- "#899BB1"
morandi_blue_dark <- "#687C95"
morandi_teal <- "#95A897"
morandi_warm <- "#CB9E97"
morandi_purple <- "#8F7F99"
morandi_neutral <- "#B9AAA3"
morandi_mid <- "#EDE0DA"
ink <- "#38393B"
muted <- "#69686B"
grid_col <- "#D8CCC6"

panel_theme <- theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.3),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    legend.title = element_blank(),
    legend.key.height = unit(0.12, "in"),
    legend.key.width = unit(0.12, "in")
  )

abundance_theme <- theme_bw(base_size = 8, base_family = "Arial") +
  theme(
    panel.grid.major.y = element_line(color = "#E7DCD7", linewidth = 0.25),
    panel.grid.major.x = element_line(color = "#EAE1DD", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#958C89", fill = NA, linewidth = 0.35),
    axis.text = element_text(color = ink, size = 7),
    axis.title = element_text(color = ink, size = 8),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 9),
    legend.position = "top",
    legend.title = element_blank(),
    legend.key.height = unit(0.10, "in"),
    legend.key.width = unit(0.18, "in"),
    plot.margin = margin(2, 4, 2, 2)
  )

theme_pub <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.3, colour = ink),
      axis.ticks = element_line(linewidth = 0.3, colour = ink),
      axis.text = element_text(colour = ink),
      legend.title = element_text(size = base_size - 0.3),
      legend.text = element_text(size = base_size - 0.7),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}

dimplot_one <- function(obj, reduction, group_col, colors, title, point_size, show_y = TRUE) {
  p <- Seurat::DimPlot(
    obj,
    reduction = reduction,
    group.by = group_col,
    cols = colors,
    pt.size = point_size,
    raster = TRUE,
    raster.dpi = c(600, 600),
    shuffle = FALSE
  ) +
    labs(title = title, x = "UMAP_1", y = "UMAP_2") +
    panel_theme +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 7),
      aspect.ratio = 0.56,
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      plot.margin = margin(2, 2, 2, 2)
    ) +
    guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1), ncol = 1))
  if (!show_y) {
    p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  p
}

subset_meta <- function(obj, col, value) {
  vals <- obj[[col]][, 1]
  subset(obj, cells = colnames(obj)[as.character(vals) == value])
}

make_dimplot_triptych <- function(obj, reduction, group_col, colors, condition_col, condition_values, condition_titles,
                                  point_size = 0.1) {
  p1 <- dimplot_one(
    subset_meta(obj, condition_col, condition_values[1]),
    reduction, group_col, colors, condition_titles[1], point_size, show_y = TRUE
  ) + NoLegend()
  p2 <- dimplot_one(
    subset_meta(obj, condition_col, condition_values[2]),
    reduction, group_col, colors, condition_titles[2], point_size, show_y = FALSE
  ) + NoLegend()
  p3 <- dimplot_one(obj, reduction, group_col, colors, "", point_size, show_y = FALSE)
  p1 | p2 | p3
}

calc_pooled_effect_sizes <- function(md, condition_col, label_col, label_levels, control_label, case_label,
                                     denominator_all = FALSE) {
  denominator_md <- md %>%
    mutate(condition_for_effect = factor(.data[[condition_col]], levels = c(control_label, case_label))) %>%
    filter(!is.na(condition_for_effect))
  plot_md <- denominator_md %>%
    mutate(annotation_for_effect = factor(.data[[label_col]], levels = label_levels)) %>%
    filter(!is.na(annotation_for_effect))
  totals <- if (denominator_all) {
    denominator_md %>% dplyr::count(condition_for_effect, name = "total_cells")
  } else {
    plot_md %>% dplyr::count(condition_for_effect, name = "total_cells")
  }
  base <- expand_grid(
    condition_for_effect = factor(c(control_label, case_label), levels = c(control_label, case_label)),
    annotation_for_effect = factor(label_levels, levels = label_levels)
  )
  base %>%
    left_join(
      plot_md %>% dplyr::count(condition_for_effect, annotation_for_effect, name = "cells"),
      by = c("condition_for_effect", "annotation_for_effect")
    ) %>%
    left_join(totals, by = "condition_for_effect") %>%
    mutate(
      cells = replace_na(cells, 0L),
      fraction = cells / total_cells
    ) %>%
    pivot_wider(
      names_from = condition_for_effect,
      values_from = c(cells, total_cells, fraction),
      names_glue = "{.value}_{condition_for_effect}"
    ) %>%
    mutate(
      percent_point_delta = 100 * (.data[[paste0("fraction_", case_label)]] - .data[[paste0("fraction_", control_label)]]),
      log2_fraction_fc = log2((.data[[paste0("fraction_", case_label)]] + 1e-6) /
        (.data[[paste0("fraction_", control_label)]] + 1e-6)),
      abs_delta_fraction = abs(percent_point_delta) / 100
    ) %>%
    rename(annotation = annotation_for_effect) %>%
    arrange(desc(abs_delta_fraction))
}

plot_propeller_effect <- function(df, label_col, effect_col, levels_use, xlab, case_name,
                                  effect_cols) {
  plot_df <- df %>%
    mutate(
      annotation_plot = factor(.data[[label_col]], levels = levels_use),
      effect_plot = as.numeric(.data[[effect_col]]),
      direction_plot = factor(
        ifelse(effect_plot >= 0, paste0("Enriched in ", case_name), paste0("Depleted in ", case_name)),
        levels = c(paste0("Depleted in ", case_name), paste0("Enriched in ", case_name))
      )
    ) %>%
    filter(!is.na(annotation_plot), is.finite(effect_plot))
  xlim_abs <- max(abs(plot_df$effect_plot), na.rm = TRUE)
  xlim_abs <- max(xlim_abs * 1.08, 1)

  ggplot(plot_df, aes(x = effect_plot, y = annotation_plot)) +
    geom_vline(xintercept = 0, color = muted, linewidth = 0.35) +
    geom_segment(
      aes(x = 0, xend = effect_plot, yend = annotation_plot, color = direction_plot),
      linewidth = 1.4,
      lineend = "round"
    ) +
    geom_point(aes(color = direction_plot), size = 2.0) +
    scale_color_manual(values = effect_cols[c(paste0("Depleted in ", case_name), paste0("Enriched in ", case_name))],
                       drop = FALSE) +
    scale_x_continuous(limits = c(-xlim_abs, xlim_abs), oob = squish) +
    labs(title = NULL, x = xlab, y = NULL) +
    abundance_theme +
    theme(legend.position = "none")
}

plot_milo_nhood <- function(df, label_col, levels_use, xlab, case_name, effect_cols, threshold = 1) {
  plot_df <- df %>%
    mutate(
      logFC = as.numeric(logFC),
      annotation_plot = factor(.data[[label_col]], levels = levels_use),
      direction_plot = factor(
        ifelse(logFC <= -threshold, paste0("Depleted in ", case_name),
          ifelse(logFC >= threshold, paste0("Enriched in ", case_name), "Neutral")
        ),
        levels = c(paste0("Depleted in ", case_name), "Neutral", paste0("Enriched in ", case_name))
      )
    ) %>%
    filter(!is.na(annotation_plot), is.finite(logFC))

  xcap <- quantile(abs(plot_df$logFC), 0.995, na.rm = TRUE)
  xcap <- min(max(xcap, 1.5), 10)
  plot_df <- plot_df %>% mutate(logFC_plot = pmax(pmin(logFC, xcap), -xcap))

  ggplot(plot_df, aes(x = logFC_plot, y = annotation_plot)) +
    geom_vline(xintercept = 0, color = muted, linewidth = 0.35) +
    geom_point(
      aes(color = direction_plot),
      position = position_jitter(width = 0, height = 0.11, seed = 20260831),
      size = 0.55,
      alpha = 0.58,
      stroke = 0
    ) +
    stat_summary(aes(group = annotation_plot), fun = median, geom = "point", shape = 95, size = 5.0, color = ink) +
    scale_color_manual(values = effect_cols, breaks = c(paste0("Depleted in ", case_name), paste0("Enriched in ", case_name)),
                       drop = FALSE) +
    scale_x_continuous(limits = c(-xcap, xcap), oob = squish) +
    labs(title = "Milo neighborhoods", x = xlab, y = NULL) +
    abundance_theme
}

collapse_broad <- function(x) {
  case_when(
    x %in% c("Monocyte", "Macrophage", "Neutrophil", "DC", "Mast") ~ "Myeloid",
    x == "EC" ~ "Endothelial",
    x == "Smooth_Muscle" ~ "Smooth muscle",
    x %in% c("Epi", "Epididymis", "Glial") ~ NA_character_,
    TRUE ~ as.character(x)
  )
}

diet_from_intervention <- function(x) {
  case_when(
    x %in% c("SH", "TH") ~ "HFD",
    x %in% c("SC", "TC") ~ "Chow",
    TRUE ~ NA_character_
  )
}

split_fibro_aspc_major <- function(major_label, stromal_label) {
  out <- as.character(major_label)
  stromal <- as.character(stromal_label)
  split_idx <- out == "Fibroblast_ASPC"
  out[split_idx & stromal == "Fibroblast"] <- "Fibroblast"
  out[split_idx & stromal == "ASPC"] <- "ASPC"
  unresolved <- split_idx & !stromal %in% c("Fibroblast", "ASPC")
  if (any(unresolved, na.rm = TRUE)) {
    stop("Cannot split all Fibroblast_ASPC cells: ", sum(unresolved, na.rm = TRUE))
  }
  out
}

calc_roe_counts <- function(md, condition_col, label_col, label_levels, control_label, case_label) {
  plot_md <- md %>%
    mutate(
      condition = factor(.data[[condition_col]], levels = c(control_label, case_label)),
      annotation = factor(.data[[label_col]], levels = label_levels)
    ) %>%
    filter(!is.na(condition), !is.na(annotation))
  counts <- expand_grid(
    condition = factor(c(control_label, case_label), levels = c(control_label, case_label)),
    annotation = factor(label_levels, levels = label_levels)
  ) %>%
    left_join(plot_md %>% dplyr::count(condition, annotation, name = "Freq"), by = c("condition", "annotation")) %>%
    mutate(Freq = replace_na(Freq, 0L))
  total <- sum(counts$Freq)
  counts %>%
    group_by(condition) %>%
    mutate(row_total = sum(Freq)) %>%
    ungroup() %>%
    group_by(annotation) %>%
    mutate(col_total = sum(Freq)) %>%
    ungroup() %>%
    mutate(ROE = ifelse(row_total * col_total > 0, Freq / (row_total * col_total / total), NA_real_))
}

project_dir <- file.path(project_root, "single-cell/obese/GSE183288")
tab_source <- file.path(project_dir, "results/figure3_exact_figure4_style_20260823")

obj <- qs::qread(file.path(project_dir, "GSE183288_adipose_scWAT_vWAT.qs"))
myeloid <- qs::qread(file.path(project_dir, "objects/GSE183288_adipose_myeloid_annotation_v1.qs"))
DefaultAssay(obj) <- "RNA"
DefaultAssay(myeloid) <- "RNA"

broad_levels <- c("ASC", "T", "B", "NK", "Myeloid", "ILC", "Plasma", "Endothelial", "Fibroblast", "Smooth muscle")
fine_levels <- c("Classic_monocyte", "Nonclassic_monocyte", "Resident_macrophage", "LAM", "DC", "Neutrophil", "Mast")
fine_axis_levels <- rev(fine_levels)
global_returned_levels <- c("ASC", "T", "B", "NK", fine_levels, "ILC", "Plasma", "Endothelial", "Fibroblast", "Smooth muscle")
broad_colors <- morandi_named(c(
  ASC = "#D98500", T = "#E645D6", B = "#F25B55", NK = "#7A4CC2", Myeloid = "#008F4F",
  ILC = "#9467BD", Plasma = "#E69F00", Endothelial = "#A98F00", Fibroblast = "#00AEB8",
  `Smooth muscle` = "#8C564B"
))
fine_colors <- morandi_named(c(
  Classic_monocyte = "#D7301F", Nonclassic_monocyte = "#1A9850", Resident_macrophage = "#8B5A1C",
  LAM = "#7A4CC2", DC = "#2E86FF", Neutrophil = "#E15759", Mast = "#C77CFF"
))
global_returned_colors <- c(
  broad_colors[c("ASC", "T", "B", "NK")],
  fine_colors,
  broad_colors[c("ILC", "Plasma", "Endothelial", "Fibroblast", "Smooth muscle")]
)
effect_cols <- c(
  "Depleted in HFD" = morandi_purple,
  "Neutral" = morandi_neutral,
  "Enriched in HFD" = morandi_red
)

obj$condition <- factor(diet_from_intervention(obj$intervention_group), levels = c("Chow", "HFD"))
obj$figure3_broad_label <- factor(collapse_broad(obj$cell_type_label), levels = broad_levels)
obj <- subset(obj, cells = colnames(obj)[!is.na(obj$condition) & !is.na(obj$figure3_broad_label)])

myeloid$condition <- factor(diet_from_intervention(myeloid$intervention_group), levels = c("Chow", "HFD"))
myeloid$myeloid_annotation_v1 <- factor(as.character(myeloid$myeloid_annotation_v1), levels = fine_levels)
myeloid <- subset(myeloid, cells = colnames(myeloid)[!is.na(myeloid$condition) & !is.na(myeloid$myeloid_annotation_v1)])

fine_map <- stats::setNames(as.character(myeloid$myeloid_annotation_v1), colnames(myeloid))
returned_label <- as.character(obj$figure3_broad_label)
overlap_cells <- intersect(colnames(obj), names(fine_map))
returned_label[match(overlap_cells, colnames(obj))] <- fine_map[overlap_cells]
obj$figure3_global_returned_label <- factor(returned_label, levels = global_returned_levels)

##A##

p_a <- make_dimplot_triptych(obj, "umap", "figure3_broad_label", broad_colors, "condition",
                             c("HFD", "Chow"), c("HFD", "Chow"), point_size = 0.06)

##B##

broad_markers <- c(
  "Pdgfra", "Dpp4", "Cd34", "Cd3d", "Cd3e", "Ms4a1", "Cd79a", "Cd79b", "Nkg7", "Klrb1c",
  "Lyz2", "Tyrobp", "Csf1r", "Il7r", "Rora", "Jchain", "Mzb1", "Pecam1", "Kdr",
  "Col1a1", "Dcn", "Acta2", "Tagln"
)
broad_markers <- broad_markers[broad_markers %in% rownames(obj)]
p_b <- DotPlot(obj, features = broad_markers, group.by = "figure3_broad_label", assay = "RNA", dot.scale = 5) +
  scale_color_gradient2(low = morandi_blue, mid = morandi_mid, high = morandi_red, midpoint = 0,
                        name = "Scaled\nexpression") +
  labs(title = NULL, x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(size = 7), legend.position = "right")

##C##

global_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition", "figure3_broad_label", broad_levels,
                                             "Chow", "HFD", denominator_all = FALSE) %>%
  mutate(annotation = factor(annotation, levels = broad_levels))
p_c <- plot_propeller_effect(global_propeller, "annotation", "percent_point_delta", broad_levels,
                             "HFD - Chow (% points)", "HFD", effect_cols)

##D##

broad_milo <- readr::read_tsv(
  file.path(project_dir, "results/figure3_draft/figure3_broad_allcell_milo_SH_vs_SC_nhoods.tsv"),
  show_col_types = FALSE
) %>%
  mutate(annotation = factor(figure3_broad_label, levels = broad_levels), logFC = as.numeric(logFC)) %>%
  filter(!is.na(annotation), is.finite(logFC))
p_d <- plot_milo_nhood(broad_milo, "annotation", broad_levels, "log Fold change", "HFD", effect_cols)

##E##

p_e <- make_dimplot_triptych(myeloid, "umap.myeloid", "myeloid_annotation_v1", fine_colors, "condition",
                             c("HFD", "Chow"), c("HFD", "Chow"), point_size = 0.26)

##F##

myeloid$figure3_myeloid_marker_label <- factor(as.character(myeloid$myeloid_annotation_v1), levels = fine_axis_levels)
fine_markers <- c(
  "Ly6c2", "Vcan", "Plac8", "Cd300e", "Ace", "Treml4", "Lyve1", "Gas6", "Mrc1",
  "Trem2", "Gpnmb", "Spp1", "Lpl", "Fscn1", "Ccl22", "Cd74", "S100a8", "S100a9",
  "Retnlg", "Cpa3", "Mcpt4", "Cma1"
)
fine_markers <- fine_markers[fine_markers %in% rownames(myeloid)]
p_f <- DotPlot(myeloid, features = fine_markers, group.by = "figure3_myeloid_marker_label",
               assay = "RNA", dot.scale = 5) +
  scale_color_gradient2(low = morandi_blue, mid = morandi_mid, high = morandi_red, midpoint = 0,
                        name = "Scaled\nexpression") +
  labs(title = NULL, x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(size = 8), legend.position = "right")

##G##

global_focus_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition", "figure3_global_returned_label",
                                                   fine_levels, "Chow", "HFD", denominator_all = TRUE) %>%
  mutate(annotation = factor(annotation, levels = fine_levels))
p_h <- plot_propeller_effect(global_focus_propeller, "annotation", "percent_point_delta", fine_axis_levels,
                             "HFD - Chow (% points)", "HFD", effect_cols) +
  labs(title = "Propeller / composition")

##H##

fine_milo <- readr::read_tsv(
  file.path(project_dir, "results/figure3_draft/figure3_fine_myeloid_milo_nhood_logfc_v2.tsv"),
  show_col_types = FALSE
) %>%
  filter(dataset == "GSE183288") %>%
  mutate(annotation = factor(cell_type, levels = fine_levels), logFC = as.numeric(logFC)) %>%
  filter(!is.na(annotation), is.finite(logFC))
p_i <- plot_milo_nhood(fine_milo, "annotation", fine_axis_levels, "log Fold change", "HFD", effect_cols)

figure3_panels <- list(A=p_a, B=p_b, C=p_c, D=p_d, E=p_e, F=p_f, G=p_h, H=p_i)
