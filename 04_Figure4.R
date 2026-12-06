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

root_dir <- project_root
review_dir <- file.path(
  root_dir, "mouse/RROH/analysis_RRHO2_enrichment/results",
  "figure4_myeloid_recluster_resolution_sweep_20260811/marker_review_res0p2"
)
abundance_dir <- file.path(review_dir, "unmerged_mac0_mac1_mac2_abundance_no_TB_contaminants")
current_myeloid_dir <- file.path(review_dir, "unmerged_mac0_mac1_mac2_vision_lam")
full_obj_path <- file.path(abundance_dir, "objects/figure4_full_object_current_unmerged_noTB_abundance_labels.rds")
current_myeloid_path <- file.path(current_myeloid_dir, "objects/figure4_myeloid_res0p2_unmerged_mac_labels_with_lam_score.rds")
milo_obj_path <- file.path(abundance_dir, "objects/miloR_current_annotation_noTB_object.rds")
milo_nhood_path <- file.path(abundance_dir, "tables/21_miloR_nhood_results_current_annotation_noTB.csv")

obj <- readRDS(full_obj_path)
myeloid <- readRDS(current_myeloid_path)
DefaultAssay(obj) <- "RNA"
DefaultAssay(myeloid) <- "RNA"

major_levels <- c("B_cells", "T_NK", "Myeloid_cells", "Endothelial_cells", "Fibroblast", "ASPC")
panel_b_major_levels <- c("B_cells", "T_NK", "Myeloid_cells", "Endothelial_cells", "Fibroblast_ASPC")
old_mac_levels <- c("Mac_inflammatory", "Mac_Hspa1_stress", "Mac_lipid_Gpnmb", "Mac_resident_Mrc1")
short_mac_levels <- c("mac-1", "mac-2", "mac-3", "mac-4")
old_to_short <- c("Mac_inflammatory" = "mac-1", "Mac_Hspa1_stress" = "mac-2",
                  "Mac_lipid_Gpnmb" = "mac-3", "Mac_resident_Mrc1" = "mac-4")
old_to_long <- c("Mac_inflammatory" = "Ccl+ mac", "Mac_Hspa1_stress" = "Hsp1+ mac",
                 "Mac_lipid_Gpnmb" = "Trem2+ mac", "Mac_resident_Mrc1" = "Mrc1+ mac")
old_focus_to_long <- c(old_to_long, "Monocytes" = "Monocytes", "Neutrophils" = "Neutrophils")
focus_levels_long <- c("Ccl+ mac", "Hsp1+ mac", "Trem2+ mac", "Mrc1+ mac", "Monocytes", "Neutrophils")
abundance_levels_long <- focus_levels_long
abundance_axis_levels <- rev(abundance_levels_long)
roe_levels_long <- c("Monocytes", "Ccl+ mac", "Hsp1+ mac", "Trem2+ mac", "Mrc1+ mac")
display_global_levels <- c(
  "B_cells", "T_NK", "Ccl+ mac", "Hsp1+ mac", "Trem2+ mac", "Mrc1+ mac",
  "Monocytes", "Neutrophils", "Endothelial_cells", "Fibroblast", "ASPC"
)

major_colors <- morandi_named(c(
  B_cells = "#F25B55", T_NK = "#E645D6", Myeloid_cells = "#008F4F",
  Endothelial_cells = "#A98F00", Fibroblast = "#00AEB8", ASPC = "#D98500"
))
mac_short_colors <- morandi_named(c("mac-1" = "#D7301F", "mac-2" = "#F07C12", "mac-3" = "#7A4CC2", "mac-4" = "#8B5A1C"))
focus_colors <- c(
  "Ccl+ mac" = mac_short_colors[["mac-1"]],
  "Hsp1+ mac" = mac_short_colors[["mac-2"]],
  "Trem2+ mac" = mac_short_colors[["mac-3"]],
  "Mrc1+ mac" = mac_short_colors[["mac-4"]],
  Monocytes = morandi_hex("#1A9850"),
  Neutrophils = morandi_hex("#2E86FF")
)
panelE_colors <- c(mac_short_colors, Monocytes = focus_colors[["Monocytes"]], Neutrophils = focus_colors[["Neutrophils"]])
global_named_colors <- c(
  B_cells = major_colors[["B_cells"]],
  T_NK = major_colors[["T_NK"]],
  focus_colors,
  Endothelial_cells = major_colors[["Endothelial_cells"]],
  Fibroblast = major_colors[["Fibroblast"]],
  ASPC = major_colors[["ASPC"]]
)
effect_cols <- c(
  "Depleted in CAC" = morandi_purple,
  "Neutral" = morandi_neutral,
  "Enriched in CAC" = morandi_red
)

obj$condition_fig4_display <- factor(as.character(obj$condition_fig4_display), levels = c("Control", "CAC"))
obj$annotation_panelB_major_noTB <- factor(as.character(obj$annotation_current_major_noTB), levels = panel_b_major_levels)
obj$annotation_current_major_split_noTB <- factor(
  split_fibro_aspc_major(obj$annotation_current_major_noTB, obj$annotation_WTplusCAC),
  levels = major_levels
)
obj_old_da <- as.character(obj$annotation_da)
global_named <- as.character(obj$annotation_current_major_split_noTB)
global_named[obj_old_da %in% names(old_focus_to_long)] <- unname(old_focus_to_long[obj_old_da[obj_old_da %in% names(old_focus_to_long)]])
global_named[is.na(global_named)] <- as.character(obj$annotation_current_major_split_noTB[is.na(global_named)])
obj$figure4_final_global_label <- factor(global_named, levels = display_global_levels)
obj$figure4_final_focus_label <- factor(
  ifelse(obj_old_da %in% names(old_focus_to_long), unname(old_focus_to_long[obj_old_da]), NA_character_),
  levels = focus_levels_long
)

myeloid$condition_fig4_display <- factor(ifelse(as.character(myeloid$condition_WTplusCAC) == "WT_CAC", "CAC", "Control"),
                                         levels = c("Control", "CAC"))
myeloid_old_da <- as.character(myeloid$annotation_da)
myeloid$figure4_final_panelE_label <- factor(
  dplyr::case_when(
    myeloid_old_da %in% names(old_to_short) ~ unname(old_to_short[myeloid_old_da]),
    myeloid_old_da == "Monocytes" ~ "Monocytes",
    myeloid_old_da == "Neutrophils" ~ "Neutrophils",
    TRUE ~ NA_character_
  ),
  levels = c(short_mac_levels, "Monocytes", "Neutrophils")
)
myeloid$figure4_final_focus_label <- factor(
  ifelse(myeloid_old_da %in% names(old_focus_to_long), unname(old_focus_to_long[myeloid_old_da]), NA_character_),
  levels = focus_levels_long
)
myeloid$figure4_final_old_mac_long <- factor(
  ifelse(myeloid_old_da %in% names(old_to_long), unname(old_to_long[myeloid_old_da]), NA_character_),
  levels = unname(old_to_long)
)
panel_e_cells <- colnames(myeloid)[!is.na(myeloid$figure4_final_panelE_label)]
panel_e_obj <- subset(myeloid, cells = panel_e_cells)

global_reduction <- if ("umap_harmony_restored_merged" %in% Reductions(obj)) {
  "umap_harmony_restored_merged"
} else if ("umap_harmony" %in% Reductions(obj)) {
  "umap_harmony"
} else {
  stop("No global UMAP reduction found.")
}

##A##

p_a <- make_dimplot_triptych(obj, global_reduction, "annotation_current_major_split_noTB", major_colors,
                             "condition_fig4_display", c("CAC", "Control"), c("CAC", "Control"),
                             point_size = 0.14)

##B##

major_markers <- c(
  "Ms4a1", "Cd79a", "Cd79b", "Cd3d", "Cd3e", "Nkg7", "Gzma", "Lyz2", "C1qa", "C1qb", "Aif1",
  "Pecam1", "Cdh5", "Kdr", "Dcn", "Lum", "Col1a1", "Pdgfra"
)
major_markers <- major_markers[major_markers %in% rownames(obj)]
p_b <- DotPlot(obj, features = major_markers, group.by = "annotation_panelB_major_noTB", assay = "RNA", dot.scale = 5) +
  scale_color_gradient2(low = morandi_blue, mid = morandi_mid, high = morandi_red, midpoint = 0,
                        name = "Scaled\nexpression") +
  labs(title = NULL, x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(size = 8), legend.position = "right")

##C##

global_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition_fig4_display", "annotation_current_major_split_noTB",
                                             major_levels, "Control", "CAC", denominator_all = FALSE) %>%
  mutate(annotation = factor(annotation, levels = major_levels))
p_c <- plot_propeller_effect(global_propeller, "annotation", "percent_point_delta", major_levels,
                             "CAC - Control (% points)", "CAC", effect_cols)

##D##

milo <- readRDS(milo_obj_path)
milo_major_source <- if ("annotation_current_major_noTB" %in% colnames(as.data.frame(colData(milo)))) {
  colData(milo)$annotation_current_major_noTB
} else {
  obj$annotation_current_major_noTB[match(colnames(milo), colnames(obj))]
}
milo_stromal_source <- if ("annotation_WTplusCAC" %in% colnames(as.data.frame(colData(milo)))) {
  colData(milo)$annotation_WTplusCAC
} else {
  obj$annotation_WTplusCAC[match(colnames(milo), colnames(obj))]
}
colData(milo)$annotation_current_major_split_noTB <- factor(
  split_fibro_aspc_major(milo_major_source, milo_stromal_source),
  levels = major_levels
)
global_milo_raw <- read.csv(milo_nhood_path, check.names = FALSE) %>%
  dplyr::select(-any_of(c("annotation_current_major_split_noTB", "annotation_current_major_split_noTB_fraction")))
global_milo <- annotateNhoods(milo, global_milo_raw, coldata_col = "annotation_current_major_split_noTB") %>%
  mutate(annotation = factor(annotation_current_major_split_noTB, levels = major_levels)) %>%
  filter(!is.na(annotation))
p_d <- plot_milo_nhood(global_milo, "annotation", major_levels, "log Fold change", "CAC", effect_cols)

##E##

p_e <- make_dimplot_triptych(panel_e_obj, "myeloid_umap", "figure4_final_panelE_label", panelE_colors,
                             "condition_fig4_display", c("CAC", "Control"), c("CAC", "Control"),
                             point_size = 0.26)

##F##

marker_obj <- subset(myeloid, cells = panel_e_cells)
marker_obj$figure4_final_marker_label <- factor(as.character(marker_obj$figure4_final_panelE_label),
                                                levels = c("Neutrophils", "Monocytes", "mac-4", "mac-3", "mac-2", "mac-1"))
focus_markers <- c(
  "S100a8", "S100a9", "Cxcr2", "Retnlg", "Ly6c2", "Ccr2", "Vcan", "Lst1", "Mrc1", "Folr2",
  "Cbr2", "Cd163", "Gpnmb", "Trem2", "Lgals3", "Lpl", "Hspa1a", "Hspa1b", "Hspb1", "Dnaja1",
  "Jun", "Fos", "Ccl2", "Ccl3", "Ccl4", "Il1b", "Nfkbia"
)
focus_markers <- unique(focus_markers[focus_markers %in% rownames(marker_obj)])
p_f <- DotPlot(marker_obj, features = focus_markers, group.by = "figure4_final_marker_label",
               assay = "RNA", dot.scale = 5) +
  scale_color_gradient2(low = morandi_blue, mid = morandi_mid, high = morandi_red, midpoint = 0,
                        name = "Scaled\nexpression") +
  labs(title = NULL, x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(size = 8), legend.position = "right")

##G##

roe_counts <- calc_roe_counts(obj@meta.data, "condition_fig4_display", "figure4_final_focus_label",
                              roe_levels_long, "Control", "CAC")
p_h <- ggplot(roe_counts, aes(x = annotation, y = condition, fill = ROE)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", ROE)), size = 2.4) +
  scale_fill_gradient(low = "#F7F2EE", high = morandi_red, name = "R/OE") +
  labs(title = "R/OE", x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right")

##H##

focus_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition_fig4_display", "figure4_final_focus_label",
                                            abundance_levels_long, "Control", "CAC", denominator_all = TRUE) %>%
  mutate(annotation = factor(annotation, levels = abundance_levels_long))
p_i <- plot_propeller_effect(focus_propeller, "annotation", "percent_point_delta", abundance_axis_levels,
                             "CAC - Control (% points)", "CAC", effect_cols) +
  labs(title = "Propeller / composition")

##I##

milo_old_da <- if ("annotation_da" %in% colnames(as.data.frame(colData(milo)))) {
  as.character(colData(milo)$annotation_da)
} else {
  as.character(obj$annotation_da[match(colnames(milo), colnames(obj))])
}
colData(milo)$figure4_final_focus_label <- factor(
  ifelse(milo_old_da %in% names(old_focus_to_long), unname(old_focus_to_long[milo_old_da]), NA_character_),
  levels = focus_levels_long
)
focus_milo_raw <- read.csv(milo_nhood_path, check.names = FALSE) %>%
  dplyr::select(-any_of(c("figure4_final_focus_label", "figure4_final_focus_label_fraction")))
focus_milo <- annotateNhoods(milo, focus_milo_raw, coldata_col = "figure4_final_focus_label") %>%
  mutate(annotation = factor(figure4_final_focus_label, levels = abundance_levels_long)) %>%
  filter(!is.na(annotation))
p_j <- plot_milo_nhood(focus_milo, "annotation", abundance_axis_levels, "log Fold change", "CAC", effect_cols)

figure4_panels <- list(A=p_a, B=p_b, C=p_c, D=p_d, E=p_e, F=p_f, G=p_h, H=p_i, I=p_j)
