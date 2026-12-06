suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(miloR)
  library(SingleCellExperiment)
  library(grid)
})

source(file.path("R", "utils.R"), local = TRUE)

source(file.path("R", "adipose_panels.R"), local = TRUE)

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

full_obj_path <- figure_input(4, "adipose.rds")
current_myeloid_path <- figure_input(4, "myeloid.rds")
milo_obj_path <- figure_input(4, "milo.rds")
milo_nhood_path <- figure_input(4, "milo_neighborhoods.csv")

obj <- readRDS(full_obj_path)
myeloid <- readRDS(current_myeloid_path)
DefaultAssay(obj) <- "RNA"
DefaultAssay(myeloid) <- "RNA"

major_levels <- c("B_cells", "T_NK", "Myeloid_cells", "Endothelial_cells", "Fibroblast", "ASPC")
panel_b_major_levels <- c("B_cells", "T_NK", "Myeloid_cells", "Endothelial_cells", "Fibroblast_ASPC")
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

major_colors <- c(
  B_cells = "#BB837B", T_NK = "#899BB1", Myeloid_cells = "#95A897",
  Endothelial_cells = "#CB9E97", Fibroblast = "#687C95", ASPC = "#758A79"
)
mac_short_colors <- c("mac-1" = "#BB837B", "mac-2" = "#899BB1",
                      "mac-3" = "#95A897", "mac-4" = "#CB9E97")
focus_colors <- c(
  "Ccl+ mac" = mac_short_colors[["mac-1"]],
  "Hsp1+ mac" = mac_short_colors[["mac-2"]],
  "Trem2+ mac" = mac_short_colors[["mac-3"]],
  "Mrc1+ mac" = mac_short_colors[["mac-4"]],
  Monocytes = "#95A897",
  Neutrophils = "#899BB1"
)
panelE_colors <- c(mac_short_colors, Monocytes = focus_colors[["Monocytes"]], Neutrophils = focus_colors[["Neutrophils"]])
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

# Panel A. Cachexia adipose UMAP

p_a <- make_dimplot_triptych(obj, global_reduction, "annotation_current_major_split_noTB", major_colors,
                             "condition_fig4_display", c("CAC", "Control"), c("CAC", "Control"),
                             point_size = 0.14)

# Panel B. Major cell-type markers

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

# Panel C. Major cell-type composition

global_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition_fig4_display", "annotation_current_major_split_noTB",
                                             major_levels, "Control", "CAC", denominator_all = FALSE) %>%
  mutate(annotation = factor(annotation, levels = major_levels))
p_c <- plot_propeller_effect(global_propeller, "annotation", "percent_point_delta", major_levels,
                             "CAC - Control (% points)", "CAC", effect_cols)

# Panel D. Major cell-type Milo neighborhoods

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

# Panel E. Myeloid UMAP

p_e <- make_dimplot_triptych(panel_e_obj, "myeloid_umap", "figure4_final_panelE_label", panelE_colors,
                             "condition_fig4_display", c("CAC", "Control"), c("CAC", "Control"),
                             point_size = 0.26)

# Panel F. Myeloid cell-type markers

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

# Panel G. Observed-to-expected ratios

roe_counts <- calc_roe_counts(obj@meta.data, "condition_fig4_display", "figure4_final_focus_label",
                              roe_levels_long, "Control", "CAC")
p_g <- ggplot(roe_counts, aes(x = annotation, y = condition, fill = ROE)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", ROE)), size = 2.4) +
  scale_fill_gradient(low = "#F7F2EE", high = morandi_red, name = "R/OE") +
  labs(title = "R/OE", x = NULL, y = NULL) +
  panel_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
        axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right")

# Panel H. Myeloid composition relative to all cells

focus_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition_fig4_display", "figure4_final_focus_label",
                                            abundance_levels_long, "Control", "CAC", denominator_all = TRUE) %>%
  mutate(annotation = factor(annotation, levels = abundance_levels_long))
p_h <- plot_propeller_effect(focus_propeller, "annotation", "percent_point_delta", abundance_axis_levels,
                             "CAC - Control (% points)", "CAC", effect_cols) +
  labs(title = "Propeller / composition")

# Panel I. Myeloid Milo neighborhoods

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
p_i <- plot_milo_nhood(focus_milo, "annotation", abundance_axis_levels, "log Fold change", "CAC", effect_cols)

figure4_panels <- list(A = p_a, B = p_b, C = p_c, D = p_d, E = p_e, F = p_f, G = p_g, H = p_h, I = p_i)
if (sys.nframe() == 0) export_panels(figure4_panels, 4)
