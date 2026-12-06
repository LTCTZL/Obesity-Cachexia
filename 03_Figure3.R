suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

source(file.path("R", "utils.R"), local = TRUE)

source(file.path("R", "adipose_panels.R"), local = TRUE)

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

obj <- qs::qread(figure_input(3, "adipose.qs"))
myeloid <- qs::qread(figure_input(3, "myeloid.qs"))
DefaultAssay(obj) <- "RNA"
DefaultAssay(myeloid) <- "RNA"

broad_levels <- c("ASC", "T", "B", "NK", "Myeloid", "ILC", "Plasma", "Endothelial", "Fibroblast", "Smooth muscle")
fine_levels <- c("Classic_monocyte", "Nonclassic_monocyte", "Resident_macrophage", "LAM", "DC", "Neutrophil", "Mast")
fine_axis_levels <- rev(fine_levels)
global_returned_levels <- c("ASC", "T", "B", "NK", fine_levels, "ILC", "Plasma", "Endothelial", "Fibroblast", "Smooth muscle")
broad_colors <- c(
  ASC = "#BB837B", T = "#899BB1", B = "#95A897", NK = "#CB9E97", Myeloid = "#687C95",
  ILC = "#758A79", Plasma = "#DBB8B2", Endothelial = "#BBC4CC",
  Fibroblast = "#A88C72", `Smooth muscle` = "#8F7F99"
)
fine_colors <- c(
  Classic_monocyte = "#BB837B", Nonclassic_monocyte = "#899BB1",
  Resident_macrophage = "#95A897", LAM = "#CB9E97", DC = "#687C95",
  Neutrophil = "#758A79", Mast = "#DBB8B2"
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

# Panel A. Obesity adipose UMAP

p_a <- make_dimplot_triptych(obj, "umap", "figure3_broad_label", broad_colors, "condition",
                             c("HFD", "Chow"), c("HFD", "Chow"), point_size = 0.06)

# Panel B. Major cell-type markers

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

# Panel C. Major cell-type composition

global_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition", "figure3_broad_label", broad_levels,
                                             "Chow", "HFD", denominator_all = FALSE) %>%
  mutate(annotation = factor(annotation, levels = broad_levels))
p_c <- plot_propeller_effect(global_propeller, "annotation", "percent_point_delta", broad_levels,
                             "HFD - Chow (% points)", "HFD", effect_cols)

# Panel D. Major cell-type Milo neighborhoods

broad_milo <- readr::read_tsv(
  figure_input(3, "milo_broad.tsv"),
  show_col_types = FALSE
) %>%
  mutate(annotation = factor(figure3_broad_label, levels = broad_levels), logFC = as.numeric(logFC)) %>%
  filter(!is.na(annotation), is.finite(logFC))
p_d <- plot_milo_nhood(broad_milo, "annotation", broad_levels, "log Fold change", "HFD", effect_cols)

# Panel E. Myeloid UMAP

p_e <- make_dimplot_triptych(myeloid, "umap.myeloid", "myeloid_annotation_v1", fine_colors, "condition",
                             c("HFD", "Chow"), c("HFD", "Chow"), point_size = 0.26)

# Panel F. Myeloid cell-type markers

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

# Panel G. Myeloid composition relative to all cells

global_focus_propeller <- calc_pooled_effect_sizes(obj@meta.data, "condition", "figure3_global_returned_label",
                                                   fine_levels, "Chow", "HFD", denominator_all = TRUE) %>%
  mutate(annotation = factor(annotation, levels = fine_levels))
p_g <- plot_propeller_effect(global_focus_propeller, "annotation", "percent_point_delta", fine_axis_levels,
                             "HFD - Chow (% points)", "HFD", effect_cols) +
  labs(title = "Propeller / composition")

# Panel H. Myeloid Milo neighborhoods

fine_milo <- readr::read_tsv(
  figure_input(3, "milo_myeloid.tsv"),
  show_col_types = FALSE
) %>%
  filter(dataset == "GSE183288") %>%
  mutate(annotation = factor(cell_type, levels = fine_levels), logFC = as.numeric(logFC)) %>%
  filter(!is.na(annotation), is.finite(logFC))
p_h <- plot_milo_nhood(fine_milo, "annotation", fine_axis_levels, "log Fold change", "HFD", effect_cols)

figure3_panels <- list(A = p_a, B = p_b, C = p_c, D = p_d, E = p_e, F = p_f, G = p_g, H = p_h)
if (sys.nframe() == 0) export_panels(figure3_panels, 3)
