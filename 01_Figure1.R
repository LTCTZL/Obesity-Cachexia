suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

set.seed(20260831)
project_root <- Sys.getenv("OBESITY_CACHEXIA_DATA", "data")
analysis_dir <- file.path(project_root, "mouse", "RROH", "analysis_RRHO2_enrichment")
must_exist <- function(path) {
  if (!file.exists(path)) stop("Required input not found: ", path)
  invisible(path)
}
blend_hex <- function(x, target = "#FAF7F2", amount = 0.72) {
  rgb <- grDevices::col2rgb(x) / 255
  target_rgb <- grDevices::col2rgb(rep(target, length(x))) / 255
  blended <- rgb * (1 - amount) + target_rgb * amount
  grDevices::rgb(blended[1, ], blended[2, ], blended[3, ])
}

morandi_red <- "#BB837B"
morandi_red_dark <- "#9F6B65"
morandi_red_light <- "#DBB8B2"
morandi_warm <- "#CB9E97"
morandi_blue <- "#899BB1"
morandi_blue_dark <- "#687C95"
morandi_blue_light <- "#BBC4CC"
morandi_teal <- "#95A897"
morandi_teal_dark <- "#758A79"
morandi_mid <- "#EDE0DA"
ink <- "#38393B"
muted <- "#69686B"
line_col <- "#9D9897"
soft_line <- "#D8CCC6"
wrap_text <- function(x, width = 34) {
  vapply(as.character(x), function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

collection_display <- function(x) {
  fifelse(grepl("Hallmark", x, ignore.case = TRUE), "Hallmark", "Reactome")
}

clean_term <- function(pathway, pathway_name = NA_character_, collection = "") {
  x <- fifelse(
    collection_display(collection) == "Reactome" & !is.na(pathway_name) & nzchar(pathway_name),
    pathway_name,
    pathway
  )
  x <- gsub("^HALLMARK_", "", x)
  x <- gsub("^R-MMU-[0-9]+__", "", x)
  gsub("_", " ", x)
}

safe_log_fdr <- function(padj) {
  -log10(pmax(padj, 1e-300))
}

contrast_info <- data.table(
  contrast = c(
    "GSE183239_vWAT_HFD_sedentary_vs_Chow_sedentary",
    "GSE183239_scWAT_HFD_sedentary_vs_Chow_sedentary",
    "GSE234889_SAT_HFD_vs_ND",
    "GSE290937_eWAT_Cax_vs_NonCax",
    "GSE290937_iWAT_Cax_vs_NonCax",
    "GSE303176_gWAT_6wk_KRAS_vs_WT"
  ),
  plot_label = c(
    "Obesity vWAT",
    "Obesity scWAT",
    "Obesity SAT validation",
    "Cachexia eWAT",
    "Cachexia iWAT",
    "KRAS gWAT validation"
  ),
  disease = c("Obesity", "Obesity", "Obesity validation", "Cachexia", "Cachexia", "Cachexia validation"),
  figure_group = c("main", "main", "validation", "main", "main", "validation"),
  order_id = 1:6
)

main_contrasts <- contrast_info[figure_group == "main", contrast]

rrho_info <- data.table(
  comparison = c(
    "main_subcutaneous_GSE183239_scWAT_vs_GSE290937_iWAT",
    "main_visceral_GSE183239_vWAT_vs_GSE290937_eWAT",
    "validation_obesity_GSE234889_SAT_vs_GSE290937_iWAT",
    "validation_cachexia_GSE183239_vWAT_vs_GSE303176_gWAT_6wk"
  ),
  comparison_label = c(
    "Subcutaneous scWAT vs iWAT",
    "Visceral vWAT vs eWAT",
    "Validation SAT vs iWAT",
    "Validation vWAT vs gWAT"
  ),
  figure_group = c("main", "main", "validation", "validation"),
  order_id = 1:4
)

##A##

draw_panel_A <- function() {
  cols <- list(
    ink = ink,
    muted = muted,
    line = line_col,
    soft_line = soft_line,
    obesity = morandi_red,
    cachexia = morandi_blue,
    teal = morandi_teal,
    green = morandi_teal_dark,
    warm_fill = blend_hex(morandi_red, amount = 0.72),
    blue_fill = blend_hex(morandi_blue, amount = 0.72),
    teal_fill = blend_hex(morandi_teal, amount = 0.72),
    green_fill = blend_hex(morandi_teal_dark, amount = 0.72),
    grey_fill = "#F5F2EF",
    analysis_fill = "#FFFFFF"
  )

  txt <- function(label, x, y, size = 7, col = cols$ink, font = 1,
                  just = "centre", lineheight = 0.92) {
    grid.text(
      label, x = unit(x, "npc"), y = unit(y, "npc"),
      gp = gpar(
        fontsize = size,
        col = col,
        fontface = font,
        lineheight = lineheight,
        fontfamily = "Arial"
      ),
      just = just
    )
  }

  box <- function(x, y, w, h, label, fill = cols$analysis_fill,
                  border = cols$soft_line, stripe = NULL,
                  title_size = 7.0, label_col = cols$ink, font = 1) {
    grid.roundrect(
      x = unit(x, "npc"), y = unit(y, "npc"),
      width = unit(w, "npc"), height = unit(h, "npc"),
      r = unit(0.018, "npc"),
      gp = gpar(fill = fill, col = border, lwd = 0.65)
    )
    if (!is.null(stripe)) {
      grid.roundrect(
        x = unit(x - w / 2 + 0.010, "npc"), y = unit(y, "npc"),
        width = unit(0.014, "npc"), height = unit(h - 0.018, "npc"),
        r = unit(0.008, "npc"),
        gp = gpar(fill = stripe, col = stripe, lwd = 0)
      )
    }
    txt(label, x, y, size = title_size, col = label_col, font = font)
  }

  flow_line <- function(x0, y0, x1, y1, col = cols$line, lwd = 0.85) {
    grid.segments(
      x0 = unit(x0, "npc"), y0 = unit(y0, "npc"),
      x1 = unit(x1, "npc"), y1 = unit(y1, "npc"),
      arrow = arrow(length = unit(0.045, "in"), type = "closed"),
      gp = gpar(col = col, fill = col, lwd = lwd)
    )
  }

  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))

  box(
    0.135, 0.675, 0.205, 0.270,
    "Obesity cohort\nGSE183239\nvWAT + scWAT",
    fill = cols$warm_fill, border = blend_hex(morandi_red, amount = 0.38), stripe = cols$obesity,
    title_size = 7.1, font = 2
  )
  box(
    0.135, 0.325, 0.205, 0.270,
    "Cachexia cohort\nGSE290937\neWAT + iWAT",
    fill = cols$blue_fill, border = blend_hex(morandi_blue, amount = 0.38), stripe = cols$cachexia,
    title_size = 7.1, font = 2
  )

  box(
    0.345, 0.500, 0.180, 0.340,
    "Case-control\nranked signatures\nDESeq2 statistics",
    fill = cols$grey_fill, border = cols$soft_line,
    title_size = 6.9, font = 2
  )

  analysis_y <- c(0.770, 0.590, 0.410, 0.230)
  analysis_labels <- c(
    "DE burden\nFDR < 0.05 genes",
    "Pathway activity\nHallmark / Reactome GSEA",
    "Rank-rank overlap\nRRHO2 quadrants",
    "Network layer\nWGCNA modules"
  )
  analysis_fills <- c(
    blend_hex(morandi_warm, amount = 0.74),
    blend_hex(morandi_blue, amount = 0.74),
    blend_hex(morandi_red_light, amount = 0.74),
    blend_hex(morandi_teal, amount = 0.74)
  )
  analysis_borders <- c(
    blend_hex(morandi_warm, amount = 0.34),
    blend_hex(morandi_blue, amount = 0.34),
    blend_hex(morandi_red_light, amount = 0.34),
    blend_hex(morandi_teal, amount = 0.34)
  )

  for (i in seq_along(analysis_y)) {
    box(
      0.565, analysis_y[i], 0.200, 0.105,
      analysis_labels[i],
      fill = analysis_fills[i], border = analysis_borders[i],
      title_size = 6.35, font = 2
    )
  }

  box(
    0.815, 0.500, 0.245, 0.610,
    "Prioritized remodeling programs\nfor single-cell localization\nand communication analysis",
    fill = cols$green_fill, border = blend_hex(morandi_teal_dark, amount = 0.34), stripe = cols$green,
    title_size = 7.0, font = 2
  )

  flow_line(0.238, 0.675, 0.255, 0.555)
  flow_line(0.238, 0.325, 0.255, 0.445)

  for (y in analysis_y) {
    flow_line(0.435, 0.500, 0.465, y, col = cols$line, lwd = 0.75)
  }

  for (y in analysis_y) {
    flow_line(0.665, y, 0.692, y, col = cols$line, lwd = 0.75)
  }
}

panel_a <- draw_panel_A

##B##

plot_panel_B <- function(de_summary) {
  de_main <- copy(de_summary[contrast %in% main_contrasts])
  de_main[, plot_label := factor(plot_label, levels = contrast_info[contrast %in% main_contrasts, plot_label])]
  de_count <- melt(
    de_main,
    id.vars = c("plot_label", "disease", "order_id"),
    measure.vars = c("fdr05_up", "fdr05_down"),
    variable.name = "direction",
    value.name = "n"
  )
  de_count[direction == "fdr05_down", n := -n]
  de_count[, direction := factor(direction, levels = c("fdr05_up", "fdr05_down"), labels = c("Up", "Down"))]

  ggplot(de_count, aes(plot_label, n, fill = direction)) +
    geom_col(width = 0.72, color = "#4B4642", linewidth = 0.15) +
    geom_hline(yintercept = 0, color = "#4B4642", linewidth = 0.25) +
    scale_fill_manual(values = c(Up = morandi_red, Down = morandi_blue)) +
    scale_y_continuous(labels = function(x) format(abs(x), big.mark = ",")) +
    coord_flip() +
    theme_classic(base_size = 8.2, base_family = "Arial") +
    theme(
      legend.position = "top",
      axis.text.y = element_text(face = "bold", colour = ink),
      axis.text.x = element_text(colour = ink),
      axis.line = element_line(linewidth = 0.32, colour = "#5E5752"),
      axis.ticks = element_line(linewidth = 0.25, colour = "#5E5752"),
      legend.key.height = unit(0.12, "in"),
      legend.key.width = unit(0.18, "in"),
      plot.margin = margin(4, 5, 4, 4)
    ) +
    labs(x = NULL, y = "FDR<0.05 genes", fill = NULL)
}

de_summary_path <- file.path(analysis_dir, "results", "de", "DESeq2_contrast_summary.tsv")
de_summary <- merge(fread(de_summary_path), contrast_info, by = "contrast", all.x = TRUE)
panel_b <- plot_panel_B(de_summary)

##C##

make_rrho_heatmap <- function(comparison_id, plot_label, max_signal = 15) {
  hypermat_path <- file.path(analysis_dir, "results", "rrho2", paste0(comparison_id, "_RRHO2_hypermat.tsv.gz"))
  must_exist(hypermat_path)
  hyper_dt <- fread(hypermat_path, header = TRUE)
  hyper_dt <- hyper_dt[, lapply(.SD, as.numeric)]
  hypermat <- as.matrix(hyper_dt)
  heat_dt <- data.table(
    row_idx = rep(seq_len(nrow(hypermat)), times = ncol(hypermat)),
    col_idx = rep(seq_len(ncol(hypermat)), each = nrow(hypermat)),
    signal = as.vector(hypermat)
  )
  heat_dt[, signal_clip := pmin(signal, max_signal)]

  rrho_cols <- c("#F7F2EE", morandi_blue_light, morandi_blue, morandi_blue_dark, "#465971")

  ggplot(heat_dt, aes(col_idx, row_idx, fill = signal_clip)) +
    geom_tile(width = 1, height = 1, linewidth = 0) +
    coord_fixed(expand = FALSE) +
    scale_y_reverse(limits = c(nrow(hypermat) + 0.5, 0.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0.5, ncol(hypermat) + 0.5), expand = c(0, 0)) +
    scale_fill_gradientn(
      colors = rrho_cols,
      values = c(0, 2, 5, 10, max_signal) / max_signal,
      limits = c(0, max_signal),
      na.value = "#F1ECE8",
      name = expression(-log[10]("P"))
    ) +
    theme_void(base_size = 8.0, base_family = "Arial") +
    theme(
      legend.position = "right",
      legend.key.height = unit(0.28, "cm"),
      legend.key.width = unit(0.18, "cm"),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6.5),
      plot.title = element_text(face = "bold", size = 8.8, hjust = 0.5, colour = ink),
      plot.margin = margin(2, 2, 2, 2)
    ) +
    labs(title = plot_label)
}

plot_rrho_counts <- function(rrho_summary, comparison_ids) {
  x <- copy(rrho_summary[comparison %in% comparison_ids])
  x[, quadrant := toupper(quadrant)]
  x[, quadrant := factor(quadrant, levels = c("UU", "DD", "UD", "DU"))]
  x[, comparison_label := factor(comparison_label, levels = rrho_info[comparison %in% comparison_ids, comparison_label])]
  x[, type := fifelse(as.character(quadrant) %in% c("UU", "DD"), "Concordant", "Discordant")]

  ggplot(x, aes(quadrant, comparison_label, fill = type)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = format(n_overlap_genes, big.mark = ",")), size = 2.7, fontface = "bold", colour = ink) +
    scale_fill_manual(values = c(Concordant = morandi_teal, Discordant = morandi_warm)) +
    theme_classic(base_size = 7.6, base_family = "Arial") +
    theme(
      legend.position = "top",
      axis.text = element_text(face = "bold", colour = ink),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.key.height = unit(0.12, "in"),
      legend.key.width = unit(0.18, "in"),
      plot.margin = margin(2, 3, 2, 3)
    ) +
    labs(x = "Quadrant", y = NULL, fill = NULL)
}

plot_panel_D <- function(rrho_summary) {
  sub_id <- "main_subcutaneous_GSE183239_scWAT_vs_GSE290937_iWAT"
  vis_id <- "main_visceral_GSE183239_vWAT_vs_GSE290937_eWAT"
  main_rrho_ids <- rrho_info[figure_group == "main", comparison]

  p_heatmaps <- make_rrho_heatmap(vis_id, "Visceral vWAT vs eWAT") |
    make_rrho_heatmap(sub_id, "Subcutaneous scWAT vs iWAT")
  p_counts <- plot_rrho_counts(rrho_summary, main_rrho_ids)

  (p_heatmaps / p_counts) +
    plot_layout(heights = c(1.05, 0.8))
}

rrho_summary_path <- file.path(analysis_dir, "results", "rrho2", "RRHO2_quadrant_summary.tsv")
rrho_summary <- merge(fread(rrho_summary_path), rrho_info, by = "comparison", all.x = TRUE)
panel_c <- plot_panel_D(rrho_summary)

##D##

plot_panel_E <- function(overlap) {
  display_levels <- c("level1_adipose_core6", "level2_immune")
  display_comparisons <- data.table(
    comparison_label = c("Main visceral", "Main subcutaneous"),
    depot_label = c("Visceral", "Subcutaneous")
  )
  quadrant_order <- c("UU", "DD", "UD", "DU")
  cell_order <- c(
    "neutrophil", "LAM", "resident_macrophage", "monocyte", "DC",
    "NK_cell", "T_cell", "B_cell", "immune",
    "mural_cell", "endothelial", "fibroblast", "progenitor", "adipocyte"
  )
  cell_labels <- c(
    neutrophil = "Neutrophil",
    LAM = "LAM",
    resident_macrophage = "Resident\nmacrophage",
    monocyte = "Monocyte",
    DC = "DC",
    NK_cell = "NK cell",
    T_cell = "T cell",
    B_cell = "B cell",
    immune = "Immune",
    mural_cell = "Mural cell",
    endothelial = "Endothelial",
    fibroblast = "Fibroblast",
    progenitor = "Progenitor",
    adipocyte = "Adipocyte"
  )

  plot_dt <- merge(
    overlap[
      signature_level %in% display_levels &
        comparison_label %in% display_comparisons$comparison_label &
        quadrant_label %in% quadrant_order
    ],
    display_comparisons,
    by = "comparison_label",
    all.x = TRUE
  )
  plot_dt <- plot_dt[cell_type %in% cell_order]
  plot_dt[, quadrant_label := factor(quadrant_label, levels = quadrant_order)]
  plot_dt[, depot_label := factor(depot_label, levels = display_comparisons$depot_label)]
  plot_dt[, cell_type := factor(cell_type, levels = rev(cell_order))]
  plot_dt[, cell_class := fifelse(
    as.character(cell_type) == "adipocyte",
    "Adipocyte",
    fifelse(
      as.character(cell_type) %in% c("progenitor", "fibroblast", "endothelial", "mural_cell"),
      "Stromal / vascular",
      "Immune / myeloid"
    )
  )]
  plot_dt[, neg_log10_fdr := -log10(pmax(padj_by_quadrant, 1e-300))]
  plot_dt[, neg_log10_fdr_capped := pmin(neg_log10_fdr, 12)]
  plot_dt[, shown_in_panel := padj_by_quadrant < 0.10]
  sig_dt <- plot_dt[shown_in_panel == TRUE & overlap_n > 0]

  class_cols <- c(
    "Immune / myeloid" = morandi_red,
    "Stromal / vascular" = morandi_teal,
    "Adipocyte" = morandi_blue
  )

  ggplot(plot_dt, aes(quadrant_label, cell_type)) +
    geom_tile(fill = "#F7F4F1", colour = "white", linewidth = 0.45) +
    geom_point(
      data = sig_dt,
      aes(size = neg_log10_fdr_capped, fill = cell_class),
      shape = 21,
      stroke = 0.25,
      colour = "#3F3A36",
      alpha = 0.95
    ) +
    facet_grid(. ~ depot_label, scales = "free_x", space = "free_x") +
    scale_y_discrete(labels = cell_labels) +
    scale_size_continuous(
      name = "-log10 FDR",
      range = c(2.0, 7.4),
      breaks = c(2, 5, 10),
      limits = c(1, 12)
    ) +
    scale_fill_manual(name = "Signature", values = class_cols) +
    guides(
      fill = guide_legend(override.aes = list(size = 3.5, shape = 21, colour = "#3F3A36")),
      size = guide_legend(override.aes = list(fill = "#8D8680", colour = "#3F3A36"))
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 6.6, base_family = "Arial") +
    theme(
      text = element_text(colour = ink),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      axis.text.x = element_text(size = 6.4, face = "bold", colour = ink, margin = margin(t = 2)),
      axis.text.y = element_text(size = 6.2, colour = ink, lineheight = 0.9),
      strip.background = element_rect(fill = "#EFEAE5", colour = NA),
      strip.text = element_text(size = 6.6, face = "bold", colour = ink),
      panel.spacing.x = unit(5.5, "pt"),
      panel.border = element_rect(colour = "#D8D0CA", fill = NA, linewidth = 0.35),
      legend.position = "right",
      legend.box = "vertical",
      legend.title = element_text(size = 6.0, face = "bold"),
      legend.text = element_text(size = 5.8),
      legend.key.height = unit(8, "pt"),
      legend.key.width = unit(8, "pt"),
      plot.margin = margin(7, 7, 6, 7),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

message("[load] Figure1 inputs")
celltype_path <- file.path(analysis_dir, "results", "cell_type_attribution", "RRHO2_quadrant_cell_type_marker_overlap.tsv")
overlap <- fread(celltype_path)
panel_d <- plot_panel_E(overlap)

##E##

plot_panel_C <- function(bulk) {
  focus_terms <- c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_COMPLEMENT",
    "HALLMARK_HYPOXIA",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_ADIPOGENESIS",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "R-MMU-556833__Metabolism of lipids",
    "R-MMU-611105__Respiratory electron transport"
  )
  term_labels <- c(
    HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNFA/NFKB",
    HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL6/JAK/STAT3",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflammation",
    HALLMARK_COMPLEMENT = "Complement",
    HALLMARK_HYPOXIA = "Hypoxia",
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT/ECM",
    HALLMARK_ADIPOGENESIS = "Adipogenesis",
    HALLMARK_FATTY_ACID_METABOLISM = "Fatty acid metabolism",
    `R-MMU-556833__Metabolism of lipids` = "Reactome lipid metabolism",
    `R-MMU-611105__Respiratory electron transport` = "Reactome respiratory ET"
  )

  heat_dt <- copy(bulk[contrast %in% main_contrasts])
  heat_dt[, display_pathway := pathway]
  heat_dt <- heat_dt[display_pathway %chin% focus_terms]
  missing_terms <- setdiff(focus_terms, heat_dt$display_pathway)
  if (length(missing_terms)) {
    stop("Missing focus GSEA terms for main heatmap: ", paste(missing_terms, collapse = ", "))
  }
  heat_dt[, term_label := unname(term_labels[display_pathway])]
  heat_dt[, term_label := factor(term_label, levels = rev(unname(term_labels[focus_terms])))]
  heat_dt[, plot_label := factor(plot_label, levels = contrast_info[contrast %in% main_contrasts, plot_label])]
  heat_dt[, sig_label := fifelse(!is.na(padj) & padj < 0.05, "*", fifelse(!is.na(padj) & padj < 0.10, ".", ""))]
  heat_dt[, NES_clip := pmax(pmin(NES, 3), -3)]

  ggplot(heat_dt, aes(plot_label, term_label, fill = NES_clip)) +
    geom_tile(color = "#E2DDD8", linewidth = 0.25) +
    geom_text(aes(label = sig_label), size = 4.1, fontface = "bold", colour = ink) +
    scale_fill_gradient2(
      low = morandi_blue,
      mid = morandi_mid,
      high = morandi_red,
      midpoint = 0,
      limits = c(-3, 3),
      name = "NES"
    ) +
    theme_classic(base_size = 8.6, base_family = "Arial") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", colour = ink),
      axis.text.y = element_text(face = "bold", colour = ink),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      legend.key.height = unit(0.22, "in"),
      legend.key.width = unit(0.10, "in"),
      plot.margin = margin(3, 3, 3, 4)
    ) +
    labs(x = NULL, y = NULL)
}

bulk_path <- file.path(analysis_dir, "results", "bulk_hallmark_reactome_gsea", "bulk_Hallmark_Reactome_fgsea_all.tsv.gz")
bulk <- fread(bulk_path)
if (!"pathway_name" %in% names(bulk)) bulk[, pathway_name := NA_character_]
bulk[, collection := collection_display(collection)]
bulk[, term := clean_term(pathway, pathway_name, collection)]
bulk <- merge(
  bulk[, setdiff(names(bulk), c("plot_label", "disease", "figure_group", "order_id")), with = FALSE],
  contrast_info,
  by = "contrast",
  all.x = TRUE
)
bulk[is.na(plot_label), plot_label := contrast]
bulk[is.na(order_id), order_id := 999L]

panel_e <- plot_panel_C(bulk)
