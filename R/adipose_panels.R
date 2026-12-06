morandi_red <- "#BB837B"
morandi_blue <- "#899BB1"
morandi_purple <- "#8F7F99"
morandi_neutral <- "#B9AAA3"
morandi_mid <- "#EDE0DA"
ink <- "#38393B"
muted <- "#69686B"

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
    dplyr::rename(annotation = annotation_for_effect) %>%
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
      position = position_jitter(width = 0, height = 0.11, seed = 1),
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
