figure_dir <- function(figure) {
  file.path(Sys.getenv("OBESITY_CACHEXIA_DATA", "data"), paste0("figure", figure))
}

require_input <- function(path) {
  missing <- path[!file.exists(path)]
  if (length(missing)) {
    stop("Required input not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  path
}

figure_input <- function(figure, filename) {
  require_input(file.path(figure_dir(figure), filename))
}

draw_panel <- function(plot) {
  if (is.function(plot)) {
    plot()
  } else if (inherits(plot, c("Heatmap", "HeatmapList"))) {
    ComplexHeatmap::draw(plot)
  } else if (inherits(plot, "pheatmap")) {
    grid::grid.draw(plot$gtable)
  } else if (grid::is.grob(plot)) {
    grid::grid.draw(plot)
  } else {
    print(plot)
  }
  invisible(NULL)
}

export_panels <- function(panels, figure) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1) stop("Supply at most one output directory.", call. = FALSE)
  output <- if (length(args)) args[[1]] else "figures"
  output <- file.path(output, paste0("figure", figure))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  save_panel <- function(plot, label) {
    if (is.list(plot) && !inherits(plot, c("ggplot", "patchwork", "pheatmap")) &&
        !grid::is.grob(plot)) {
      for (part in names(plot)) save_panel(plot[[part]], paste(label, part, sep = "_"))
      return(invisible(NULL))
    }
    path <- file.path(output, paste0("panel_", label, ".pdf"))
    large <- (figure == 6 && label == "D") || (figure == 7 && label == "I")
    grDevices::cairo_pdf(path, width = if (large) 10 else 8,
                        height = if (large) 8 else 5.5, family = "Arial")
    on.exit(grDevices::dev.off(), add = TRUE)
    draw_panel(plot)
  }
  for (label in names(panels)) save_panel(panels[[label]], label)
}
