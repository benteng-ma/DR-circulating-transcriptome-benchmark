theme_benchmark <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  ggplot2::theme_classic(base_size = 9.5, base_family = "sans") +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      plot.subtitle = ggplot2::element_text(size = 8.5, colour = "#4D4D4D"),
      plot.tag = ggplot2::element_text(face = "bold", size = 12),
      axis.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(fill = "#F2F2F2", colour = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold"),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

benchmark_palette <- function() {
  c(
    "HC" = "#999999",
    "DM_NO_DR" = "#0072B2",
    "DR" = "#D55E00",
    "DN" = "#009E73",
    "DPN" = "#CC79A7"
  )
}

save_publication_figure <- function(plot, stem, width, height, dpi = 300) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    paste0(stem, ".png"), plot = plot, width = width, height = height,
    units = "in", dpi = dpi, bg = "white"
  )
  ggplot2::ggsave(
    paste0(stem, ".pdf"), plot = plot, width = width, height = height,
    units = "in", device = grDevices::pdf, bg = "white", useDingbats = FALSE
  )
  invisible(c(paste0(stem, ".png"), paste0(stem, ".pdf")))
}
