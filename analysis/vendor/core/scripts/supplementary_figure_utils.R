suppressPackageStartupMessages({
  library(data.table)
  library(digest)
  library(ggplot2)
  library(patchwork)
  library(ragg)
  library(svglite)
})

FONT_FLOOR_PT <- 7
TEXT_SIZE_MM <- FONT_FLOOR_PT / ggplot2::.pt

supplementary_palette <- c(
  fpc_svy_z1 = "#245D8A",
  fpc_svy_z2 = "#2A8C82",
  fpc_svy_z3 = "#8B5A9B",
  fpc_svy_z4 = "#C76D3A",
  Male = "#2B6CB0",
  Female = "#B44E6A",
  weekday = "#2A6F97",
  weekend = "#D17A22",
  delta = "#5B5B5B"
)

supp_theme <- function() {
  theme_classic(base_size = 7, base_family = "sans") +
    theme(
      axis.title = element_text(size = 7, colour = "#202020"),
      axis.text = element_text(size = 7, colour = "#202020"),
      strip.background = element_blank(),
      strip.text = element_text(size = 7, face = "bold", colour = "#202020"),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 7),
      legend.key.height = grid::unit(4, "mm"),
      plot.title = element_text(size = 9, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 7, colour = "#3F3F3F", lineheight = 1.08),
      plot.caption = element_text(size = 7, colour = "#3F3F3F", hjust = 0, lineheight = 1.08),
      plot.tag = element_text(size = 9, face = "bold"),
      panel.spacing = grid::unit(4, "mm"),
      plot.margin = margin(4, 5, 4, 5, "mm")
    )
}

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  invisible(TRUE)
}

assert_interval <- function(d, estimate = "estimate", lower = "lower_95", upper = "upper_95", label = "interval") {
  required <- c(estimate, lower, upper)
  assert_true(all(required %in% names(d)), paste(label, "columns missing"))
  values <- unlist(d[, ..required], use.names = FALSE)
  assert_true(all(is.finite(values)), paste(label, "contains non-finite values"))
  assert_true(all(d[[lower]] <= d[[estimate]] & d[[estimate]] <= d[[upper]]), paste(label, "is unordered"))
  invisible(TRUE)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)

write_source_csv <- function(d, source_dir, filename) {
  path <- file.path(source_dir, filename)
  fwrite(as.data.table(d), path)
  assert_true(file.exists(path) && file.info(path)$size > 0, paste("Source export failed:", filename))
  path
}

save_supp_figure <- function(plot, figure_dir, stem, width_mm = 183, height_mm) {
  files <- c(
    pdf = file.path(figure_dir, paste0(stem, ".pdf")),
    svg = file.path(figure_dir, paste0(stem, ".svg")),
    tiff = file.path(figure_dir, paste0(stem, ".tiff")),
    png = file.path(figure_dir, paste0(stem, ".png"))
  )
  assert_true(!any(file.exists(files)), paste("Refusing to overwrite an existing v3 figure:", stem))
  ggsave(files[["pdf"]], plot, width = width_mm, height = height_mm, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(files[["svg"]], plot, width = width_mm, height = height_mm, units = "mm", device = svglite::svglite, bg = "white")
  ggsave(files[["tiff"]], plot, width = width_mm, height = height_mm, units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(files[["png"]], plot, width = width_mm, height = height_mm, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
  assert_true(all(file.exists(files)) && all(file.info(files)$size > 0), paste("Figure export failed:", stem))
  data.table(
    figure = sub("^Figure_", "", stem),
    stem = stem,
    format = names(files),
    path = normalizePath(files, winslash = "/"),
    bytes = as.numeric(file.info(files)$size),
    sha256 = vapply(files, sha256_file, character(1)),
    width_mm = width_mm,
    height_mm = height_mm
  )
}
