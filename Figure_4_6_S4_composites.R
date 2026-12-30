rm(list = ls())

get_project_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }
  getwd()
}
source(file.path(get_project_dir(), "_globalStuff.R"))

# 1. Assemble retained plot objects without recalculating statistics.
settings <- publication_composite
panels <- data.frame(figure = c("Figure_4", "Figure_6", "Figure_S4"),
                     profile = c("Pool_SS", "Ind_SS", "Ind_FW"))
dir.create("output_data/publication_composites", recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(panels))) {
  message(sprintf("[%d/%d] Assembling %s", i, nrow(panels), panels$figure[i]))
  abundance_path <- file.path("output_data/Figure_4A_4B_6A_6B_abundance",
                              paste0("Phylum_", panels$profile[i], ".rds"))
  ordination_path <- file.path("output_data/Figure_4C_6C_ordination",
                               paste0(panels$profile[i], ".rds"))
  if (!all(file.exists(c(abundance_path, ordination_path)))) {
    stop("Run the abundance and ordination scripts first; missing panel RDS for ", panels$figure[i])
  }
  body <- gridExtra::arrangeGrob(readRDS(abundance_path), readRDS(ordination_path),
                               nrow = 1, widths = settings$widths)
  # Panel letters occupy the left margin of each published panel.
  labels <- grid::textGrob(c("A", "B", "C"), x = c(0.012, 0.35, 0.65), y = 0.5,
                          name = paste0("publication_headers_", panels$figure[i]),
                          just = c("left", "centre"),
                          gp = grid::gpar(fontsize = settings$label_size, fontface = "bold"))
  composite <- gridExtra::arrangeGrob(body, labels, layout_matrix = matrix(c(2, 1), ncol = 1),
                                     heights = grid::unit(c(0.5, settings$height - 0.5), "in"))
  output <- file.path("output_plot", paste0(panels$figure[i], "_publication_composite"))
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(paste0(output, ".", ext), plot = composite,
                   width = settings$width, height = settings$height,
                   units = settings$units, dpi = 300, bg = "white", limitsize = FALSE)
  }
  saveRDS(composite, file.path("output_data/publication_composites",
                              paste0(panels$figure[i], ".rds")))
}
message("=== ALL THREE PUBLICATION COMPOSITES COMPLETE ===")
