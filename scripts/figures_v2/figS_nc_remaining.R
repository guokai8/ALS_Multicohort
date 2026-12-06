#!/usr/bin/env Rscript
# NC Figs. S2, S4, S5, S6, S7, S8 and S10, composed from the v2 panel objects in NC style
# (183 mm wide, panel tags a, b, ...). Panels whose consensus arms show the 158-gene signature
# (superseded by W76) are relabelled; S10 (evidence map) is rebuilt with current results.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
untag <- function(p) p + labs(tag = NULL)
tagged <- function(plots) {
  for (i in seq_along(plots)) plots[[i]] <- untag(plots[[i]]) + labs(tag = letters[i])
  plots
}
relabel_consensus <- function(p, col = "set") {
  d <- p$data
  lv <- levels(d[[col]])
  new <- sub("^Consensus up genes$", "158-gene up\n(superseded)", sub("^Consensus up$", "158-gene up\n(superseded)",
             sub("^Consensus down$", "158-gene down\n(superseded)", lv)))
  d[[col]] <- factor(new[match(as.character(d[[col]]), lv)], levels = new)
  p$data <- d
  for (i in seq_along(p$layers)) {
    ld <- p$layers[[i]]$data
    if (is.data.frame(ld) && col %in% names(ld)) {
      ld[[col]] <- factor(new[match(as.character(ld[[col]]), lv)], levels = new)
      p$layers[[i]]$data <- ld
    }
  }
  p
}
compose_nc <- function(name, fig, height) {
  out <- new_figure_dir(name)
  save_pub_r(fig, out, sub("^FigNC", "FigureNC", name), width_mm = 183, height_mm = height)
  cat(name, "written\n")
}

f2 <- P("Figure2_contamination_cell_source"); s2 <- P("FigureS2_cell_source"); s4 <- P("FigureS4_spatial")
s5 <- P("FigureS5_motor_selectivity"); s6 <- P("FigureS6_dose_response"); s10 <- P("FigureS10_mouse_cell_source")

x <- tagged(list(f2$pa, f2$pb))
compose_nc("FigNCS2_contamination", (x[[1]] | x[[2]]), 78)

s4a <- relabel_consensus(s4$pa) + scale_colour_manual(values = c(`ALS-up module` = PAL$up, `158-gene up\n(superseded)` = PAL$neutral,
                                                                    `158-gene down\n(superseded)` = PAL$neutral), guide = "none")
x <- tagged(list(s4a, s4$pb, s4$pc, s4$pd))
compose_nc("FigNCS4_spatial_lumbar_cortex", (x[[1]] | x[[2]]) / (x[[3]] | x[[4]]) + plot_layout(heights = c(1.15, 1)), 200)

x <- tagged(list(relabel_consensus(s5$pa), s5$pb))
compose_nc("FigNCS5_territory_genes", (x[[1]] | x[[2]]) + plot_layout(widths = c(2, 1)), 110)

x <- tagged(list(relabel_consensus(s6$pa)))
compose_nc("FigNCS6_dose_response", x[[1]], 100)

x <- tagged(list(s10$pa, s10$pb, s10$pc, s10$pd))
compose_nc("FigNCS7_mouse_cell_source", x[[1]] / ((x[[2]] | x[[3]] | x[[4]]) + plot_layout(widths = c(1, 1, 1.1))) +
             plot_layout(heights = c(1, 1.05)), 145)

x <- tagged(list(s2$pa, s2$pb, s2$pc))
compose_nc("FigNCS8_cell_source", (x[[1]] | (x[[2]] / x[[3]] + plot_layout(heights = c(1, 1.15)))) + plot_layout(widths = c(0.9, 1.1)), 150)
