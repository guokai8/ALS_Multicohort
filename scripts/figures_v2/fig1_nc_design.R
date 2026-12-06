#!/usr/bin/env Rscript
# NC Fig. 1 | Study logic and cohorts.
# a: four-step logic (probe -> tissue vs nucleus -> where -> which cells), with the evidence used at each step.
# b: cohort table reused from the v2 Fig. 1 panel c (counts computed from the analysis sample tables).

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNC1_design")
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
f1 <- P("Figure1_study_design")

steps <- data.frame(
  x = c(1, 2.35, 3.7, 5.05),
  head = c("1  Probe", "2  Tissue vs nucleus", "3  Where", "4  Which cells"),
  body = c("Fixed 15-gene ALS-up\nsignature from motor-cortex\nastrocyte-annotated nuclei\n(11 ALS / 7 ctrl)",
           "Reproducible in held-out\nbulk cortex and cord;\nnuclear estimates depend\non cohort design",
           "Larger ALS increase in\nmotor than sensory grey\nmatter, lumbar and\ncervical cord",
           "Myeloid activation, vascular\nand astrocytic genes, and\nCD68, HLA-DR, vimentin\nfollow the same gradient"),
  data = c("GSE330130", "NYGC bulk (175 / 279\nsamples); 5 snRNA contrasts", "GSE330224 Visium;\nGSE288365 CytAssist", "Lineage nuclei; independent\nsignatures; antibody panel"),
  fig = c("", "Figs. 2, 5", "Fig. 3", "Figs. 3c, 4"))
write_source(steps, out, "panel_a_logic")
arrows <- data.frame(x = steps$x[-4] + 0.56, xend = steps$x[-1] - 0.56)
pa <- ggplot(steps) +
  geom_tile(aes(x = x, y = 2.15), width = 1.1, height = 1.55, fill = c("#EFE3DF", "#EAD7A8", "#F4F4F4", "#F4F4F4"),
            colour = PAL$ink, linewidth = 0.25) +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = 2.15, yend = 2.15), linewidth = 0.4, colour = PAL$neutral,
               arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  geom_text(aes(x = x, y = 2.78, label = head), fontface = "bold", size = 2.2, family = "Arial") +
  geom_text(aes(x = x, y = 2.05, label = body), size = 1.9, family = "Arial", lineheight = 0.95) +
  geom_text(aes(x = x, y = 1.05, label = data), size = 1.75, family = "Arial", colour = "grey30", lineheight = 0.95) +
  geom_text(aes(x = x, y = 0.6, label = fig), size = 1.75, family = "Arial", fontface = "italic") +
  coord_cartesian(xlim = c(0.4, 5.65), ylim = c(0.45, 3.0), clip = "off") +
  labs(tag = "a") +
  theme_void(base_family = "Arial") +
  theme(plot.tag = element_text(size = 8, face = "bold"))

pb <- f1$pc + labs(tag = "b")
fig <- pa / pb + plot_layout(heights = c(0.8, 1))
save_pub_r(fig, out, "FigureNC1_design", width_mm = 183, height_mm = 125)
cat("NC Fig. 1 written to", out, "\n")
