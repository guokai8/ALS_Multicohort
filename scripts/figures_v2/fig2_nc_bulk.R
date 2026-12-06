#!/usr/bin/env Rscript
# NC Fig. 2 | The signature is reproducible in held-out bulk tissue across subtypes and onset sites.
# a: frozen-module fry tests in the NYGC hold-out (v2 Fig. 5 panel a).
# b: ALS-up gene-level effects (v2 Fig. S3).
# c: ALS-up module by DANCer subtype (W80) and onset site (W82), each group vs control.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNC2_bulk")
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
f5 <- P("Figure5_NYGC_bulk_holdout"); s3 <- P("FigureS3_holdout_genes")

w80 <- read.delim(file.path(RES, "W80_nygc_subtype_conditioning", "w80_subtype_contrasts.tsv"))
w80 <- w80[w80$module == "up" & w80$grouping %in% c("labelled_reference", "glia_split"), ]
w80$group <- c(`ALS - Control` = "All labelled ALS", `ALS_Glia - Control` = "ALS-Glia", `ALS_nonGlia - Control` = "Other subtypes")[w80$contrast]
w80$panel <- "Molecular subtype"
w82 <- read.delim(file.path(RES, "W82_onset_site", "w82_onset_contrasts.tsv"))
w82 <- w82[w82$module == "up" & w82$level == "all" & w82$contrast != "limb_vs_bulbar", ]
w82$group <- c(limb_vs_control = "Limb onset", bulbar_vs_control = "Bulbar onset")[w82$contrast]
w82$panel <- "Onset site"
cols <- c("region", "panel", "group", "fry_p", "fry_direction")
d <- rbind(w80[, cols], w82[, cols])
d$region <- factor(c(motor_cortex = "Motor cortex", spinal_cord = "Spinal cord")[d$region], levels = c("Motor cortex", "Spinal cord"))
d$group <- factor(d$group, levels = rev(c("All labelled ALS", "ALS-Glia", "Other subtypes", "Limb onset", "Bulbar onset")))
d$signed <- ifelse(d$fry_direction == "Up", 1, -1) * neglog10(d$fry_p)
write_source(d, out, "panel_c_subtype_onset")
pc <- ggplot(d, aes(x = signed, y = group, colour = region)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_vline(xintercept = neglog10(0.05), linewidth = 0.25, colour = PAL$light, linetype = "dashed") +
  geom_point(size = 1.7, position = position_dodge(width = 0.5)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(`Motor cortex` = PAL$accent, `Spinal cord` = PAL$als), name = NULL) +
  labs(x = expression(paste("Signed ", -log[10], " fry ", italic(P), ", ALS-up vs control")), y = NULL,
       title = "Subtype and onset site", tag = "c") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), strip.text.y = element_text(angle = 0, hjust = 0))

fig <- ((f5$pa + labs(tag = "a") + theme(legend.position = "bottom", legend.direction = "vertical")) |
        (s3$pa + labs(tag = "b") + theme(legend.position = "bottom", legend.direction = "vertical")) | pc) +
  plot_layout(widths = c(1.05, 1.25, 0.95)) & theme(legend.text = element_text(size = 5.2), legend.key.size = unit(2.2, "mm"))
save_pub_r(fig, out, "FigureNC2_bulk", width_mm = 183, height_mm = 120)
cat("NC Fig. 2 written to", out, "\n")
