#!/usr/bin/env Rscript
# NC Fig. S3 | Consensus signature and context of the bulk hold-out association.
# a: NYGC tests of the 34-gene consensus (W76 primary_BA4) and the superseded 158-gene version.
# b: ALS-up module by DANCer subtype group (W80). c: by onset site (W82).
# d: disease-duration association (Fig5 v2 pc1).

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNCS3_holdout_context")
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
f5 <- P("Figure5_NYGC_bulk_holdout")
nlp <- function(p) -log10(p)
reg_lab <- c(motor_cortex = "Motor cortex", spinal_cord = "Spinal cord")

# ---- a ----
w <- read.delim(file.path(RES, "W76_pineda_dependence", "w76_w59_tests.tsv"))
w <- w[w$handling %in% c("primary_BA4", "w58_original"), ]
w$signature <- factor(ifelse(w$handling == "primary_BA4", "34 genes (Pineda once)", "158 genes (superseded)"),
                      levels = c("34 genes (Pineda once)", "158 genes (superseded)"))
w$design <- factor(c(`1_primary_W55_design` = "Primary", `2_secondary_myeloid_vascular` = "+ myeloid, vascular",
                     `3_sensitivity_signature_cohort_overlap_excluded` = "Overlap excluded")[w$analysis],
                   levels = c("Primary", "+ myeloid, vascular", "Overlap excluded"))
w$arm <- ifelse(startsWith(w$module, "up"), "Up", "Down")
w$region <- reg_lab[w$region]
w$y <- nlp(w$fry_p) * ifelse(w$direction_met, 1, -1)
write_source(w[, c("signature", "design", "region", "arm", "n_module_genes_tested", "fry_direction", "fry_p", "fry_BH")], out, "panel_a_consensus_tests")
pa <- ggplot(w, aes(x = design, y = y, fill = signature)) +
  geom_hline(yintercept = nlp(0.05), linetype = 2, linewidth = 0.3, colour = PAL$neutral) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_grid(arm ~ region) +
  scale_fill_manual(values = c(`34 genes (Pineda once)` = PAL$als, `158 genes (superseded)` = PAL$neutral), name = NULL) +
  labs(x = NULL, y = expression(-log[10]~italic(P)~"(signed by expected direction)"), title = "Consensus signature, NYGC hold-out", tag = "a") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), axis.text.x = element_text(angle = 25, hjust = 1))

# ---- b, c: contrasts ----
contr_plot <- function(d, title, tag) {
  ggplot(d, aes(x = nlp(fry_p), y = contrast, shape = region)) +
    geom_vline(xintercept = nlp(0.05), linetype = 2, linewidth = 0.3, colour = PAL$neutral) +
    geom_point(size = 1.7, colour = PAL$ink) +
    scale_shape_manual(values = c(`Motor cortex` = 16, `Spinal cord` = 17), name = NULL) +
    scale_x_continuous(limits = c(0, 8.6)) +
    labs(x = expression(-log[10]~italic(P)~"(fry, ALS-up)"), y = NULL, title = title, tag = tag) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
}
s <- read.delim(file.path(RES, "W80_nygc_subtype_conditioning", "w80_subtype_contrasts.tsv"))
s <- s[s$module == "up" & s$grouping %in% c("labelled_reference", "glia_split"), ]
s$contrast <- factor(c(`ALS - Control` = "All labelled ALS", `ALS_Glia - Control` = "ALS-Glia",
                       `ALS_nonGlia - Control` = "Other subtypes")[s$contrast], levels = rev(c("All labelled ALS", "ALS-Glia", "Other subtypes")))
s$region <- reg_lab[s$region]
write_source(s, out, "panel_b_subtype")
pb <- contr_plot(s, "Molecular subtype (vs control)", "b")
o <- read.delim(file.path(RES, "W82_onset_site", "w82_onset_contrasts.tsv"))
o <- o[o$module == "up" & o$level == "all", ]
o$contrast <- factor(c(limb_vs_control = "Limb onset", bulbar_vs_control = "Bulbar onset", limb_vs_bulbar = "Limb vs bulbar")[o$contrast],
                     levels = rev(c("Limb onset", "Bulbar onset", "Limb vs bulbar")))
o$region <- reg_lab[o$region]
write_source(o, out, "panel_c_onset")
pc <- contr_plot(o, "Site of onset", "c")

fig <- wrap_elements(full = pa) / wrap_elements(full = (pb | pc | (f5$pc1 + labs(tag = "d")))) + plot_layout(heights = c(1.15, 1))
save_pub_r(fig, out, "FigureNCS3_holdout_context", width_mm = 183, height_mm = 165)
cat("NC Fig. S3 written to", out, "\n")
