#!/usr/bin/env Rscript
# NC Fig. S9 | Myeloid activation and the motor-territory gradient.
# a: W78 donor-level ALS-up interaction by myeloid adjustment, with bootstrap attenuation.
# b: W81 territory gradient of the myeloid scores themselves (grey matter).
# c: W84 activated-score and ALS-up gradients in white matter and motor cortex.
# d: W85 coupling slope of the ALS-up gradient on the activated gradient, grey vs white.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNCS9_myeloid_gradient")
coh_lab <- c(lumbar_GSE330224 = "Lumbar", cervical_GSE288365 = "Cervical")
coh_col <- c(Lumbar = PAL$als, Cervical = PAL$accent)
dodge <- position_dodge(width = 0.6)
ci_y <- function(p) p + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, position = dodge, orientation = "y") +
  geom_point(size = 1.5, position = dodge) + geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light)

# ---- a ----
t <- read.delim(file.path(RES, "W78_myeloid_adjustment_table", "w78_adjusted_interaction_table.tsv"))
mod_lab <- c(unadjusted = "Unadjusted", microglia = "+ all microglia (9)", homeostatic = "+ homeostatic (4)",
             activated = "+ activated (5)", homeostatic_plus_activated = "+ homeostatic + activated")
t$model <- factor(mod_lab[t$model], levels = rev(mod_lab))
t$cohort <- factor(coh_lab[t$cohort], levels = coh_lab)
t$lo <- t$ci_low; t$hi <- t$ci_high
t$att <- ifelse(is.na(t$attenuation_ci_low), "",
                sprintf("%.0f%% (%.0f, %.0f)", 100 * t$attenuation, 100 * t$attenuation_ci_low, 100 * t$attenuation_ci_high))
write_source(t, out, "panel_a_adjustment_table")
pa <- ci_y(ggplot(t, aes(x = beta, y = model, colour = cohort))) +
  geom_text(aes(x = 1.55, label = att), hjust = 1, size = 1.7, family = "Arial", position = dodge, show.legend = FALSE) +
  scale_colour_manual(values = coh_col, name = NULL) +
  scale_x_continuous(limits = c(-0.6, 1.6), breaks = c(-0.5, 0, 0.5, 1)) +
  labs(x = "ALS-up interaction, log2 (95% CI); right: attenuation (bootstrap 95% CI)", y = NULL,
       title = "Myeloid adjustment", tag = "a") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- b ----
s <- read.delim(file.path(RES, "W81_myeloid_territory_interaction", "w81_score_interaction.tsv"))
sc_lab <- c(activated = "Activated", homeostatic = "Homeostatic", microglia = "All microglia", activated_minus_homeostatic = "Activated − homeostatic")
s$score <- factor(sc_lab[s$score], levels = rev(sc_lab))
s$cohort <- factor(coh_lab[s$cohort], levels = coh_lab)
s$lo <- s$ci_low; s$hi <- s$ci_high
write_source(s, out, "panel_b_score_gradients")
pb <- ci_y(ggplot(s, aes(x = beta, y = score, colour = cohort))) +
  scale_colour_manual(values = coh_col, guide = "none") +
  labs(x = "Score gradient, ALS − control (95% CI)", y = NULL, title = "Myeloid score gradient, grey matter", tag = "b")

# ---- c ----
w <- read.delim(file.path(RES, "W84_gradient_specificity", "w84_gradient_specificity.tsv"))
w <- w[w$score == "activated", ]
cmp_lab <- c(lumbar_white = "Lumbar white\n(lateral funiculus vs dorsal columns)", cervical_white = "Cervical white\n(lateral/ventral vs dorsal columns)",
             cortex_layer5 = "Motor cortex\n(layer 5 vs layers 2–3)")
w$comparison <- factor(cmp_lab[w$comparison], levels = rev(cmp_lab))
w$lo <- w$ci_low; w$hi <- w$ci_high
w$note <- sprintf("ALS-up fry P = %.2f", w$ALS_up_fry_p)
write_source(w, out, "panel_c_white_cortex")
pc <- ci_y(ggplot(w, aes(x = beta, y = comparison))) +
  geom_text(aes(x = 2.65, label = note), hjust = 1, size = 1.8, family = "Arial") +
  scale_x_continuous(limits = c(-0.6, 2.7), breaks = c(0, 0.5, 1, 1.5)) +
  labs(x = "Activated-score gradient, ALS − control (95% CI)", y = NULL, title = "Beyond spinal grey matter", tag = "c")

# ---- d ----
k <- read.delim(file.path(RES, "W85_grey_white_coupling", "w85_coupling_slopes.tsv"))
k$cohort <- factor(coh_lab[k$cohort], levels = coh_lab)
k$compartment <- factor(tools::toTitleCase(k$compartment), levels = rev(c("Grey", "White")))
k$lo <- k$slope - 1.96 * k$se; k$hi <- k$slope + 1.96 * k$se
write_source(k, out, "panel_d_coupling")
pd <- ci_y(ggplot(k, aes(x = slope, y = compartment, colour = cohort))) +
  scale_colour_manual(values = coh_col, guide = "none") +
  labs(x = "Slope of ALS-up gradient on\nactivated gradient (95% CI)", y = NULL, title = "Coupling, grey vs white", tag = "d")

fig <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1.1, 1))
save_pub_r(fig, out, "FigureNCS9_myeloid_gradient", width_mm = 183, height_mm = 130)
cat("NC Fig. S9 written to", out, "\n")
