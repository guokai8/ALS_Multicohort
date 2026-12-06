#!/usr/bin/env Rscript
# NC Fig. 3 | A reactive glial gradient across spinal motor territories.
# a: donor-level disease-by-territory interaction (beta, 95% CI) for the ALS-up module and the
#    activated / homeostatic myeloid scores, lumbar and cervical grey matter (W77, W81).
# b: leave-one-donor-out ALS-up interaction (W77).
# c: protein interaction in cervical anterior horn (W83), myeloid and non-myeloid panels.
# d: activated-myeloid adjustment of the ALS-up interaction (W78).

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNC3_territory_gradient")
coh_lab <- c(lumbar_GSE330224 = "Lumbar (18 ALS / 5 ctrl)", cervical_GSE288365 = "Cervical (9 ALS / 7 ctrl)")
coh_col <- c(`Lumbar (18 ALS / 5 ctrl)` = PAL$als, `Cervical (9 ALS / 7 ctrl)` = PAL$accent)
dodge <- position_dodge(width = 0.55)

# ---- a ----
e77 <- read.delim(file.path(RES, "W77_spatial_donor_influence", "w77_interaction_effect_sizes.tsv"))
e81 <- read.delim(file.path(RES, "W81_myeloid_territory_interaction", "w81_score_interaction.tsv"))
e81 <- e81[e81$score %in% c("activated", "homeostatic"), ]
a <- rbind(data.frame(cohort = e77$cohort, measure = "ALS-up module", beta = e77$beta, lo = e77$ci_low, hi = e77$ci_high, p = e77$p),
           data.frame(cohort = e81$cohort, measure = ifelse(e81$score == "activated", "Activated myeloid", "Homeostatic myeloid"),
                      beta = e81$beta, lo = e81$ci_low, hi = e81$ci_high, p = e81$p))
a$measure <- factor(a$measure, levels = rev(c("ALS-up module", "Activated myeloid", "Homeostatic myeloid")))
a$cohort <- factor(coh_lab[a$cohort], levels = coh_lab)
write_source(a, out, "panel_a_interaction_effects")
pa <- ggplot(a, aes(x = beta, y = measure, colour = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45, position = dodge) +
  geom_point(size = 1.6, position = dodge) +
  scale_colour_manual(values = coh_col, name = NULL) +
  labs(x = "ALS − control difference in\nmotor − sensory grey matter (95% CI)", y = NULL,
       title = "Territory gradient", tag = "a") +
  theme(legend.position = "top", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0))

# ---- b ----
loo <- read.delim(file.path(RES, "W77_spatial_donor_influence", "w77_leave_one_donor_out.tsv"))
loo$cohort <- factor(coh_lab[loo$cohort], levels = coh_lab)
loo$group <- factor(loo$dropped_group, levels = c("ALS", "Control"))
full <- data.frame(cohort = factor(coh_lab[e77$cohort], levels = coh_lab), beta = e77$beta)
write_source(loo, out, "panel_b_leave_one_donor_out")
set.seed(20261205)
pb <- ggplot(loo, aes(x = cohort, y = beta)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_jitter(aes(shape = group), width = 0.12, height = 0, size = 1, colour = PAL$ink, stroke = 0.4) +
  geom_point(data = full, aes(x = cohort, y = beta), shape = 95, size = 6, colour = PAL$als, inherit.aes = FALSE) +
  scale_shape_manual(values = c(ALS = 16, Control = 1), name = "Donor omitted") +
  scale_y_continuous(limits = c(0, 0.6)) +
  scale_x_discrete(labels = function(x) sub(" \\(", "\n(", x)) +
  labs(x = NULL, y = "ALS-up interaction\n(one donor omitted)", title = "Donor influence", tag = "b") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- c ----
p83 <- read.delim(file.path(RES, "W83_protein_territory_interaction", "w83_protein_interaction.tsv"))
p83 <- p83[p83$summary == "mean", ]
prot_lab <- c(CD68 = "CD68", HLA_DRA = "HLA-DR", CD163 = "CD163", ITGAM = "CD11b", PTPRC = "CD45",
              VIM = "Vimentin", ACTA2 = "α-SMA", PECAM1 = "CD31")
p83$label <- factor(prot_lab[p83$protein], levels = rev(prot_lab))
p83$panel <- factor(ifelse(p83$role == "negative_control", "Non-myeloid", "Myeloid"), levels = c("Myeloid", "Non-myeloid"))
p83$sig <- ifelse(p83$p < 0.05, "P < 0.05", "P ≥ 0.05")
write_source(p83, out, "panel_c_protein_interaction")
pc <- ggplot(p83, aes(x = beta, y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, linewidth = 0.45, colour = PAL$ink) +
  geom_point(aes(shape = sig), size = 1.6, colour = PAL$ink) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_shape_manual(values = c(`P < 0.05` = 16, `P ≥ 0.05` = 1), name = NULL) +
  labs(x = "ALS − control difference in anterior horn −\nother grey (protein CLR, 95% CI)", y = NULL,
       title = "Protein gradient (cervical)", tag = "c") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), strip.text.y = element_text(angle = 0, hjust = 0))

# ---- d ----
t78 <- read.delim(file.path(RES, "W78_myeloid_adjustment_table", "w78_adjusted_interaction_table.tsv"))
t78 <- t78[t78$model %in% c("unadjusted", "homeostatic", "activated"), ]
t78$model <- factor(c(unadjusted = "Unadjusted", homeostatic = "+ homeostatic", activated = "+ activated")[t78$model],
                    levels = rev(c("Unadjusted", "+ homeostatic", "+ activated")))
t78$cohort <- factor(coh_lab[t78$cohort], levels = coh_lab)
write_source(t78, out, "panel_d_myeloid_adjustment")
pd <- ggplot(t78, aes(x = beta, y = model, colour = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, linewidth = 0.45, position = dodge) +
  geom_point(size = 1.6, position = dodge) +
  scale_colour_manual(values = coh_col, guide = "none") +
  labs(x = "ALS-up interaction (95% CI)", y = "Myeloid score\nin the model", title = "Adjustment", tag = "d")

fig <- ((pa | pb) / (pc | pd)) + plot_layout(widths = c(1.25, 1), heights = c(1, 1.15))
save_panels(list(pa = pa, pb = pb, pc = pc, pd = pd), "FigureNC3_territory_gradient")
save_pub_r(fig, out, "FigureNC3_territory_gradient", width_mm = 183, height_mm = 140)
cat("NC Fig. 3 written to", out, "\n")
