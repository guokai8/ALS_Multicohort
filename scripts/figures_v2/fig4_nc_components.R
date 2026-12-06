#!/usr/bin/env Rscript
# NC Fig. 4 | Each cellular component of the motor-territory response.
# a: lineage share of the 15 ALS-up genes in ALS cervical cord nuclei (W72).
# b: territory gradient of the module's myeloid, vascular and astrocyte gene groups, unadjusted
#    and after activated-myeloid adjustment (W86).
# c: territory gradient of astrocyte- and non-astrocyte-assigned genes of independent
#    astrocyte-nucleus ALS-up sets (W87), combined over lumbar and cervical cord.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNC4_components")
coh_lab <- c(lumbar_GSE330224 = "Lumbar", cervical_GSE288365 = "Cervical")
coh_col <- c(Lumbar = PAL$als, Cervical = PAL$accent)
dodge <- position_dodge(width = 0.6)

# ---- a ----
sh <- read.delim(file.path(RES, "W72_zelic_disease_cell_source", "w72_lineage_share.tsv"), check.names = FALSE)
lin <- c("Microglia", "Vascular", "Astrocyte", "Oligodendrocyte", "OPC", "Neuron")
long <- do.call(rbind, lapply(lin, function(l) data.frame(gene = sh$gene, lineage = l, share = sh[[l]])))
grp <- c(GPNMB = "Myeloid", C3 = "Myeloid", ANG = "Myeloid", RAMP3 = "Vascular", EMP3 = "Vascular", ANXA1 = "Vascular",
         EGF = "Astrocyte", LTF = "Astrocyte", AL133482.1 = "Astrocyte", ANGPT1 = "Astrocyte", LINC02668 = "Astrocyte", LINC01094 = "Astrocyte")
long$group <- factor(ifelse(long$gene %in% names(grp), grp[long$gene], "Unassigned"), levels = c("Myeloid", "Vascular", "Astrocyte", "Unassigned"))
ord <- sh$gene[order(match(ifelse(sh$gene %in% names(grp), grp[sh$gene], "Unassigned"), levels(long$group)), -apply(sh[, lin], 1, max))]
long$gene <- factor(long$gene, levels = rev(ord))
long$lineage <- factor(long$lineage, levels = lin)
write_source(long, out, "panel_a_lineage_share")
pa <- ggplot(long, aes(x = lineage, y = gene, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(low = "white", high = PAL$ink, limits = c(0, 1), name = "Share") +
  labs(x = "Lineage (ALS cervical cord nuclei)", y = NULL, title = "Module genes by lineage", tag = "a") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0))

# ---- b ----
w86 <- read.delim(file.path(RES, "W86_lineage_gradients", "w86_group_gradients.tsv"))
w86$group <- factor(tools::toTitleCase(w86$group), levels = rev(c("Myeloid", "Vascular", "Astrocyte")))
w86$model <- factor(ifelse(w86$model == "unadjusted", "Unadjusted", "+ activated myeloid"), levels = c("Unadjusted", "+ activated myeloid"))
w86$cohort <- factor(coh_lab[w86$cohort], levels = coh_lab)
write_source(w86, out, "panel_b_module_groups")
pb <- ggplot(w86, aes(x = beta, y = group, colour = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.45, position = dodge, orientation = "y") +
  geom_point(size = 1.5, position = dodge) +
  facet_grid(. ~ model) +
  scale_colour_manual(values = coh_col, name = NULL) +
  labs(x = "Territory gradient, ALS − control (95% CI)", y = "Module gene group", title = "Module components", tag = "b") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- c ----
w87 <- read.delim(file.path(RES, "W87_signature_generality", "w87_territory_tests.tsv"))
w87 <- w87[w87$contrast %in% c("astrocyte", "non_astrocyte"), ]
set_lab <- c(S1_Masrori_SC_sALS = "Masrori, cord sALS", S2_Masrori_SC_C9 = "Masrori, cord C9", S3_Masrori_MC_sALS = "Masrori, cortex sALS",
             S4_Pineda_BA4 = "Pineda, BA4", S5_Li_BA4_C9 = "Li, BA4 C9")
w87$set <- factor(set_lab[w87$set], levels = rev(set_lab))
w87$contrast <- factor(ifelse(w87$contrast == "astrocyte", "Astrocyte genes", "Non-astrocyte genes"), levels = c("Astrocyte genes", "Non-astrocyte genes"))
w87$cohort <- factor(coh_lab[w87$cohort], levels = coh_lab)
write_source(w87, out, "panel_c_independent_sets")
pc <- ggplot(w87, aes(x = beta, y = set, colour = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.45, position = dodge, orientation = "y") +
  geom_point(size = 1.5, position = dodge) +
  facet_grid(. ~ contrast) +
  scale_colour_manual(values = coh_col, guide = "none") +
  labs(x = "Territory gradient, ALS − control (95% CI)", y = "Independent astrocyte-\nnucleus ALS-up set",
       title = "Independent astrocyte-nucleus signatures", tag = "c")

fig <- (pa | (pb / pc)) + plot_layout(widths = c(0.75, 1.4))
save_panels(list(pa = pa, pb = pb, pc = pc), "FigureNC4_components")
save_pub_r(fig, out, "FigureNC4_components", width_mm = 183, height_mm = 130)
cat("NC Fig. 4 written to", out, "\n")
