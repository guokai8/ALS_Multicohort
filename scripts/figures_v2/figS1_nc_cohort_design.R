#!/usr/bin/env Rscript
# NC Fig. S1 | Discovery and single-nucleus cohort-design audits.
# a-d: discovery audit panels (FigureS1_discovery_audit); e: Pineda processing-date R2
# (Fig3 v2 pb); f: W79 label-permutation null of the discovery gene count;
# g: W76 primary motor-cortex pool by Pineda handling; h: W76 consensus gene counts.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNCS1_cohort_design")
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
retag <- function(p, t) p + labs(tag = t)
s1 <- P("FigureS1_discovery_audit"); f3 <- P("Figure3_cohort_confounding")
W76 <- file.path(RES, "W76_pineda_dependence")

# ---- f: permutation null ----
perm <- read.delim(gzfile(file.path(RES, "W79_discovery_permutation", "w79_permutations.tsv.gz")))
obs <- read.delim(file.path(RES, "W79_discovery_permutation", "w79_observed.tsv"))$n_fdr05
summ <- read.delim(file.path(RES, "W79_discovery_permutation", "w79_permutation_summary.tsv"))
perm <- perm[!is.na(perm$n_fdr05), ]
pf <- rbind(data.frame(set = "All relabellings (31,824)", n = perm$n_fdr05),
            data.frame(set = "Programme-preserving (78)", n = perm$n_fdr05[perm$programme_preserving == 1]))
pf$bin <- cut(pf$n, c(-Inf, 0, 9, 28, 99, Inf), labels = c("0", "1-9", "10-28", "29-99", "≥100"))
pf_tab <- as.data.frame(prop.table(table(pf$set, pf$bin), 1))
names(pf_tab) <- c("set", "bin", "fraction")
lab <- data.frame(set = c("All relabellings (31,824)", "Programme-preserving (78)"),
                  txt = sprintf("P(≥ %d) = %.3f", obs, summ$p_n_fdr05_ge_observed))
write_source(pf_tab, out, "panel_f_permutation_null")
pf_plot <- ggplot(pf_tab, aes(x = bin, y = fraction)) +
  geom_col(fill = PAL$neutral, width = 0.7) +
  geom_vline(xintercept = 3.5, linetype = 2, linewidth = 0.35, colour = PAL$als) +
  geom_text(data = lab, aes(x = 5.4, y = 0.92, label = txt), hjust = 1, size = 1.9, family = "Arial", inherit.aes = FALSE) +
  facet_grid(. ~ set) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "FDR < 0.05 genes per relabelling (observed 29: dashed line)", y = "Fraction of relabellings",
       title = "Discovery label permutation", tag = "f")

# ---- g: primary pool by Pineda handling ----
m <- read.delim(file.path(W76, "w76_module_meta.tsv"))
m <- m[m$module == "up" & m$pool == "primary_motor", ]
h_lab <- c(w58_original = "BA4 + BA9 in age pool\n(superseded)", primary_BA4 = "BA4 only (primary)",
           S1_BA9 = "BA9 only", S2_joint = "Joint donor-blocked")
m$handling <- factor(h_lab[m$handling], levels = rev(h_lab))
m$kind <- ifelse(grepl("superseded", m$handling), "Superseded", "Pineda counted once")
m$note <- sprintf("P = %.2g (HKSJ %.2g)", m$z_p, m$hksj_p)
write_source(m[, c("handling", "pooled_d", "z_ci_low", "z_ci_high", "z_p", "hksj_p", "I2")], out, "panel_g_pool_by_handling")
pg <- ggplot(m, aes(x = pooled_d, y = handling, colour = kind)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbar(aes(xmin = z_ci_low, xmax = z_ci_high), width = 0, linewidth = 0.45, orientation = "y") +
  geom_point(shape = 18, size = 2.2) +
  geom_text(aes(x = 1.75, label = note), hjust = 1, size = 1.8, family = "Arial", colour = PAL$ink) +
  scale_colour_manual(values = c(Superseded = PAL$neutral, `Pineda counted once` = PAL$als), guide = "none") +
  scale_x_continuous(limits = c(-0.3, 1.8)) +
  labs(x = "Pooled ALS-up effect, d (95% CI)", y = NULL, title = "Motor-cortex pool", tag = "g")

# ---- h: consensus gene counts ----
o <- read.delim(file.path(W76, "w76_consensus_overlap.tsv"))
o$handling <- factor(h_lab[o$handling], levels = h_lab)
o$analysis <- factor(c(i_with_discovery = "(i) with discovery", ii_without_discovery = "(ii) without discovery",
                       iii_motor_cortex = "(iii) motor cortex")[o$analysis],
                     levels = c("(i) with discovery", "(ii) without discovery", "(iii) motor cortex"))
write_source(o, out, "panel_h_consensus_counts")
ph <- ggplot(o, aes(x = analysis, y = n_consensus, fill = handling)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = setNames(c(PAL$neutral, PAL$als, PAL$accent, PAL$control), h_lab), name = NULL) +
  labs(x = "Genome-wide meta-analysis run", y = "Consensus genes", title = "Consensus signature size", tag = "h") +
  theme(legend.position = "right", legend.key.size = unit(2.5, "mm"))

top <- (retag(s1$pa, "a") | retag(s1$pb, "b")) + plot_layout(widths = c(1, 1.1))
mid <- (retag(s1$pc, "c") | retag(s1$pd, "d") | retag(f3$pb, "e")) + plot_layout(widths = c(1, 1, 1))
bot <- (pf_plot | pg) + plot_layout(widths = c(1.2, 1))
fig <- wrap_elements(full = top) / wrap_elements(full = mid) / wrap_elements(full = bot) / wrap_elements(full = ph) +
  plot_layout(heights = c(1, 1, 0.9, 0.75))
save_pub_r(fig, out, "FigureNCS1_cohort_design", width_mm = 183, height_mm = 240)
cat("NC Fig. S1 written to", out, "\n")
