#!/usr/bin/env Rscript
# NC Fig. 5 | Estimates within astrocyte-annotated nuclei depend on cohort design.
# a-c reuse the Fig. 3 (v2) panels for Pineda processing, Ulm age and Li depth. The old Ulm
# correction panel is dropped; e shows the raw and corrected Ulm effects.
# d: per-cohort age slopes used to correct Ulm, with the pooled slope when Pineda is
#    counted twice (W58) and once (W76).
# e: ALS-up forest plot with Pineda counted once (W76 primary handling) and the W58 pool
#    shown as superseded.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNC5_nuclear_design")
W76 <- file.path(RES, "W76_pineda_dependence")
P <- function(name) readRDS(file.path(FIG_OUT, "panels", paste0(name, ".rds")))
f3 <- P("Figure3_cohort_confounding")
up_only <- function(p) { p$data <- droplevels(p$data[p$data$module == "ALS-up", ]); p }
untag <- function(p) p + labs(tag = NULL)

coh_lab <- c(Li2023_BA4 = "Li (C9, BA4)", Pineda_BA4_2019 = "Pineda BA4", Pineda_BA9_210526 = "Pineda BA9",
             Zelic_cervicalSC = "Zelic (cord)", NYGC_MTC_discovery = "Discovery", Ulm_M1 = "Ulm (raw)",
             Ulm_M1_agecorrected = "Ulm (age-corrected)")

# ---- d: age slopes ----
eff <- read.delim(file.path(W76, "w76_module_effects_by_cohort.tsv"))
eff <- eff[eff$module == "up" & !is.na(eff$age_std) & eff$cohort != "Pineda_joint", ]
pool <- read.delim(file.path(W76, "w76_age_pool.tsv"))
pool <- pool[pool$module == "up" & pool$handling %in% c("w58_original", "primary_BA4"), ]
d <- rbind(data.frame(row = coh_lab[eff$cohort], est = eff$age_std, lo = eff$age_std - 1.96 * eff$se_age_std,
                      hi = eff$age_std + 1.96 * eff$se_age_std, kind = "Cohort"),
           data.frame(row = ifelse(pool$handling == "w58_original", "Pooled, Pineda twice", "Pooled, Pineda once"),
                      est = pool$beta_age_std, lo = pool$beta_age_std - 1.96 * pool$se_beta_age_std,
                      hi = pool$beta_age_std + 1.96 * pool$se_beta_age_std,
                      kind = ifelse(pool$handling == "w58_original", "Superseded pool", "Pool")))
d$row <- factor(d$row, levels = rev(c("Li (C9, BA4)", "Zelic (cord)", "Discovery", "Pineda BA4", "Pineda BA9",
                                      "Pooled, Pineda twice", "Pooled, Pineda once")))
write_source(d, out, "panel_d_age_slopes")
kind_col <- c(Cohort = PAL$ink, Pool = PAL$als, `Superseded pool` = PAL$neutral)
pd <- ggplot(d, aes(x = est, y = row, colour = kind)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45) +
  geom_point(aes(shape = kind), size = 1.6) +
  scale_colour_manual(values = kind_col, name = NULL) +
  scale_shape_manual(values = c(Cohort = 16, Pool = 18, `Superseded pool` = 5), name = NULL) +
  labs(x = "Standardised age slope of ALS-up\nscore per year (95% CI)", y = NULL, title = "Age slope used to correct Ulm", tag = "d") +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- e: forest ----
ulm <- read.delim(file.path(W76, "w76_ulm_corrected_effects.tsv"))
ulm <- ulm[ulm$module == "up" & ulm$handling == "primary_BA4", ]
co <- eff[eff$cohort %in% c("Li2023_BA4", "Pineda_BA4_2019"), ]
meta <- read.delim(file.path(W76, "w76_module_meta.tsv"))
meta <- meta[meta$module == "up" & ((meta$pool == "primary_motor" & meta$handling %in% c("primary_BA4", "w58_original")) |
                                      (meta$pool == "motor_ulm_uncorrected" & meta$handling == "primary_BA4")), ]
raw <- read.delim(file.path(W76, "w76_module_effects_by_cohort.tsv"))
raw <- raw[raw$module == "up" & raw$cohort == "Ulm_M1", ]
pool_lab <- c(primary_BA4 = "Pooled, Pineda once", w58_original = "Pooled, Pineda twice (superseded)")
e <- rbind(
  data.frame(row = coh_lab[co$cohort], est = co$d, lo = co$d - 1.96 * co$se_d, hi = co$d + 1.96 * co$se_d, kind = "Cohort", note = ""),
  data.frame(row = "Ulm (raw)", est = raw$d, lo = raw$d - 1.96 * raw$se_d, hi = raw$d + 1.96 * raw$se_d, kind = "Cohort", note = ""),
  data.frame(row = "Ulm (age-corrected)", est = ulm$d, lo = ulm$d - 1.96 * ulm$se_d, hi = ulm$d + 1.96 * ulm$se_d, kind = "Cohort", note = ""),
  data.frame(row = ifelse(meta$pool == "motor_ulm_uncorrected", "Pooled, Ulm uncorrected",
                          pool_lab[meta$handling]),
             est = meta$pooled_d, lo = meta$z_ci_low, hi = meta$z_ci_high,
             kind = ifelse(meta$handling == "w58_original", "Superseded pool", "Pool"),
             note = sprintf("P = %.2g (HKSJ %.2g)", meta$z_p, meta$hksj_p)))
e$row <- factor(e$row, levels = rev(c("Li (C9, BA4)", "Pineda BA4", "Ulm (raw)", "Ulm (age-corrected)",
                                      "Pooled, Pineda once", "Pooled, Ulm uncorrected", "Pooled, Pineda twice (superseded)")))
write_source(e, out, "panel_e_forest")
pe <- ggplot(e, aes(x = est, y = row, colour = kind)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = PAL$light) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45) +
  geom_point(aes(shape = kind), size = 1.6) +
  geom_text(aes(x = 2.55, label = note), hjust = 1, size = 1.8, family = "Arial", colour = PAL$ink) +
  scale_colour_manual(values = kind_col, guide = "none") +
  scale_shape_manual(values = c(Cohort = 16, Pool = 18, `Superseded pool` = 5), guide = "none") +
  scale_x_continuous(limits = c(-1, 2.6)) +
  labs(x = "Standardised ALS-up effect, d (95% CI)", y = NULL, title = "Motor-cortex synthesis", tag = "e")

top <- ((f3$pa + labs(tag = "a")) | (untag(f3$pc1) + labs(tag = "b")) | (f3$pd1 + labs(tag = "c")) | untag(up_only(f3$pd2))) +
  plot_layout(widths = c(1.15, 0.7, 0.6, 0.75))
bot <- (pd | pe) + plot_layout(widths = c(0.85, 1.25))
fig <- wrap_elements(full = top) / wrap_elements(full = bot) + plot_layout(heights = c(1, 1))
save_panels(list(pd = pd, pe = pe), "FigureNC5_nuclear_design")
save_pub_r(fig, out, "FigureNC5_nuclear_design", width_mm = 183, height_mm = 150)
cat("NC Fig. 5 written to", out, "\n")
