#!/usr/bin/env Rscript

# W77 (Amendment 19): ALS-up territory x disease interaction in lumbar (W67) and
# cervical (W68) spinal cord. Donor-level effect size with 95% CI, gene-level
# interaction CIs, and leave-one-donor-out re-fits of the fry interaction.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
out <- file.path(res, "W77_spatial_donor_influence")
dir.create(out, showWarnings = FALSE)

w67 <- read.delim(file.path(res, "W67_motor_selectivity", "w67_motor_selectivity_tests.tsv"))
w68 <- read.delim(file.path(res, "W68_GSE288365_replication", "w68_replication_tests.tsv"))
ref_p <- c(lumbar_GSE330224 = w67$fry_p[w67$comparison == "grey_ventral_vs_dorsal_horn" & w67$contrast == "interaction" & w67$gene_set == "up"],
           cervical_GSE288365 = w68$fry_p[w68$analysis == "primary" & w68$comparison == "grey" & w68$contrast == "interaction" & w68$gene_set == "up"])

effects <- list(); genes <- list(); loo <- list()
for (co in list(lumbar(), cervical())) {
  full <- fit_interaction(co, co$meta)
  if (abs(full$fry_p - ref_p[[co$name]]) / ref_p[[co$name]] > 1e-3) stop("fry interaction does not reproduce for ", co$name, ": ", full$fry_p)
  cat(co$name, "fry interaction reproduces:", signif(full$fry_p, 4), "\n")
  de <- donor_effect(co, full$v, full$meta)
  effects[[co$name]] <- cbind(cohort = co$name, fry_p = full$fry_p, fry_direction = full$fry_direction, de$summary)
  tt <- topTable(full$fit, coef = "territorymotor.diseaseALS", number = Inf, sort.by = "none", confint = TRUE)
  g <- full$idx$up
  genes[[co$name]] <- data.frame(cohort = co$name, gene = g, symbol = co$symbol_of[g], tt[g, c("logFC", "CI.L", "CI.R", "P.Value")])
  donors <- unique(co$meta$donor)
  loo[[co$name]] <- do.call(rbind, lapply(donors, function(d) {
    m <- co$meta[co$meta$donor != d, ]
    f <- fit_interaction(co, m)
    e <- donor_effect(co, f$v, f$meta)$summary
    data.frame(cohort = co$name, dropped = d, dropped_group = co$meta$disease[co$meta$donor == d][1],
               fry_p = f$fry_p, fry_direction = f$fry_direction, beta = e$beta, ci_low = e$ci_low, ci_high = e$ci_high)
  }))
}
effects <- do.call(rbind, effects); genes <- do.call(rbind, genes); loo <- do.call(rbind, loo)

influence <- do.call(rbind, lapply(split(loo, loo$cohort), function(l) {
  f <- effects[effects$cohort == l$cohort[1], ]
  data.frame(cohort = l$cohort[1], full_beta = f$beta, full_fry_p = f$fry_p, n_drops = nrow(l),
             beta_min = min(l$beta), beta_max = max(l$beta), fry_p_max = max(l$fry_p),
             dropped_at_fry_p_max = l$dropped[which.max(l$fry_p)], group_at_fry_p_max = l$dropped_group[which.max(l$fry_p)],
             n_direction_reversed = sum(l$fry_direction != f$fry_direction),
             n_fry_p_above_0.05 = sum(l$fry_p >= 0.05), n_fry_p_above_0.20 = sum(l$fry_p > 0.20),
             control_drops_fry_p_max = max(l$fry_p[l$dropped_group == "Control"]),
             donor_driven = any(l$fry_direction != f$fry_direction) | (f$fry_p < 0.05 & max(l$fry_p) > 0.20))
}))

write.table(effects, file.path(out, "w77_interaction_effect_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, file.path(out, "w77_gene_interaction_ci.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo, file.path(out, "w77_leave_one_donor_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(influence, file.path(out, "w77_donor_influence_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(effects, digits = 3, row.names = FALSE)
print(influence, digits = 3, row.names = FALSE)
print(loo[order(loo$cohort, -loo$fry_p), ], digits = 3, row.names = FALSE)
