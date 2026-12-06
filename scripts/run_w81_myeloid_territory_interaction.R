#!/usr/bin/env Rscript

# W81 (Amendment 21): territory x disease interaction of the unit-level myeloid
# scores themselves (W70/W78 scores) in lumbar (W67) and cervical (W68) cord.
# Donor-level motor-minus-sensory score difference regressed on disease.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
out <- file.path(res, "W81_myeloid_territory_interaction")
dir.create(out, showWarnings = FALSE)

score_effect <- function(co, meta, sc) {
  meta <- prep_meta(meta)
  meta$score <- sc[meta$unit]
  dd <- meta[meta$territory == "motor", c("donor", "disease", "sex", "age")]
  mot <- setNames(meta$score[meta$territory == "motor"], meta$donor[meta$territory == "motor"])
  sen <- setNames(meta$score[meta$territory == "sensory"], meta$donor[meta$territory == "sensory"])
  dd$delta <- mot[dd$donor] - sen[dd$donor]
  lmf <- lm(as.formula(paste("delta ~ disease", co$rhs_donor)), data = dd)
  cf <- summary(lmf)$coefficients["diseaseALS", ]
  ci <- confint(lmf)["diseaseALS", ]
  data.frame(beta = cf[1], se = cf[2], ci_low = ci[1], ci_high = ci[2], p = cf[4],
             p_one_sided = pt(cf[3], lmf$df.residual, lower.tail = FALSE),
             n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"), row.names = NULL)
}

tab <- list(); loo <- list()
for (co in list(lumbar(), cervical())) {
  sc <- lapply(setNames(names(SCORES), names(SCORES)), function(s) unit_score(co, co$meta, s))
  sc$activated_minus_homeostatic <- sc$activated - sc$homeostatic
  for (s in names(sc)) tab[[paste(co$name, s)]] <- cbind(cohort = co$name, score = s, score_effect(co, co$meta, sc[[s]]))
  # Leave one donor out for the activated score; scores are re-centred on the reduced unit set.
  loo[[co$name]] <- do.call(rbind, lapply(unique(co$meta$donor), function(d) {
    m <- co$meta[co$meta$donor != d, ]
    e <- score_effect(co, m, unit_score(co, m, "activated"))
    data.frame(cohort = co$name, dropped = d, dropped_group = co$meta$disease[co$meta$donor == d][1], e[, c("beta", "p")])
  }))
}
tab <- do.call(rbind, tab); loo <- do.call(rbind, loo)

stouffer <- function(p) pnorm(sum(qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
comb <- do.call(rbind, lapply(split(tab, tab$score), function(d) data.frame(
  score = d$score[1], both_positive = all(d$beta > 0), stouffer_p_one_sided = stouffer(d$p_one_sided))))
comb$family <- ifelse(comb$score == "activated", "primary", "secondary")
loo_sum <- do.call(rbind, lapply(split(loo, loo$cohort), function(l) data.frame(
  cohort = l$cohort[1], n_drops = nrow(l), beta_min = min(l$beta), beta_max = max(l$beta), p_max = max(l$p),
  dropped_at_p_max = l$dropped[which.max(l$p)], n_sign_reversed = sum(sign(l$beta) != sign(tab$beta[tab$cohort == l$cohort[1] & tab$score == "activated"])))))

write.table(tab, file.path(out, "w81_score_interaction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(comb, file.path(out, "w81_combined.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo, file.path(out, "w81_activated_leave_one_donor_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo_sum, file.path(out, "w81_activated_loo_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 3, row.names = FALSE); print(comb, digits = 3, row.names = FALSE); print(loo_sum, digits = 3, row.names = FALSE)
