#!/usr/bin/env Rscript

# W85 (Amendment 23): is the ALS-up territory gradient grey-matter-specific, and is it
# more tightly coupled to the activated-myeloid gradient in grey than in white matter?
# Four territory units per donor (grey motor/sensory, white motor/sensory); donor-level
# motor-minus-sensory differences per compartment; mixed models with a donor intercept.

suppressPackageStartupMessages(library(lmerTest))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
out <- file.path(res, "W85_grey_white_coupling")
dir.create(out, showWarnings = FALSE)

# Merge the grey and white W77 loaders into one four-territory cohort.
four <- function(grey, white, name) {
  meta <- rbind(cbind(grey$meta, compartment = "grey"), cbind(white$meta, compartment = "white"))
  meta <- meta[meta$donor %in% names(which(table(meta$donor) == 4)), ]
  genes <- intersect(rownames(grey$counts), rownames(white$counts))
  counts <- cbind(grey$counts[genes, , drop = FALSE], white$counts[genes, , drop = FALSE])[, meta$unit]
  list(name = name, counts = counts, meta = meta, rhs_donor = grey$rhs_donor, module = grey$module, symbol_of = grey$symbol_of)
}
cohorts <- list(
  four(lumbar(), lumbar("lateral_funiculus", "dorsal_columns", "LSC", "lumbar_white"), "lumbar_GSE330224"),
  four(cervical(), cervical("lateral_ventral_white", "dorsal_columns", "cervical_white"), "cervical_GSE288365"))

# Donor x compartment table of motor-minus-sensory ALS-up and activated scores.
deltas <- function(co, meta) {
  meta <- prep_meta(meta)
  design <- model.matrix(~ territory * disease, data = meta)
  y <- DGEList(counts = co$counts[, meta$unit, drop = FALSE])
  y <- calcNormFactors(y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE], method = "TMM")
  v <- voom(y, design)
  meta$up <- colMeans(v$E[intersect(co$module, rownames(v)), meta$unit, drop = FALSE])
  meta$act <- unit_score(co, meta, "activated")[meta$unit]
  key <- paste(meta$donor, meta$compartment)
  m <- meta$territory == "motor"
  d <- meta[m, c("donor", "compartment", "disease", "sex", "age")]
  k <- paste(d$donor, d$compartment)
  d$d_up <- setNames(meta$up[m], key[m])[k] - setNames(meta$up[!m], key[!m])[k]
  d$d_act <- setNames(meta$act[m], key[m])[k] - setNames(meta$act[!m], key[!m])[k]
  d$compartment <- factor(d$compartment, levels = c("white", "grey"))
  d
}
one_sided <- function(est, p) ifelse(est > 0, p / 2, 1 - p / 2)
fit_tests <- function(d, rhs) {
  get <- function(f, term) {
    cf <- summary(lmer(as.formula(f), data = d, REML = TRUE))$coefficients
    data.frame(term = term, estimate = cf[term, "Estimate"], se = cf[term, "Std. Error"], df = cf[term, "df"],
               p = cf[term, "Pr(>|t|)"], p_one_sided = one_sided(cf[term, "Estimate"], cf[term, "Pr(>|t|)"]))
  }
  rbind(cbind(test = "1_module_disease_x_compartment", get(paste("d_up ~ disease * compartment", rhs, "+ (1 | donor)"), "diseaseALS:compartmentgrey")),
        cbind(test = "2_coupling_x_compartment", get(paste("d_up ~ d_act * compartment + disease", rhs, "+ (1 | donor)"), "d_act:compartmentgrey")),
        cbind(test = "3_activated_disease_x_compartment", get(paste("d_act ~ disease * compartment", rhs, "+ (1 | donor)"), "diseaseALS:compartmentgrey")))
}

tests <- list(); slopes <- list(); loo <- list(); tabs <- list()
for (co in cohorts) {
  d <- deltas(co, co$meta)
  tabs[[co$name]] <- cbind(cohort = co$name, d)
  tests[[co$name]] <- cbind(cohort = co$name, n_als = sum(d$disease == "ALS") / 2, n_control = sum(d$disease == "Control") / 2,
                            fit_tests(d, co$rhs_donor))
  slopes[[co$name]] <- do.call(rbind, lapply(c("grey", "white"), function(cp) {
    dd <- d[d$compartment == cp, ]
    cf <- summary(lm(as.formula(paste("d_up ~ d_act + disease", co$rhs_donor)), data = dd))$coefficients["d_act", ]
    data.frame(cohort = co$name, compartment = cp, slope = cf[1], se = cf[2], p = cf[4], r = cor(dd$d_up, dd$d_act))
  }))
  loo[[co$name]] <- do.call(rbind, lapply(unique(co$meta$donor), function(x) {
    dd <- deltas(co, co$meta[co$meta$donor != x, ])
    r <- fit_tests(dd, co$rhs_donor)[1, ]
    data.frame(cohort = co$name, dropped = x, dropped_group = co$meta$disease[co$meta$donor == x][1], estimate = r$estimate, p = r$p)
  }))
}
tests <- do.call(rbind, tests); slopes <- do.call(rbind, slopes); loo <- do.call(rbind, loo); tabs <- do.call(rbind, tabs)

stouffer <- function(p) pnorm(sum(qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
comb <- do.call(rbind, lapply(split(tests, tests$test), function(t) data.frame(
  test = t$test[1], both_positive = all(t$estimate > 0), stouffer_p_one_sided = stouffer(t$p_one_sided))))
prim <- comb$test %in% c("1_module_disease_x_compartment", "2_coupling_x_compartment")
comb$BH_primary <- NA_real_
comb$BH_primary[prim] <- p.adjust(comb$stouffer_p_one_sided[prim], method = "BH")
loo_sum <- do.call(rbind, lapply(split(loo, loo$cohort), function(l) data.frame(
  cohort = l$cohort[1], n_drops = nrow(l), est_min = min(l$estimate), est_max = max(l$estimate), p_max = max(l$p),
  dropped_at_p_max = l$dropped[which.max(l$p)], n_sign_reversed = sum(sign(l$estimate) != sign(tests$estimate[tests$cohort == l$cohort[1] & tests$test == "1_module_disease_x_compartment"])))))

write.table(tabs, file.path(out, "w85_donor_deltas.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tests, file.path(out, "w85_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(comb, file.path(out, "w85_combined.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(slopes, file.path(out, "w85_coupling_slopes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo, file.path(out, "w85_test1_leave_one_donor_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo_sum, file.path(out, "w85_test1_loo_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tests, digits = 3, row.names = FALSE); print(comb, digits = 3, row.names = FALSE)
print(slopes, digits = 3, row.names = FALSE); print(loo_sum, digits = 3, row.names = FALSE)
