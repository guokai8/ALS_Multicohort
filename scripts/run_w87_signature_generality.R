#!/usr/bin/env Rscript

# W87 (Amendment 25): territory gradient of the astrocyte and non-astrocyte genes of
# independent astrocyte-nucleus ALS-up sets (build_w87_signature_sets.py), lumbar (W67)
# and cervical (W68) grey matter, W86 donor-level model; primary test is the
# non-astrocyte minus astrocyte difference.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
out <- file.path(res, "W87_signature_generality")
gs <- read.delim(file.path(out, "w87_gene_sets.tsv"), stringsAsFactors = FALSE)
MIN_GENES <- 5

stouffer <- function(p) pnorm(sum(qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
fit_delta <- function(dd, rhs) {
  f <- lm(as.formula(paste("delta ~ disease", rhs)), data = dd)
  cf <- summary(f)$coefficients["diseaseALS", ]
  ci <- confint(f)["diseaseALS", ]
  data.frame(beta = cf[1], ci_low = ci[1], ci_high = ci[2], p = cf[4], p_one_sided = pt(cf[3], f$df.residual, lower.tail = FALSE))
}

rows <- list()
for (co in list(lumbar(), cervical())) {
  base <- fit_interaction(co, co$meta)
  meta <- prep_meta(co$meta)
  sym <- co$symbol_of[rownames(base$v)]
  m <- meta$territory == "motor"
  dd0 <- meta[m, c("donor", "disease", "sex", "age")]
  diff_of <- function(x) setNames(x[m], meta$donor[m])[dd0$donor] - setNames(x[!m], meta$donor[!m])[dd0$donor]
  for (s in unique(gs$set)) {
    deltas <- list(); n <- c()
    for (cl in c("astrocyte", "non_astrocyte")) {
      ids <- rownames(base$v)[sym %in% gs$gene[gs$set == s & gs$class == cl]]
      n[cl] <- length(ids)
      if (length(ids) < MIN_GENES) next
      deltas[[cl]] <- diff_of(colMeans(base$v$E[ids, meta$unit, drop = FALSE]))
    }
    for (cl in names(deltas)) rows[[paste(co$name, s, cl)]] <- cbind(cohort = co$name, set = s, contrast = cl, n_genes = n[cl],
                                                                      fit_delta(transform(dd0, delta = deltas[[cl]]), co$rhs_donor))
    if (length(deltas) == 2) rows[[paste(co$name, s, "diff")]] <- cbind(cohort = co$name, set = s, contrast = "non_astrocyte_minus_astrocyte",
      n_genes = sum(n), fit_delta(transform(dd0, delta = deltas$non_astrocyte - deltas$astrocyte), co$rhs_donor))
  }
}
tab <- do.call(rbind, rows)
comb <- do.call(rbind, lapply(split(tab, list(tab$set, tab$contrast), drop = TRUE), function(d) data.frame(
  set = d$set[1], contrast = d$contrast[1], k_cohorts = nrow(d), both_positive = all(d$beta > 0),
  stouffer_p_one_sided = if (nrow(d) == 2) stouffer(d$p_one_sided) else NA)))
pr <- comb$contrast == "non_astrocyte_minus_astrocyte" & comb$k_cohorts == 2
comb$BH_primary <- NA_real_
comb$BH_primary[pr] <- p.adjust(comb$stouffer_p_one_sided[pr], method = "BH")
d <- comb[pr, ]
sign_test <- data.frame(n_sets = nrow(d), n_positive_both = sum(d$both_positive), n_BH05 = sum(d$BH_primary < 0.05),
                        sign_p_one_sided = binom.test(sum(d$both_positive), nrow(d), 0.5, alternative = "greater")$p.value)

write.table(tab, file.path(out, "w87_territory_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(comb, file.path(out, "w87_combined.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sign_test, file.path(out, "w87_sign_test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 3, row.names = FALSE); print(comb, digits = 3, row.names = FALSE); print(sign_test, row.names = FALSE)
