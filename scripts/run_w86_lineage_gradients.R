#!/usr/bin/env Rscript

# W86 (Amendment 24): territory x disease gradient of lineage-assigned ALS-up gene groups
# (W72 ALS-cord shares) in lumbar (W67) and cervical (W68) grey matter, without and with
# adjustment for the activated-myeloid score (W78).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
out <- file.path(res, "W86_lineage_gradients")
dir.create(out, showWarnings = FALSE)

GROUPS <- list(
  myeloid = c("GPNMB", "C3", "ANG"),
  astrocyte = c("EGF", "LTF", "AL133482.1", "ANGPT1", "LINC02668", "LINC01094"),
  vascular = c("RAMP3", "EMP3", "ANXA1"))
# The groups must match the Amendment 24 rule applied to the W72 shares.
sh <- read.delim(file.path(res, "W72_zelic_disease_cell_source", "w72_lineage_share.tsv"))
lin <- c(Astrocyte = "astrocyte", Microglia = "myeloid", Vascular = "vascular")
top <- names(lin)[max.col(sh[, names(lin)])]
assigned <- ifelse(apply(sh[, names(lin)], 1, max) >= 0.4 & sh$top_lineage %in% names(lin), lin[sh$top_lineage], NA)
for (g in names(GROUPS)) if (!setequal(sh$gene[assigned %in% g], GROUPS[[g]])) stop("group ", g, " does not match the W72 rule")

sym2id <- setNames(up_tab$gene_id, up_tab$common_name)
one_sided <- function(t, df) pt(t, df, lower.tail = FALSE)

rows <- list()
for (co in list(lumbar(), cervical())) {
  base <- fit_interaction(co, co$meta)
  meta <- prep_meta(co$meta)
  act <- unit_score(co, co$meta, "activated")
  for (g in names(GROUPS)) {
    ids <- if (startsWith(co$name, "lumbar")) unname(sym2id[GROUPS[[g]]]) else GROUPS[[g]]
    ids <- intersect(ids, rownames(base$v))
    fr <- fry(base$v, index = list(g = ids), design = base$fit$design,
              contrast = makeContrasts(i = territorymotor.diseaseALS, levels = base$fit$design)[, 1],
              block = base$meta$donor, correlation = base$fit$correlation, sort = "none")
    meta$score <- colMeans(base$v$E[ids, meta$unit, drop = FALSE])
    meta$act <- act[meta$unit]
    m <- meta$territory == "motor"
    dd <- meta[m, c("donor", "disease", "sex", "age")]
    diff_of <- function(x) setNames(x[m], meta$donor[m])[dd$donor] - setNames(x[!m], meta$donor[!m])[dd$donor]
    dd$delta <- diff_of(meta$score)
    dd$d_act <- diff_of(meta$act)
    for (adj in c(FALSE, TRUE)) {
      f <- lm(as.formula(paste("delta ~ disease", co$rhs_donor, if (adj) "+ d_act" else "")), data = dd)
      cf <- summary(f)$coefficients["diseaseALS", ]
      ci <- confint(f)["diseaseALS", ]
      rows[[paste(co$name, g, adj)]] <- data.frame(
        cohort = co$name, group = g, n_genes = length(ids), genes = paste(co$symbol_of[ids], collapse = ";"),
        model = if (adj) "activated_adjusted" else "unadjusted", fry_p = if (adj) NA else fr["g", "PValue"],
        fry_direction = if (adj) NA else as.character(fr["g", "Direction"]),
        beta = cf[1], se = cf[2], ci_low = ci[1], ci_high = ci[2], p = cf[4],
        p_one_sided = one_sided(cf[3], f$df.residual), n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"))
    }
  }
}
tab <- do.call(rbind, rows)

stouffer <- function(p) pnorm(sum(qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
comb <- do.call(rbind, lapply(split(tab, list(tab$group, tab$model), drop = TRUE), function(d) data.frame(
  group = d$group[1], model = d$model[1], both_positive = all(d$beta > 0), stouffer_p_one_sided = stouffer(d$p_one_sided))))
comb$family <- ifelse(comb$group == "myeloid", "reference", ifelse(comb$model == "unadjusted", "primary", "secondary"))
comb$BH_primary <- NA_real_
pr <- comb$family == "primary"
comb$BH_primary[pr] <- p.adjust(comb$stouffer_p_one_sided[pr], method = "BH")

write.table(tab, file.path(out, "w86_group_gradients.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(comb, file.path(out, "w86_combined.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab[, c("cohort", "group", "n_genes", "model", "fry_p", "beta", "ci_low", "ci_high", "p")], digits = 3, row.names = FALSE)
print(comb, digits = 3, row.names = FALSE)
