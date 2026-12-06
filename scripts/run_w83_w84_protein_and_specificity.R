#!/usr/bin/env Rscript

# W83/W84 (Amendment 22). W83: territory x disease interaction of CytAssist protein
# CLR (GSE288365, anterior horn vs other grey) at donor level. W84: the W81
# myeloid-score interaction in white matter (lumbar, cervical) and motor cortex
# (layer 5 vs layers 2-3). Each comparison first reproduces its W67/W68 ALS-up fry P.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w77_spatial_inputs.R"))
o83 <- file.path(res, "W83_protein_territory_interaction"); dir.create(o83, showWarnings = FALSE)
o84 <- file.path(res, "W84_gradient_specificity"); dir.create(o84, showWarnings = FALSE)

# Donor-level motor-minus-sensory difference regressed on disease (W81 model).
delta_fit <- function(dd, rhs_donor) {
  lmf <- lm(as.formula(paste("delta ~ disease", rhs_donor)), data = dd)
  cf <- summary(lmf)$coefficients["diseaseALS", ]
  ci <- confint(lmf)["diseaseALS", ]
  data.frame(beta = cf[1], se = cf[2], ci_low = ci[1], ci_high = ci[2], p = cf[4],
             p_one_sided = pt(cf[3], lmf$df.residual, lower.tail = FALSE),
             n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"), row.names = NULL)
}

# ---- W83 protein ----
spots <- read.delim(gzfile(file.path(res, "W68_GSE288365_replication", "inputs", "w68_spot_table.tsv.gz")), check.names = FALSE)
spots <- spots[spots$manual %in% c("Anterior_horns", "Grey_matter") & spots$total_counts > 0 &
                 !spots$donor %in% c("NEUVM032BF2", "NEUWD570BTK"), ]
spots$territory <- ifelse(spots$manual == "Anterior_horns", "motor", "sensory")
proteins <- c(CD68 = "CD68.1", HLA_DRA = "HLA-DRA", CD163 = "CD163.1", ITGAM = "ITGAM.1", PTPRC = "PTPRC.1",
              PECAM1 = "PECAM1.1", ACTA2 = "ACTA2.1", VIM = "VIM.1")
role <- c(CD68 = "primary", HLA_DRA = "primary", CD163 = "secondary", ITGAM = "secondary", PTPRC = "secondary",
          PECAM1 = "negative_control", ACTA2 = "negative_control", VIM = "negative_control")
protein_delta <- function(sp, col, fun) {
  agg <- aggregate(sp[[col]], by = list(donor = sp$donor, territory = sp$territory), FUN = fun)
  w <- reshape(agg, idvar = "donor", timevar = "territory", direction = "wide")
  w <- w[complete.cases(w), ]
  dis <- tapply(sp$diagnosis, sp$donor, `[`, 1)
  data.frame(donor = w$donor, delta = w$x.motor - w$x.sensory,
             disease = factor(ifelse(dis[w$donor] == "Control", "Control", "ALS"), levels = c("Control", "ALS")))
}
p83 <- do.call(rbind, lapply(names(proteins), function(p) do.call(rbind, lapply(c("mean", "median"), function(fn) {
  cbind(protein = p, role = role[[p]], summary = fn, delta_fit(protein_delta(spots, proteins[[p]], get(fn)), ""))
}))))
prim <- p83$role == "primary" & p83$summary == "mean"
p83$BH_primary_one_sided <- NA_real_
p83$BH_primary_one_sided[prim] <- p.adjust(p83$p_one_sided[prim], method = "BH")
loo83 <- do.call(rbind, lapply(c("CD68", "HLA_DRA"), function(p) {
  d0 <- protein_delta(spots, proteins[[p]], mean)
  do.call(rbind, lapply(d0$donor, function(d) cbind(protein = p, dropped = d, dropped_group = as.character(d0$disease[d0$donor == d]),
                                                     delta_fit(d0[d0$donor != d, ], "")[, c("beta", "p")])))
}))
write.table(p83, file.path(o83, "w83_protein_interaction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loo83, file.path(o83, "w83_primary_leave_one_donor_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(p83, digits = 3, row.names = FALSE)
print(aggregate(cbind(beta, p) ~ protein, data = loo83, FUN = function(x) c(min = min(x), max = max(x))), digits = 3)

# ---- W84 gradient specificity ----
w67 <- read.delim(file.path(res, "W67_motor_selectivity", "w67_motor_selectivity_tests.tsv"))
w68 <- read.delim(file.path(res, "W68_GSE288365_replication", "w68_replication_tests.tsv"))
ref <- c(lumbar_white = w67$fry_p[w67$comparison == "white_lateral_funiculus_vs_dorsal_columns" & w67$contrast == "interaction" & w67$gene_set == "up"],
         cervical_white = w68$fry_p[w68$analysis == "primary" & w68$comparison == "white" & w68$contrast == "interaction" & w68$gene_set == "up"],
         cortex_layer5 = w67$fry_p[w67$comparison == "cortex_layer5_vs_layer2_3" & w67$contrast == "interaction" & w67$gene_set == "up"])
cohorts <- list(
  lumbar_white = lumbar("lateral_funiculus", "dorsal_columns", "LSC", "lumbar_white"),
  cervical_white = cervical("lateral_ventral_white", "dorsal_columns", "cervical_white"),
  cortex_layer5 = lumbar("layer5", "layer2_3", "MTC", "cortex_layer5"))
p84 <- list()
for (k in names(cohorts)) {
  co <- cohorts[[k]]
  f <- fit_interaction(co, co$meta)
  if (abs(f$fry_p - ref[[k]]) / ref[[k]] > 1e-3) stop("ALS-up interaction does not reproduce for ", k, ": ", f$fry_p, " vs ", ref[[k]])
  cat(k, "ALS-up interaction reproduces:", signif(f$fry_p, 4), "\n")
  meta <- prep_meta(co$meta)
  for (s in names(SCORES)) {
    sc <- unit_score(co, co$meta, s)
    meta$score <- sc[meta$unit]
    mot <- setNames(meta$score[meta$territory == "motor"], meta$donor[meta$territory == "motor"])
    sen <- setNames(meta$score[meta$territory == "sensory"], meta$donor[meta$territory == "sensory"])
    dd <- meta[meta$territory == "motor", c("donor", "disease", "sex", "age")]
    dd$delta <- mot[dd$donor] - sen[dd$donor]
    p84[[paste(k, s)]] <- cbind(comparison = k, score = s, ALS_up_fry_p = f$fry_p, delta_fit(dd, co$rhs_donor))
  }
}
p84 <- do.call(rbind, p84)
a <- p84$score == "activated"
p84$BH_activated_one_sided <- NA_real_
p84$BH_activated_one_sided[a] <- p.adjust(p84$p_one_sided[a], method = "BH")
write.table(p84, file.path(o84, "w84_gradient_specificity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(p84, digits = 3, row.names = FALSE)
