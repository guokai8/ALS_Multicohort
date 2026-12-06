#!/usr/bin/env Rscript

# W78 (Amendment 19): ALS-up territory x disease interaction without and with unit-level
# myeloid scores (donor-level beta, SE, 95% CI, attenuation with donor bootstrap CI),
# a joint homeostatic + activated model, and NYGC spinal-cord fry with split myeloid scores.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
source(file.path(script_dir, "w77_spatial_inputs.R"))
out <- file.path(res, "W78_myeloid_adjustment_table")
dir.create(out, showWarnings = FALSE)
N_BOOT <- 2000
set.seed(20261205)

w70 <- read.delim(file.path(res, "W70_microglia_adjusted_territory", "w70_adjusted_interaction_tests.tsv"))
models <- list(unadjusted = character(0), microglia = "microglia", homeostatic = "homeostatic",
               activated = "activated", homeostatic_plus_activated = c("homeostatic", "activated"))

tab <- list(); boot <- list(); cors <- list()
for (co in list(lumbar(), cervical())) {
  base <- fit_interaction(co, co$meta)
  sc <- lapply(setNames(names(SCORES), names(SCORES)), function(s) unit_score(co, co$meta, s))
  cors[[co$name]] <- data.frame(cohort = co$name, r_homeostatic_activated_units = cor(sc$homeostatic, sc$activated),
                                r_homeostatic_activated_motor_minus_sensory = {
                                  d <- donor_effect(co, base$v, base$meta, sc[c("homeostatic", "activated")])$data
                                  cor(d$d_homeostatic, d$d_activated)
                                })
  fits <- lapply(models, function(m) donor_effect(co, base$v, base$meta, if (length(m)) sc[m] else NULL))
  for (m in names(models)) {
    s <- fits[[m]]$summary
    fp <- if (m %in% c("microglia", "homeostatic", "activated")) w70$fry_p[w70$cohort == co$name & w70$score == m & w70$gene_set == "up"] else NA
    if (m == "unadjusted") fp <- base$fry_p
    if (m == "homeostatic_plus_activated") {
      meta2 <- base$meta; meta2$hom <- sc$homeostatic[meta2$unit]; meta2$act <- sc$activated[meta2$unit]
      fp <- fit_interaction(co, meta2, c("hom", "act"))$fry_p
    }
    tab[[paste(co$name, m)]] <- data.frame(cohort = co$name, model = m, fry_p = fp, s[, !grepl("^(coef|p)_", names(s))],
      coef_homeostatic = if ("coef_homeostatic" %in% names(s)) s$coef_homeostatic else NA,
      coef_activated = if ("coef_activated" %in% names(s)) s$coef_activated else NA,
      coef_microglia = if ("coef_microglia" %in% names(s)) s$coef_microglia else NA,
      attenuation = 1 - s$beta / fits$unadjusted$summary$beta)
  }
  # Donor bootstrap of attenuation, stratified by disease, on the donor-level data.
  d_all <- fits$homeostatic_plus_activated$data
  d_all <- merge(d_all, donor_effect(co, base$v, base$meta, sc["microglia"])$data[, c("donor", "d_microglia")], by = "donor")
  rhs0 <- paste("delta ~ disease", co$rhs_donor)
  beta_of <- function(d, extra) {
    f <- paste(rhs0, if (length(extra)) paste("+", paste0("d_", extra, collapse = " + ")) else "")
    cf <- coef(lm(as.formula(f), data = d))
    cf["diseaseALS"]
  }
  strata <- split(seq_len(nrow(d_all)), d_all$disease)
  b <- replicate(N_BOOT, {
    i <- unlist(lapply(strata, function(ix) ix[sample.int(length(ix), length(ix), replace = TRUE)]))
    d <- d_all[i, ]
    if (length(unique(d$sex)) < 2 && nzchar(co$rhs_donor)) return(rep(NA, 4))
    b0 <- beta_of(d, character(0))
    sapply(list("microglia", "homeostatic", "activated", c("homeostatic", "activated")), function(e) 1 - beta_of(d, e) / b0)
  })
  boot[[co$name]] <- data.frame(cohort = co$name, model = c("microglia", "homeostatic", "activated", "homeostatic_plus_activated"),
                                boot_n_valid = rowSums(!is.na(b)),
                                attenuation_ci_low = apply(b, 1, quantile, 0.025, na.rm = TRUE),
                                attenuation_ci_high = apply(b, 1, quantile, 0.975, na.rm = TRUE))
}
tab <- merge(do.call(rbind, tab), do.call(rbind, boot), by = c("cohort", "model"), all.x = TRUE)
tab <- tab[order(tab$cohort, match(tab$model, names(models))), ]
cors <- do.call(rbind, cors)
write.table(tab, file.path(out, "w78_adjusted_interaction_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cors, file.path(out, "w78_score_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 3, row.names = FALSE)
print(cors, digits = 3, row.names = FALSE)

# ---- NYGC spinal-cord bulk: W55 primary design with split myeloid scores ----
w78_out <- out
source(file.path(script_dir, "run_w55_nygc_bulk_holdout.R"))
bulk_scores <- list(
  homeostatic = symbols_to_ensg(c("P2RY12", "CX3CR1", "TMEM119")),
  activated = symbols_to_ensg(c("CD68", "TREM2", "TYROBP", "CD163", "ITGAX")),
  vascular = symbols_to_ensg(c("CLDN5", "PECAM1", "VWF", "PDGFRB")))
stopifnot(!any(unlist(bulk_scores) %in% unlist(modules)))
designs <- list(W55_primary = list(), homeostatic = bulk_scores["homeostatic"], activated = bulk_scores["activated"],
                homeostatic_plus_activated = bulk_scores[c("homeostatic", "activated")],
                homeostatic_activated_vascular = bulk_scores)
bulk <- do.call(rbind, lapply(names(designs), function(dn) {
  r <- fit_region("spinal_cord", extra_markers = designs[[dn]])$sets
  cbind(design = dn, r[r$module == "up", c("region", "module", "n_samples", "n_als_donors", "n_control_donors",
                                           "n_module_genes_tested", "fry_direction", "fry_p", "camera_p", "median_logFC")])
}))
ref <- read.delim(file.path(root, "results", "W55_NYGC_bulk_holdout", "w55_primary_module_tests.tsv"))
ref_p <- ref$fry_p[ref$region == "spinal_cord" & ref$module == "up"]
if (abs(bulk$fry_p[1] - ref_p) / ref_p > 1e-3) stop("W55 spinal-cord up does not reproduce: ", bulk$fry_p[1], " vs ", ref_p)
write.table(bulk, file.path(w78_out, "w78_nygc_spinal_split_myeloid.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(bulk, digits = 3, row.names = FALSE)
