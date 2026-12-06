#!/usr/bin/env Rscript

# W76 Pineda BA4/BA9 donor dependence (Amendment 18; post hoc, review-prompted).
# Re-runs the W58 age pool, Ulm age correction, module pools, the W60 age >= 70
# sensitivity and the genome-wide consensus with one Pineda contrast per
# analysis: primary BA4 only, S1 BA9 only, S2 one joint donor-blocked contrast.
# The original W58 handling (BA4 + BA9) is re-run first and must reproduce the
# committed W58, W60 and W61 outputs.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "w58_cohort_fits.R"))
suppressPackageStartupMessages(library(parallel))

w76 <- file.path(res_dir, "W76_pineda_dependence")
dir.create(w76, showWarnings = FALSE)
CORES <- as.integer(Sys.getenv("W76_CORES", "1"))
AGE_MIN <- 70
TOL <- 1e-8
log_con <- file(file.path(w76, "w76_model.log"), open = "wt")
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  writeLines(msg, log_con)
  flush(log_con)
}
save_tsv <- function(x, name) {
  path <- file.path(w76, name)
  write.table(x, if (endsWith(name, ".gz")) gzfile(path) else path, sep = "\t", quote = FALSE, row.names = FALSE)
}
check <- function(ok, what) {
  if (!isTRUE(ok)) stop("reproduction check failed: ", what)
  say("check passed: ", what)
}

# ---- S2: one joint Pineda contrast over BA4 and BA9 units, blocked on donor ----
fit_pineda_joint <- function(a, b) {
  keep <- c("unit", "donor", "disease", "age", "sex")
  s <- rbind(cbind(a$s[, keep], region = "BA4"), cbind(b$s[, keep], region = "BA9"))
  shared <- s[s$donor %in% intersect(a$s$donor, b$s$donor), ]
  stopifnot(all(tapply(shared$age, shared$donor, function(x) diff(range(x))) < 1e-8),
            all(tapply(shared$sex, shared$donor, function(x) length(unique(x))) == 1))
  s$disease <- factor(s$disease, levels = c("Control", "ALS"))
  s$sex <- factor(s$sex)
  s$region <- factor(s$region)
  stopifnot(identical(rownames(a$counts), rownames(b$counts)))
  counts <- cbind(a$counts[, a$s$unit, drop = FALSE], b$counts[, b$s$unit, drop = FALSE])
  design <- model.matrix(~ disease + region + age + sex, data = s)
  y <- DGEList(counts = counts)
  y <- calcNormFactors(y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE], method = "TMM")
  v <- voom(y, design)
  cons <- duplicateCorrelation(v, design, block = s$donor)$consensus.correlation
  v <- voom(y, design, block = s$donor, correlation = cons)
  cons <- duplicateCorrelation(v, design, block = s$donor)$consensus.correlation
  fit <- eBayes(lmFit(v, design, block = s$donor, correlation = cons), trend = TRUE)
  coef_table <- function(coef) {
    data.frame(gene = rownames(fit), logFC = fit$coefficients[, coef], SE = fit$stdev.unscaled[, coef] * sqrt(fit$s2.post),
               P = fit$p.value[, coef], AveExpr = fit$Amean, stringsAsFactors = FALSE)
  }
  # Module scores: unit scores centred within region, then averaged per donor.
  mod <- do.call(rbind, lapply(names(seeds), function(m) {
    g <- intersect(seeds[[m]]$gene_id, rownames(v))
    unit_score <- colMeans(v$E[g, , drop = FALSE])
    unit_score <- unit_score - ave(unit_score, s$region)
    dd <- aggregate(data.frame(score = unit_score), by = list(donor = s$donor), FUN = mean)
    dd <- merge(dd, s[!duplicated(s$donor), c("donor", "disease", "age", "sex")], by = "donor")
    lmf <- lm(score ~ disease + age + sex, data = dd)
    sig <- summary(lmf)$sigma
    cf <- summary(lmf)$coefficients
    data.frame(cohort = "Pineda_joint", region = "cortex_BA4_BA9", module = m, n_genes = length(g),
               n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"),
               d = cf["diseaseALS", 1] / sig, se_d = cf["diseaseALS", 2] / sig,
               age_std = cf["age", 1] / sig, se_age_std = cf["age", 2] / sig)
  }))
  say("joint Pineda: ", nrow(s), " units, ", length(unique(s$donor)), " donors, consensus correlation ", signif(cons, 3))
  list(name = "Pineda_joint", region = "cortex_BA4_BA9", disease = coef_table("diseaseALS"), age = coef_table("age"), module = mod)
}

# ---- cohort fits ----
cohorts <- list(load_li(), load_ulm(), load_pineda_ba4(), load_pineda_ba9(), load_zelic(), load_discovery())
fits <- lapply(cohorts, fit_cohort)
names(fits) <- vapply(fits, `[[`, "", "name")
pa <- cohorts[[3]]; pb <- cohorts[[4]]
say("Pineda BA4 donors ", length(unique(pa$s$donor)), ", BA9 donors ", length(unique(pb$s$donor)),
    ", shared ", length(intersect(pa$s$donor, pb$s$donor)))
fits$Pineda_joint <- fit_pineda_joint(pa, pb)
mod <- do.call(rbind, lapply(fits, `[[`, "module"))

committed_eff <- read.delim(file.path(res_dir, "W58_multicohort_meta", "w58_module_effects_by_cohort.tsv"))
chk <- merge(mod, committed_eff, by = c("cohort", "module"), suffixes = c("", "_w58"))
check(nrow(chk) == 12 && max(abs(chk$d - chk$d_w58), abs(chk$se_d - chk$se_d_w58)) < TOL, "per-cohort module effects equal W58")

# Pineda handling: which cohort names stand in for "the Pineda contrast(s)".
handlings <- list(
  w58_original = c("Pineda_BA4_2019", "Pineda_BA9_210526"),
  primary_BA4 = "Pineda_BA4_2019",
  S1_BA9 = "Pineda_BA9_210526",
  S2_joint = "Pineda_joint"
)
non_pineda_age <- c("Li2023_BA4", "Zelic_cervicalSC", "NYGC_MTC_discovery")

# ---- 1. module-level age pool and Ulm correction ----
correct_ulm <- function(u, b) {
  data.frame(module = u$module, d_raw = u$d, se_raw = u$se_d, beta_age_std = b$beta_age_std, se_beta_age_std = b$se_beta_age_std,
             d = u$d - b$beta_age_std * DELTA_AGE_ULM, se_d = sqrt(u$se_d^2 + DELTA_AGE_ULM^2 * b$se_beta_age_std^2))
}
age_pool <- do.call(rbind, lapply(names(handlings), function(h) do.call(rbind, lapply(names(seeds), function(m) {
  a <- mod[mod$module == m & mod$cohort %in% c(non_pineda_age, handlings[[h]]), ]
  r <- rma(yi = a$age_std, sei = a$se_age_std, method = "REML")
  data.frame(handling = h, module = m, k = r$k, cohorts = paste(a$cohort, collapse = ";"),
             beta_age_std = as.numeric(r$b), se_beta_age_std = r$se, tau2 = r$tau2, I2 = r$I2)
}))))
w58_age <- read.delim(file.path(res_dir, "W58_multicohort_meta", "w58_module_age_effect_pool.tsv"))
x <- merge(age_pool[age_pool$handling == "w58_original", ], w58_age, by = "module", suffixes = c("", "_w58"))
check(max(abs(x$beta_age_std - x$beta_age_std_w58), abs(x$se_beta_age_std - x$se_beta_age_std_w58)) < TOL, "age pool equals W58")

ulm_raw <- mod[mod$cohort == "Ulm_M1", ]
ulm_corr <- do.call(rbind, lapply(names(handlings), function(h) {
  b <- age_pool[age_pool$handling == h, ]
  cbind(handling = h, correct_ulm(ulm_raw[match(b$module, ulm_raw$module), ], b))
}))

# ---- 2-3. module pools: z test, Knapp-Hartung, prediction interval, leave-one-out ----
pool_one <- function(a, label, h, m) {
  z <- rma(yi = a$d, sei = a$se_d, method = "REML")
  hk <- rma(yi = a$d, sei = a$se_d, method = "REML", test = "knha")
  pr <- predict(z)
  loo <- leave1out(z)
  hit <- function(r) (if (m == "up") r$b > 0 else r$b < 0) & (r$ci.lb > 0 | r$ci.ub < 0)
  list(meta = data.frame(pool = label, handling = h, module = m, k = z$k, cohorts = paste(a$cohort, collapse = ";"),
                         pooled_d = as.numeric(z$b), z_ci_low = z$ci.lb, z_ci_high = z$ci.ub, z_p = z$pval,
                         hksj_ci_low = hk$ci.lb, hksj_ci_high = hk$ci.ub, hksj_p = hk$pval, pi_low = pr$pi.lb, pi_high = pr$pi.ub,
                         tau2 = z$tau2, I2 = z$I2, loo_min_d = min(loo$estimate), loo_max_p = max(loo$pval),
                         criterion_met_z = hit(z), criterion_met_hksj = hit(hk)),
       loo = data.frame(pool = label, handling = h, module = m, dropped = a$cohort, d_without = loo$estimate,
                        ci_low = loo$ci.lb, ci_high = loo$ci.ub, p = loo$pval))
}
effects_for <- function(h, m) {
  u <- ulm_corr[ulm_corr$handling == h & ulm_corr$module == m, ]
  rbind(mod[mod$module == m, c("cohort", "d", "se_d")], data.frame(cohort = "Ulm_M1_agecorrected", d = u$d, se_d = u$se_d))
}
pool_defs <- function(h) {
  p <- handlings[[h]]
  list(primary_motor = c("Li2023_BA4", "Ulm_M1_agecorrected", "Pineda_BA4_2019"),
       all_cohort = c("Li2023_BA4", "Ulm_M1_agecorrected", p, "Zelic_cervicalSC"),
       motor_ulm_uncorrected = c("Li2023_BA4", "Ulm_M1", "Pineda_BA4_2019"),
       all_cohort_ulm_uncorrected = c("Li2023_BA4", "Ulm_M1", p, "Zelic_cervicalSC"))
}
pools <- list()
for (h in names(handlings)) for (pl in names(pool_defs(h))) for (m in names(seeds)) {
  e <- effects_for(h, m)
  set <- pool_defs(h)[[pl]]
  a <- e[match(set, e$cohort), ]
  stopifnot(!anyNA(a$d))
  pools[[paste(h, pl, m)]] <- pool_one(a, pl, h, m)
}
module_meta <- do.call(rbind, lapply(pools, `[[`, "meta"))
module_loo <- do.call(rbind, lapply(pools, `[[`, "loo"))

w61 <- read.delim(file.path(res_dir, "W61_small_k_meta_inference", "w61_small_k_meta_inference.tsv"))
map61 <- c(primary_motor = "primary_motor_independent", all_cohort = "secondary_all_independent",
           motor_ulm_uncorrected = "sens_motor_ulm_uncorrected", all_cohort_ulm_uncorrected = "sens_all_ulm_uncorrected")
x <- module_meta[module_meta$handling == "w58_original", ]
x$pool61 <- map61[x$pool]
x <- merge(x, w61, by.x = c("pool61", "module"), by.y = c("pool", "module"), suffixes = c("", "_w61"))
check(nrow(x) == 8 && max(abs(x$pooled_d - x$pooled_d_w61), abs(x$z_p - x$z_p_w61), abs(x$hksj_p - x$hksj_p_w61)) < TOL,
      "w58_original pools equal W58/W61 (z and Knapp-Hartung)")

# Decomposition of the primary-pool change: only the Ulm correction differs between handlings.
base <- module_meta[module_meta$handling == "w58_original" & module_meta$pool == "primary_motor", ]
decomp <- do.call(rbind, lapply(names(handlings)[-1], function(h) do.call(rbind, lapply(names(seeds), function(m) {
  u0 <- ulm_corr[ulm_corr$handling == "w58_original" & ulm_corr$module == m, ]
  u1 <- ulm_corr[ulm_corr$handling == h & ulm_corr$module == m, ]
  p1 <- module_meta[module_meta$handling == h & module_meta$pool == "primary_motor" & module_meta$module == m, ]
  p0 <- base[base$module == m, ]
  data.frame(handling = h, module = m, beta_age_w58 = u0$beta_age_std, beta_age_new = u1$beta_age_std,
             ulm_d_w58 = u0$d, ulm_d_new = u1$d, ulm_se_w58 = u0$se_d, ulm_se_new = u1$se_d,
             pooled_d_w58 = p0$pooled_d, pooled_d_new = p1$pooled_d, z_p_w58 = p0$z_p, z_p_new = p1$z_p,
             hksj_p_w58 = p0$hksj_p, hksj_p_new = p1$hksj_p)
}))))

save_tsv(age_pool, "w76_age_pool.tsv")
save_tsv(ulm_corr, "w76_ulm_corrected_effects.tsv")
save_tsv(module_meta, "w76_module_meta.tsv")
save_tsv(module_loo, "w76_module_meta_loo.tsv")
save_tsv(decomp, "w76_primary_pool_decomposition.tsv")
save_tsv(mod, "w76_module_effects_by_cohort.tsv")
say("module pools written")

# ---- 4. age >= 70 sensitivity (W60): one Pineda region at a time ----
age70_fit <- function(cohort, m) {
  dd <- fits[[cohort]]$scores
  dd <- dd[dd$module == m & dd$age >= AGE_MIN, ]
  dd$disease <- factor(dd$disease, levels = c("Control", "ALS"))
  lmf <- lm(score ~ disease + age + sex, data = dd)
  sig <- summary(lmf)$sigma
  cf <- summary(lmf)$coefficients
  data.frame(cohort = cohort, module = m, n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"),
             beta_age_std = cf["age", 1] / sig, se_beta_age_std = cf["age", 2] / sig)
}
age70 <- list()
for (h in c("primary_BA4", "S1_BA9")) for (m in names(seeds)) {
  b <- age70_fit(handlings[[h]], m)
  u <- correct_ulm(ulm_raw[ulm_raw$module == m, ], b)
  e <- rbind(mod[mod$module == m, c("cohort", "d", "se_d")], data.frame(cohort = "Ulm_M1_agecorrected", d = u$d, se_d = u$se_d))
  a <- e[match(c("Li2023_BA4", "Ulm_M1_agecorrected", "Pineda_BA4_2019"), e$cohort), ]
  r <- pool_one(a, "primary_motor", h, m)$meta
  age70[[paste(h, m)]] <- cbind(age_source = paste0(handlings[[h]], "_age70"), n_als_age = b$n_als, n_control_age = b$n_control,
                                beta_age_std = b$beta_age_std, se_beta_age_std = b$se_beta_age_std, ulm_d = u$d, ulm_se = u$se_d, r)
}
age70 <- do.call(rbind, age70)
w60 <- read.delim(file.path(res_dir, "W60_age70_sensitivity", "w60_module_meta.tsv"))
w60 <- w60[w60$estimate == "secondary_age70_BA4_only" & w60$pool == "primary_motor_independent", ]
x <- merge(age70[age70$handling == "primary_BA4", ], w60, by = "module", suffixes = c("", "_w60"))
check(nrow(x) == 2 && max(abs(x$pooled_d - x$pooled_d_w60), abs(x$z_p - x$p)) < TOL, "BA4-only age >= 70 pool equals W60")
save_tsv(age70, "w76_age70_meta.tsv")

# ---- 5. genome-wide consensus (W58 A4.3/A4.4 functions, one Pineda contrast) ----
rma_safe <- function(yi, sei) {
  r <- tryCatch(rma(yi = yi, sei = sei, method = "REML"), error = function(e) NULL)
  if (is.null(r)) r <- tryCatch(rma(yi = yi, sei = sei, method = "DL"), error = function(e) NULL)
  r
}
by_gene <- function(long, f) {
  parts <- split(long, long$gene)
  do.call(rbind, mclapply(parts, f, mc.cores = CORES))
}
age_gene_pool <- function(age_set) {
  long <- do.call(rbind, lapply(age_set, function(n) cbind(cohort = n, fits[[n]]$age)))
  by_gene(long, function(a) {
    if (nrow(a) < 3) return(NULL)
    r <- rma_safe(a$logFC, a$SE)
    if (is.null(r)) return(NULL)
    data.frame(gene = a$gene[1], beta_age = as.numeric(r$b), se_beta_age = r$se)
  })
}
gene_meta <- function(long, min_k) {
  res <- by_gene(long, function(a) {
    if (nrow(a) < min_k) return(NULL)
    r <- rma_safe(a$logFC, a$SE)
    if (is.null(r)) return(NULL)
    data.frame(gene = a$gene[1], k = nrow(a), meta_logFC = as.numeric(r$b), meta_se = r$se, meta_p = r$pval,
               I2 = r$I2, frac_same_sign = mean(sign(a$logFC) == sign(as.numeric(r$b))))
  })
  res$meta_BH <- p.adjust(res$meta_p, method = "BH")
  res
}
consensus_run <- function(label, long, min_k) {
  main <- gene_meta(long, min_k)
  loo_bh <- sapply(unique(long$cohort), function(drop) {
    g <- gene_meta(long[long$cohort != drop, ], max(3, min_k - 1))
    setNames(g$meta_BH, g$gene)[main$gene]
  })
  main$loo_max_BH <- apply(loo_bh, 1, function(x) if (all(is.na(x))) NA else max(x, na.rm = FALSE))
  main$consensus <- main$meta_BH < 0.05 & main$frac_same_sign >= 2 / 3 & !is.na(main$loo_max_BH) & main$loo_max_BH < 0.10
  main$analysis <- label
  main
}
gm_all <- list()
for (h in names(handlings)) {
  p <- handlings[[h]]
  ag <- age_gene_pool(c(non_pineda_age, p))
  ug <- merge(fits$Ulm_M1$disease, ag, by = "gene")
  ug$logFC <- ug$logFC - ug$beta_age * DELTA_AGE_ULM
  ug$SE <- sqrt(ug$SE^2 + DELTA_AGE_ULM^2 * ug$se_beta_age^2)
  long_of <- function(nm) do.call(rbind, lapply(nm, function(n) {
    tab <- if (n == "Ulm_M1") ug[, c("gene", "logFC", "SE", "P", "AveExpr")] else fits[[n]]$disease
    cbind(cohort = n, tab)
  }))
  orig <- h == "w58_original"
  runs <- list(
    i_with_discovery = list(cohorts = c("Li2023_BA4", "Ulm_M1", p, "Zelic_cervicalSC", "NYGC_MTC_discovery"), min_k = if (orig) 4 else 3),
    ii_without_discovery = list(cohorts = c("Li2023_BA4", "Ulm_M1", p, "Zelic_cervicalSC"), min_k = if (orig) 4 else 3),
    iii_motor_cortex = list(cohorts = c("NYGC_MTC_discovery", "Li2023_BA4", "Ulm_M1", "Pineda_BA4_2019"), min_k = 4)
  )
  for (r in names(runs)) {
    t0 <- Sys.time()
    g <- consensus_run(r, long_of(runs[[r]]$cohorts), runs[[r]]$min_k)
    g$handling <- h
    gm_all[[paste(h, r)]] <- g
    say(h, " ", r, ": ", nrow(g), " genes tested, ", sum(g$consensus), " consensus (",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  }
}
gm <- do.call(rbind, gm_all)
gm$symbol <- gene_map$Gene[match(gm$gene, gene_map$ENSEMBL)]
gm$direction <- ifelse(gm$meta_logFC > 0, "up", "down")

w58_gm <- read.delim(gzfile(file.path(res_dir, "W58_multicohort_meta", "w58_genome_wide_meta.tsv.gz")))
w58_map <- c(i_all_six = "i_with_discovery", ii_without_discovery = "ii_without_discovery", iii_motor_cortex = "iii_motor_cortex")
w58_gm$analysis <- w58_map[w58_gm$analysis]
x <- merge(gm[gm$handling == "w58_original", ], w58_gm, by = c("analysis", "gene"), suffixes = c("", "_w58"))
check(nrow(x) == nrow(w58_gm) && max(abs(x$meta_p - x$meta_p_w58)) < 1e-6 && all(x$consensus == x$consensus_w58),
      "w58_original genome-wide meta equals W58")
save_tsv(gm, "w76_genome_wide_meta.tsv.gz")
save_tsv(gm[gm$consensus, ], "w76_consensus_genes.tsv")

# Overlap of each handling's consensus with the W58 (original) consensus, per run.
overlap <- do.call(rbind, lapply(split(gm, list(gm$handling, gm$analysis), drop = TRUE), function(g) {
  ref <- gm[gm$handling == "w58_original" & gm$analysis == g$analysis[1] & gm$consensus, ]
  new <- g[g$consensus, ]
  sh <- intersect(new$gene, ref$gene)
  data.frame(handling = g$handling[1], analysis = g$analysis[1], n_tested = nrow(g), n_consensus = nrow(new),
             n_up = sum(new$direction == "up"), n_down = sum(new$direction == "down"), n_w58 = nrow(ref), n_shared = length(sh),
             jaccard = length(sh) / length(union(new$gene, ref$gene)),
             same_direction_shared = mean(new$direction[match(sh, new$gene)] == ref$direction[match(sh, ref$gene)]))
}))
save_tsv(overlap, "w76_consensus_overlap.tsv")

# ---- 6. revised consensus signatures and the W59 NYGC tests ----
# Loader samples are read before W55 is sourced, because W55 redefines `out`.
li_s <- load_li()$s
zel_s <- load_zelic()$s
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "run_w55_nygc_bulk_holdout.R"))
extra <- list(
  myeloid_act = symbols_to_ensg(c("CD68", "TREM2", "TYROBP", "SPP1", "CD163", "ITGAX")),
  vascular = symbols_to_ensg(c("CLDN5", "PECAM1", "VWF", "PDGFRB"))
)
composition_markers <- unlist(c(marker_ensg, extra))
make_signature <- function(h) {
  g <- gm[gm$handling == h & gm$analysis == "ii_without_discovery" & gm$consensus & !gm$gene %in% composition_markers, ]
  g[order(g$direction, g$meta_BH), c("gene", "symbol", "direction", "k", "meta_logFC", "meta_BH")]
}
frozen <- read.delim(file.path(res_dir, "W59_NYGC_consensus_signature_holdout", "w59_frozen_consensus_signature.tsv"))
orig_sig <- make_signature("w58_original")
check(setequal(orig_sig$gene, frozen$gene) && all(orig_sig$direction[match(frozen$gene, orig_sig$gene)] == frozen$direction),
      "w58_original signature equals the frozen W59 signature (158 genes)")

# Fingerprints of signature-defining donors, built as in W59 (W51 sample table for Pineda).
pin_tab <- read.delim(file.path(root, "results/W51_Pineda_BA4_discovery_matched_limma/w51_pineda_astrocyte_pseudobulk_samples.tsv"))
pin_sets <- list(
  Pineda_BA4_2019 = pin_tab[pin_tab$Region == "BA4" & substr(pin_tab$sample_folder, 1, 6) %in% c("191112", "191114") & pin_tab$Condition %in% c("ALS", "PN"), ],
  Pineda_BA9_210526 = pin_tab[pin_tab$Region == "BA9" & startsWith(pin_tab$sample_folder, "210526") & pin_tab$Condition %in% c("ALS", "PN"), ]
)
defining_fp <- function(h) {
  norm_sex <- function(x) toupper(substr(as.character(x), 1, 1))
  fp <- function(dx, sex, age) data.frame(dx = dx, sex = norm_sex(sex), age = as.numeric(age))
  pins <- if (h == "S2_joint") names(pin_sets) else handlings[[h]]
  d <- rbind(fp(li_s$disease, li_s$sex, li_s$age),
             do.call(rbind, lapply(pins, function(n) fp(ifelse(pin_sets[[n]]$Condition == "PN", "Control", "ALS"), pin_sets[[n]]$Sex, pin_sets[[n]]$age))),
             fp(zel_s$disease, zel_s$sex, zel_s$age))
  d[!is.na(d$age), ]
}
overlap_donors <- function(h) {
  defining <- defining_fp(h)
  nd <- samples_all[!duplicated(samples_all$donor_id), ]
  nfp <- data.frame(dx = ifelse(nd$disease_group == "Control", "Control", "ALS"), sex = toupper(substr(as.character(nd$sex_call), 1, 1)), age = as.numeric(nd$age))
  hit <- vapply(seq_len(nrow(nfp)), function(i) {
    x <- nfp[i, ]
    if (is.na(x$age)) return(FALSE)
    age_ok <- abs(defining$age - x$age) <= 1 | (x$age == 90 & defining$age >= 89)
    any(defining$dx == x$dx & defining$sex == x$sex & age_ok)
  }, logical(1))
  nd$donor_id[hit]
}
w59_tests <- list(); w59_concord <- list()
samples_full <- samples_all
for (h in c("w58_original", "primary_BA4", "S1_BA9", "S2_joint")) {
  sig <- make_signature(h)
  f <- file.path(w76, paste0("w76_frozen_consensus_signature_", h, ".tsv"))
  write.table(sig, f, sep = "\t", quote = FALSE, row.names = FALSE)
  say("frozen signature ", h, ": ", sum(sig$direction == "up"), " up, ", sum(sig$direction == "down"), " down, sha256 ",
      sub(" .*$", "", system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE)))
  sets <- list(up_consensus = sig$gene[sig$direction == "up"], down_consensus = sig$gene[sig$direction == "down"])
  excl <- overlap_donors(h)
  designs <- list(`1_primary_W55_design` = list(extra = list(), drop = character(0)),
                  `2_secondary_myeloid_vascular` = list(extra = extra, drop = character(0)),
                  `3_sensitivity_signature_cohort_overlap_excluded` = list(extra = list(), drop = excl))
  for (dn in names(designs)) {
    samples_all <- samples_full[!samples_full$donor_id %in% designs[[dn]]$drop, ]
    rows <- lapply(c("motor_cortex", "spinal_cord"), function(region) fit_region(region, extra_markers = designs[[dn]]$extra, gene_sets = sets))
    st <- do.call(rbind, lapply(rows, `[[`, "sets"))
    st$fry_BH <- p.adjust(st$fry_p, method = "BH")
    st$direction_met <- (startsWith(st$module, "up") & st$fry_direction == "Up") | (startsWith(st$module, "down") & st$fry_direction == "Down")
    st$confirmed_region <- st$direction_met & st$fry_BH < 0.05
    w59_tests[[paste(h, dn)]] <- cbind(handling = h, analysis = dn, n_overlap_excluded = length(designs[[dn]]$drop), st)
    if (dn == "1_primary_W55_design") {
      genes <- do.call(rbind, lapply(rows, `[[`, "genes"))
      w59_concord[[h]] <- do.call(rbind, lapply(split(genes, list(genes$region, genes$module), drop = TRUE), function(g) {
        k <- sum(sign(g$logFC) == if (startsWith(g$module[1], "up")) 1 else -1)
        data.frame(handling = h, region = g$region[1], module = g$module[1], n_genes = nrow(g), n_expected_sign = k,
                   frac_expected_sign = k / nrow(g), binom_p_one_sided = binom.test(k, nrow(g), 0.5, alternative = "greater")$p.value)
      }))
    }
  }
  samples_all <- samples_full
}
w59_tests <- do.call(rbind, w59_tests)
w59_ref <- read.delim(file.path(res_dir, "W59_NYGC_consensus_signature_holdout", "w59_signature_tests.tsv"))
x <- merge(w59_tests[w59_tests$handling == "w58_original", ], w59_ref, by = c("analysis", "region", "module"), suffixes = c("", "_w59"))
# Sample sets and gene sets must match exactly. P values are compared with a relative
# tolerance, because spinal-cord fry P values differ in the 4th-7th digit between
# edgeR 4.8.1 (studio) and 4.8.2 (committed W59).
rel <- max(abs(x$fry_p - x$fry_p_w59) / x$fry_p_w59)
say("W59 reproduction: max relative fry P difference ", signif(rel, 3), " (edgeR ", as.character(packageVersion("edgeR")), ")")
check(nrow(x) == nrow(w59_ref) && all(x$n_samples == x$n_samples_w59) &&
      all(x$n_module_genes_tested == x$n_module_genes_tested_w59) && rel < 1e-3, "w58_original W59 tests equal W59")
save_tsv(w59_tests, "w76_w59_tests.tsv")
save_tsv(do.call(rbind, w59_concord), "w76_w59_sign_concordance.tsv")

# ---- 7. reproducibility matrix: inputs are unchanged, so flag the dependent pair ----
repro <- read.delim(file.path(res_dir, "W58_multicohort_meta", "w58_reproducibility_matrix.tsv"))
pair <- c("Pineda_BA4_2019", "Pineda_BA9_210526")
repro$shared_donors <- repro$source %in% pair & repro$target %in% pair
save_tsv(repro, "w76_reproducibility_matrix.tsv")
say("reproducibility summary excluding the Pineda pair:")
capture <- capture.output(print(aggregate(cbind(replicated_fraction, null_mean, empirical_p) ~ source, data = repro[!repro$shared_donors, ], FUN = median), digits = 3))
say(paste(capture, collapse = "\n"))

# ---- console summary ----
say(paste(capture.output(print(age_pool[, c("handling", "module", "k", "beta_age_std", "se_beta_age_std")], digits = 3, row.names = FALSE)), collapse = "\n"))
say(paste(capture.output(print(module_meta[, c("pool", "handling", "module", "k", "pooled_d", "z_ci_low", "z_ci_high", "z_p", "hksj_p", "pi_low", "pi_high")], digits = 3, row.names = FALSE)), collapse = "\n"))
say(paste(capture.output(print(decomp, digits = 3, row.names = FALSE)), collapse = "\n"))
say(paste(capture.output(print(age70[, c("handling", "module", "n_als_age", "n_control_age", "beta_age_std", "pooled_d", "z_p", "hksj_p")], digits = 3, row.names = FALSE)), collapse = "\n"))
say(paste(capture.output(print(overlap, digits = 3, row.names = FALSE)), collapse = "\n"))
say(paste(capture.output(print(w59_tests[, c("handling", "analysis", "region", "module", "n_module_genes_tested", "fry_direction", "fry_p", "fry_BH", "camera_p", "confirmed_region")], digits = 3, row.names = FALSE)), collapse = "\n"))
close(log_con)
