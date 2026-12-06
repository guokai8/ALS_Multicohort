# Shared W77/W78 setup: lumbar (W67) and cervical (W68) primary grey-matter
# territory units with the same donors, design and blocking as the original
# interaction tests, plus the donor-level effect-size helper (Amendment 19).

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(Matrix)
})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "p01_paths.R"))
root <- p01_project_root()
res <- file.path(root, "results")
seed <- file.path(res, "W34_synapse_resolved_regulatory_reanalysis", "inputs", "rna_seed_lists")
up_tab <- read.delim(file.path(seed, "GSE330130_MTC_RNA__Astrocyte.FDR05_logFC025_up.tsv"))
SCORES <- list(
  microglia = c("P2RY12", "CX3CR1", "CSF1R", "PTPRC", "CD68", "TREM2", "TYROBP", "CD163", "ITGAX"),
  homeostatic = c("P2RY12", "CX3CR1", "CSF1R", "TMEM119"),
  activated = c("CD68", "TREM2", "TYROBP", "CD163", "ITGAX"))

# Lumbar: W67 inputs, Ensembl rows; module ids are gene_id. Symbols for scores via W66 map.
lumbar <- function(motor = "ventral_horn", sensory = "dorsal_horn", tissue = "LSC", name = "lumbar_GSE330224") {
  inp <- file.path(res, "W67_motor_selectivity", "inputs")
  u <- read.delim(file.path(inp, paste0(tissue, "_territory_units.tsv")), stringsAsFactors = FALSE)
  u$gse330130_donor <- u$gse330130_donor %in% c(TRUE, "True", "TRUE")
  u <- u[u$group %in% c("ALS", "Control") & !u$gse330130_donor & u$lib_size > 0 & !is.na(u$age) &
           u$territory %in% c(motor, sensory), ]
  u <- u[u$donor %in% names(which(table(u$donor) == 2)), ]
  x <- as.matrix(read.delim(gzfile(file.path(inp, paste0(tissue, "_territory_counts.tsv.gz"))), row.names = 1, check.names = FALSE))[, u$unit]
  sym <- read.delim(pipe(paste("gzip -dc", shQuote(file.path(res, "W66_spatial_context", "inputs", paste0(tissue, "_pseudobulk_counts.tsv.gz"))), "| cut -f1,2")))
  meta <- data.frame(unit = u$unit, donor = u$donor, territory = ifelse(u$territory == motor, "motor", "sensory"),
                     disease = ifelse(u$group == "ALS", "ALS", "Control"), sex = u$sex, age = u$age)
  list(name = name, counts = x, meta = meta, rhs = "+ sex + age", rhs_donor = "+ sex + age",
       module = up_tab$gene_id, symbol_of = setNames(sym[[2]], sym[[1]]))
}

# Cervical: W68 inputs, symbol rows; module ids are common_name.
cervical <- function(motor = "anterior_horn", sensory = "other_grey", name = "cervical_GSE288365") {
  inp <- file.path(res, "W68_GSE288365_replication", "inputs")
  x <- as.matrix(readMM(gzfile(file.path(inp, "w68_pseudobulk_counts.mtx.gz"))))
  rownames(x) <- readLines(gzfile(file.path(inp, "w68_genes.txt.gz")))
  colnames(x) <- readLines(file.path(inp, "w68_unit_order.txt"))
  u <- read.delim(file.path(inp, "w68_units.tsv"), stringsAsFactors = FALSE)
  u <- u[u$unit_type == "territory" & u$stratum %in% c(motor, sensory) &
           !u$donor %in% c("NEUVM032BF2", "NEUWD570BTK") & u$lib_size > 0, ]
  u <- u[u$donor %in% names(which(table(u$donor) == 2)), ]
  meta <- data.frame(unit = u$unit, donor = u$donor, territory = ifelse(u$stratum == motor, "motor", "sensory"),
                     disease = ifelse(u$diagnosis == "Control", "Control", "ALS"), sex = u$sex, age = u$age)
  list(name = name, counts = x[, u$unit], meta = meta, rhs = "", rhs_donor = "",
       module = up_tab$common_name, symbol_of = setNames(rownames(x), rownames(x)))
}

prep_meta <- function(meta) {
  meta$disease <- factor(meta$disease, levels = c("Control", "ALS"))
  meta$territory <- factor(meta$territory, levels = c("sensory", "motor"))
  meta$sex <- factor(meta$sex)
  meta
}

# Unit-level marker score on all genes (TMM log-CPM, prior 1, centred), as in W70.
unit_score <- function(co, meta, score_name) {
  y0 <- calcNormFactors(DGEList(counts = co$counts[, meta$unit, drop = FALSE]), method = "TMM")
  lc <- cpm(y0, log = TRUE, prior.count = 1)
  rownames(lc) <- co$symbol_of[rownames(lc)]
  mk <- intersect(SCORES[[score_name]], rownames(lc)[!is.na(rownames(lc))])
  s <- colMeans(lc[mk, , drop = FALSE])
  s - mean(s)
}

# Donor-blocked interaction fry (W67/W68 model, optional extra covariates).
fit_interaction <- function(co, meta, extra = character(0)) {
  meta <- prep_meta(meta)
  rhs <- paste("~ territory * disease", co$rhs, if (length(extra)) paste("+", paste(extra, collapse = " + ")) else "")
  design <- model.matrix(as.formula(rhs), data = meta)
  colnames(design) <- make.names(colnames(design))
  y <- DGEList(counts = co$counts[, meta$unit, drop = FALSE])
  y <- calcNormFactors(y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE], method = "TMM")
  v <- voom(y, design)
  cor1 <- duplicateCorrelation(v, design, block = meta$donor)$consensus.correlation
  v <- voom(y, design, block = meta$donor, correlation = cor1)
  cons <- duplicateCorrelation(v, design, block = meta$donor)$consensus.correlation
  fit <- eBayes(lmFit(v, design, block = meta$donor, correlation = cons), trend = TRUE)
  idx <- list(up = intersect(co$module, rownames(v)))
  # Contrast vector, not the coefficient name, as in W67/W68 (fry P differs slightly otherwise).
  contr <- makeContrasts(interaction = territorymotor.diseaseALS, levels = design)
  fr <- fry(v, index = idx, design = design, contrast = contr[, 1], block = meta$donor, correlation = cons, sort = "none")
  list(v = v, fit = fit, idx = idx, fry_p = fr["up", "PValue"], fry_direction = as.character(fr["up", "Direction"]), meta = meta)
}

# Donor-level interaction: (motor - sensory) module score difference regressed on disease.
donor_effect <- function(co, v, meta, extra_unit = NULL) {
  g <- intersect(co$module, rownames(v))
  meta$score <- colMeans(v$E[g, meta$unit, drop = FALSE])
  if (!is.null(extra_unit)) for (n in names(extra_unit)) meta[[n]] <- extra_unit[[n]][meta$unit]
  diff_of <- function(col) tapply(seq_len(nrow(meta)), meta$donor, function(i) meta[[col]][i][meta$territory[i] == "motor"] - meta[[col]][i][meta$territory[i] == "sensory"])
  dd <- meta[meta$territory == "motor", c("donor", "disease", "sex", "age")]
  dd$delta <- as.numeric(diff_of("score")[dd$donor])
  extra <- names(extra_unit)
  for (n in extra) dd[[paste0("d_", n)]] <- as.numeric(diff_of(n)[dd$donor])
  rhs <- paste("delta ~ disease", co$rhs_donor, if (length(extra)) paste("+", paste0("d_", extra, collapse = " + ")) else "")
  lmf <- lm(as.formula(rhs), data = dd)
  cf <- summary(lmf)$coefficients
  ci <- confint(lmf)["diseaseALS", ]
  out <- data.frame(beta = cf["diseaseALS", 1], se = cf["diseaseALS", 2], ci_low = ci[1], ci_high = ci[2],
                    p = cf["diseaseALS", 4], std_beta = cf["diseaseALS", 1] / summary(lmf)$sigma,
                    n_als = sum(dd$disease == "ALS"), n_control = sum(dd$disease == "Control"), row.names = NULL)
  for (n in extra) {
    k <- paste0("d_", n)
    out[[paste0("coef_", n)]] <- cf[k, 1]
    out[[paste0("p_", n)]] <- cf[k, 4]
  }
  list(summary = out, data = dd)
}
