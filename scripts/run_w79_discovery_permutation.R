#!/usr/bin/env Rscript

# W79 (Amendment 19): label-permutation null for the discovery model (W33 design,
# 18 GSE330130 motor-cortex astrocyte libraries, 11 ALS / 7 control). For every
# assignment of 7 control labels, re-fit TMM-voom-limma and record the number of
# FDR < 0.05 genes, the minimum P and the fry P of the frozen up/down modules.

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(parallel)
})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "p01_paths.R"))
root <- p01_project_root()
res <- file.path(root, "results")
out <- file.path(res, "W79_discovery_permutation")
dir.create(out, showWarnings = FALSE)
CORES <- as.integer(Sys.getenv("W79_CORES", "1"))
N_RANDOM <- 5000
set.seed(20261205)

audit <- read.delim(file.path(res, "W33_synapse_resolved_diagnosis_sensitivity", "MTC_Astrocyte_RNA.library_label_audit.tsv"), stringsAsFactors = FALSE)
s <- audit[audit$used_in_w33 %in% c(TRUE, "TRUE"), ]
prog <- read.delim(file.path(res, "W62_discovery_confounder_audit", "w62_discovery_libraries.tsv"), stringsAsFactors = FALSE)
s$programme <- prog$programme[match(s$library, prog$library)]
stopifnot(nrow(s) == 18, !anyNA(s$programme))
tab <- read.delim(gzfile(file.path(root, "intermediate", "W01_RNA_DE", "GSE330130_MTC_RNA", "Astrocyte", "counts.tsv.gz")), check.names = FALSE)
counts <- as.matrix(tab[, s$sample_col]); rownames(counts) <- tab$gene_id
s$sex <- factor(s$sex); s$tissue_subregion <- factor(s$tissue_subregion)
s$age <- as.numeric(s$age); s$PMI <- as.numeric(s$PMI)
seed <- file.path(res, "W34_synapse_resolved_regulatory_reanalysis", "inputs", "rna_seed_lists")
modules <- lapply(c(up = "up", down = "down"), function(d) read.delim(file.path(seed, paste0("GSE330130_MTC_RNA__Astrocyte.FDR05_logFC025_", d, ".tsv")))$gene_id)

fit_labels <- function(is_als) {
  d <- s
  d$disease <- factor(ifelse(is_als, "ALS", "Control"), levels = c("Control", "ALS"))
  design <- model.matrix(~ disease + age + sex + PMI + tissue_subregion, data = d)
  if (qr(design)$rank < ncol(design)) return(c(n_fdr05 = NA, min_p = NA, fry_up = NA, fry_down = NA, up_dir = NA, down_dir = NA))
  y <- DGEList(counts = counts)
  y <- calcNormFactors(y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE], method = "TMM")
  v <- voom(y, design)
  fit <- eBayes(lmFit(v, design), trend = TRUE)
  p <- fit$p.value[, "diseaseALS"]
  idx <- lapply(modules, intersect, rownames(v))
  fr <- fry(v, index = idx, design = design, contrast = "diseaseALS", sort = "none")
  c(n_fdr05 = sum(p.adjust(p, "BH") < 0.05), min_p = min(p), fry_up = fr["up", "PValue"], fry_down = fr["down", "PValue"],
    up_dir = as.numeric(fr["up", "Direction"] == "Up"), down_dir = as.numeric(fr["down", "Direction"] == "Down"))
}

observed <- fit_labels(s$disease_binary_w33 == "ALS")
if (observed[["n_fdr05"]] != 29) stop("observed model does not reproduce W33 (29 FDR < 0.05 genes): ", observed[["n_fdr05"]])
cat("observed:", paste(names(observed), signif(observed, 4), collapse = "  "), "\n")

# All C(18, 7) control sets; programme-preserving subset keeps the observed control count per programme.
ctrl_sets <- combn(18, 7, simplify = FALSE)
obs_ctrl <- which(s$disease_binary_w33 == "Control")
obs_by_prog <- table(factor(s$programme[obs_ctrl], levels = sort(unique(s$programme))))
t0 <- Sys.time()
probe <- system.time(fit_labels(seq_len(18) %in% ctrl_sets[[2]] == FALSE))[["elapsed"]]
est_h <- probe * length(ctrl_sets) / CORES / 3600
use <- if (est_h <= 2) seq_along(ctrl_sets) else sort(c(sample(seq_along(ctrl_sets), N_RANDOM)))
cat("single fit", round(probe, 2), "s; estimated", round(est_h, 2), "h for all; running", length(use), "\n")
rows <- mclapply(use, function(i) {
  cs <- ctrl_sets[[i]]
  r <- fit_labels(!seq_len(18) %in% cs)
  bp <- table(factor(s$programme[cs], levels = names(obs_by_prog)))
  c(perm = i, r, programme_preserving = as.numeric(all(bp == obs_by_prog)), is_observed = as.numeric(setequal(cs, obs_ctrl)))
}, mc.cores = CORES)
perm <- as.data.frame(do.call(rbind, rows))
cat("permutations done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

emp <- function(d) {
  d <- d[!is.na(d$n_fdr05), ]
  data.frame(n_perm = nrow(d),
             p_n_fdr05_ge_observed = mean(d$n_fdr05 >= observed[["n_fdr05"]]),
             median_n_fdr05 = median(d$n_fdr05), q95_n_fdr05 = quantile(d$n_fdr05, 0.95),
             p_min_p_le_observed = mean(d$min_p <= observed[["min_p"]]),
             p_fry_up_le_observed = mean(d$fry_up <= observed[["fry_up"]] & d$up_dir == 1),
             p_fry_down_le_observed = mean(d$fry_down <= observed[["fry_down"]] & d$down_dir == 1))
}
summary <- rbind(cbind(set = if (length(use) == length(ctrl_sets)) "all_assignments" else "random_assignments", emp(perm)),
                 cbind(set = "programme_preserving", emp(perm[perm$programme_preserving == 1, ])))
write.table(perm, gzfile(file.path(out, "w79_permutations.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(data.frame(t(observed))), file.path(out, "w79_observed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary, file.path(out, "w79_permutation_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary, digits = 3, row.names = FALSE)
