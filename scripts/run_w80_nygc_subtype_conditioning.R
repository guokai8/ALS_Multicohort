#!/usr/bin/env Rscript

# W80 (Amendments 19 and 20): is the frozen ALS-up module association in the NYGC
# bulk hold-out confined to the DANCer ALS-Glia subtype (O'Neill et al. 2025)?
# W55 primary design with the disease term replaced by a group factor
# (Control, ALS-Glia, ALS-non-Glia; then per subtype), blocked fry on donor.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork = FALSE))
source(file.path(script_dir, "run_w55_nygc_bulk_holdout.R"))
out80 <- file.path(root, "results", "W80_nygc_subtype_conditioning")
dir.create(out80, showWarnings = FALSE)

lab <- read.delim(file.path(dirname(script_dir), "metadata", "oneill2025_dancer_subtypes.tsv"), stringsAsFactors = FALSE)
samples_all$dancer <- lab$dancer_subtype[match(samples_all$rna_id, lab$rna_id)]

fit_groups <- function(region, grouping) {
  p <- prepare(region)
  s <- p$s
  sub <- sub("-cord$", "", s$dancer)
  s$group <- if (grouping == "glia_split") {
    ifelse(s$disease == "Control", "Control", ifelse(is.na(sub), NA, ifelse(sub == "ALS-Glia", "ALS_Glia", "ALS_nonGlia")))
  } else if (grouping == "per_subtype") {
    ifelse(s$disease == "Control", "Control", ifelse(is.na(sub), NA, gsub("-", "_", sub)))
  } else {
    ifelse(s$disease == "Control", "Control", ifelse(is.na(sub), NA, "ALS"))
  }
  keep <- !is.na(s$group)
  s <- s[keep, ]
  y <- p$y[, keep]
  s$group <- relevel(factor(s$group), ref = "Control")
  rhs <- c(p$needed, paste0(names(marker_ensg), "_score"))
  design <- model.matrix(as.formula(paste("~ group +", paste(rhs, collapse = " + "))), data = s)
  v <- voom(y, design)
  cor1 <- duplicateCorrelation(v, design, block = s$donor_id)$consensus.correlation
  v <- voom(y, design, block = s$donor_id, correlation = cor1)
  cons <- duplicateCorrelation(v, design, block = s$donor_id)$consensus.correlation
  index <- list(up = intersect(modules$up, rownames(v)), down = intersect(modules$down, rownames(v)))
  coefs <- grep("^group", colnames(design), value = TRUE)
  res <- do.call(rbind, lapply(coefs, function(cf) {
    fr <- fry(v, index = index, design = design, contrast = cf, block = s$donor_id, correlation = cons, sort = "none")
    g <- sub("^group", "", cf)
    data.frame(region = region, grouping = grouping, contrast = paste(g, "- Control"), module = names(index),
               n_samples_group = sum(s$group == g), n_donors_group = length(unique(s$donor_id[s$group == g])),
               n_control_samples = sum(s$group == "Control"), n_control_donors = length(unique(s$donor_id[s$group == "Control"])),
               fry_direction = fr[names(index), "Direction"], fry_p = fr[names(index), "PValue"])
  }))
  scores <- data.frame(region = region, rna_id = s$rna_id, donor_id = s$donor_id, group = s$group, dancer = s$dancer,
                       up_score = colMeans(v$E[index$up, , drop = FALSE]))
  list(res = res, scores = scores)
}

runs <- list()
for (region in c("motor_cortex", "spinal_cord")) for (g in c("labelled_reference", "glia_split", "per_subtype")) runs[[paste(region, g)]] <- fit_groups(region, g)
tab <- do.call(rbind, lapply(runs, `[[`, "res"))
prim <- tab$grouping == "glia_split" & tab$module == "up"
tab$fry_BH_primary <- NA_real_
tab$fry_BH_primary[prim] <- p.adjust(tab$fry_p[prim], method = "BH")
tab$expected_direction <- ifelse(tab$module == "up", "Up", "Down")

scores <- do.call(rbind, lapply(runs[grepl("per_subtype", names(runs))], `[[`, "scores"))
within <- do.call(rbind, lapply(split(scores[scores$group != "Control", ], scores$region[scores$group != "Control"]), function(d) {
  k <- kruskal.test(up_score ~ factor(group), data = d)
  data.frame(region = d$region[1], n = nrow(d), kruskal_p = k$p.value,
             medians = paste(sprintf("%s=%.3f", names(tapply(d$up_score, d$group, median)), tapply(d$up_score, d$group, median)), collapse = "; "))
}))

write.table(tab, file.path(out80, "w80_subtype_contrasts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(scores, file.path(out80, "w80_sample_up_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(within, file.path(out80, "w80_within_als_by_subtype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 3, row.names = FALSE)
print(within, row.names = FALSE)
