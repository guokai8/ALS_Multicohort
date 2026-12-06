#!/usr/bin/env Rscript

# W82 (Amendment 21): does the frozen ALS-up association in the NYGC bulk hold-out
# depend on site of symptom onset? W55 primary design with the disease term replaced
# by Control / ALS_limb / ALS_bulbar; blocked fry on donor, per region and cord level.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, mustWork = FALSE)), "run_w55_nygc_bulk_holdout.R"))
out82 <- file.path(root, "results", "W82_onset_site")
dir.create(out82, showWarnings = FALSE)

fit_onset <- function(region, level = NULL) {
  p <- prepare(region)
  s <- p$s
  y <- p$y
  if (!is.null(level)) {
    keep <- s$tissue_clean == level
    s <- s[keep, ]; y <- y[, keep]
  }
  on <- s$site_of_motor_onset
  s$group <- ifelse(s$disease == "Control", "Control", ifelse(on %in% c("Limb", "Bulbar"), paste0("ALS_", tolower(on)), NA))
  keep <- !is.na(s$group)
  s <- s[keep, ]; y <- y[, keep]
  s <- droplevels(s)  # a cord-level subset can leave an empty factor level (e.g. sex)
  s$group <- relevel(factor(s$group), ref = "Control")
  needed <- if (is.null(level)) p$needed else setdiff(p$needed, "subregion")
  rhs <- c(needed, paste0(names(marker_ensg), "_score"))
  design <- model.matrix(as.formula(paste("~ 0 + group +", paste(rhs, collapse = " + "))), data = s)
  colnames(design) <- make.names(colnames(design))
  v <- voom(y, design)
  cor1 <- duplicateCorrelation(v, design, block = s$donor_id)$consensus.correlation
  v <- voom(y, design, block = s$donor_id, correlation = cor1)
  cons <- duplicateCorrelation(v, design, block = s$donor_id)$consensus.correlation
  contr <- makeContrasts(limb_vs_control = groupALS_limb - groupControl, bulbar_vs_control = groupALS_bulbar - groupControl,
                         limb_vs_bulbar = groupALS_limb - groupALS_bulbar, levels = design)
  index <- list(up = intersect(modules$up, rownames(v)), down = intersect(modules$down, rownames(v)))
  do.call(rbind, lapply(colnames(contr), function(cn) {
    fr <- fry(v, index = index, design = design, contrast = contr[, cn], block = s$donor_id, correlation = cons, sort = "none")
    data.frame(region = region, level = if (is.null(level)) "all" else level, contrast = cn, module = names(index),
               n_limb_donors = length(unique(s$donor_id[s$group == "ALS_limb"])),
               n_bulbar_donors = length(unique(s$donor_id[s$group == "ALS_bulbar"])),
               n_control_donors = length(unique(s$donor_id[s$group == "Control"])),
               fry_direction = fr[names(index), "Direction"], fry_p = fr[names(index), "PValue"])
  }))
}

tab <- rbind(fit_onset("motor_cortex"), fit_onset("spinal_cord"),
             fit_onset("spinal_cord", "Cervical_Spinal_Cord"), fit_onset("spinal_cord", "Lumbar_Spinal_Cord"))
prim <- tab$level == "all" & tab$contrast != "limb_vs_bulbar" & tab$module == "up"
tab$fry_BH_primary <- NA_real_
tab$fry_BH_primary[prim] <- p.adjust(tab$fry_p[prim], method = "BH")
write.table(tab, file.path(out82, "w82_onset_contrasts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, digits = 3, row.names = FALSE)
