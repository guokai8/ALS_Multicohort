#!/usr/bin/env Rscript
# NC Fig. S10 | Evidence map with current results (W76-W87 replace the superseded W58/W59 entries).
# Derived from fig6_evidence_map.R. Each box is labelled with the tier of
# evidence behind it; arrows show the order of the analyses, not signalling. All numbers are read
# from committed result tables (W55, W56, W58, W59, W61, W63, W64, W65).

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "fig_common.R"))
out <- new_figure_dir("FigNCS10_evidence_map")
rd <- function(...) read.delim(file.path(RES, ...), check.names = FALSE)
fp <- function(p) if (p < 1e-3) formatC(p, format = "e", digits = 1) else formatC(signif(p, 2), format = "fg")

# ---- numbers from committed tables ----
w55 <- rd("W55_NYGC_bulk_holdout", "w55_primary_module_tests.tsv")
w55_up <- setNames(w55$fry_p[w55$module == "up"], w55$region[w55$module == "up"])
w59 <- rd("W59_NYGC_consensus_signature_holdout", "w59_signature_tests.tsv")
w59 <- w59[w59$analysis == "1_primary_W55_design", ]
w59_p <- setNames(w59$fry_p, paste(w59$region, w59$module))
w61 <- rd("W61_small_k_meta_inference", "w61_small_k_meta_inference.tsv")
w61 <- w61[w61$pool == "primary_motor_independent" & w61$module == "up", ]
w64 <- rd("W64_bulk_published_composition", "w64_set_tests.tsv")
w64 <- w64[w64$design == "a_st7_replaces_markers" & w64$gene_set == "up", ]
w64_p <- setNames(w64$fry_p, w64$region)
w63 <- rbind(rd("W63_pathway_context", "w63_themed_gsea.tsv"), rd("W63_pathway_context", "w63_hallmark_gsea.tsv"))
g <- function(set) w63[w63$pathway == set, ][1, ]
spec <- rd("W56_cell_source_check", "w56_e1_module_gene_specificity.tsv")
w66 <- rd("W66_spatial_context", "w66_set_tests.tsv")
w66 <- w66[w66$analysis == "primary" & w66$unit_type == "whole", ]
w66_p <- setNames(w66$fry_p, paste(w66$tissue, w66$gene_set))
lr66 <- rd("W66_spatial_context", "w66_lr_codetection_summary.tsv")
nul66 <- rd("W66_spatial_context", "post_hoc", "w66_lr_codetection_empirical_null.tsv")
c3p <- setNames(nul66$empirical_p, nul66$tissue)[nul66$pair == "C3-C3AR1"]
w67 <- rd("W67_motor_selectivity", "w67_motor_selectivity_tests.tsv")
w67i <- w67[w67$comparison == "grey_ventral_vs_dorsal_horn" & w67$gene_set == "up" & w67$contrast == "interaction", ]
w68 <- rd("W68_GSE288365_replication", "w68_replication_tests.tsv")
w68i <- w68[w68$analysis == "primary" & w68$comparison == "grey" & w68$gene_set == "up" & w68$contrast == "interaction", ]
w69b <- rd("W69_dose_response_and_combination", "w69b_interaction_combination.tsv")
w69p <- w69b$stouffer_p_one_sided[w69b$gene_set == "up"]
w70 <- rd("W70_microglia_adjusted_territory", "w70_combined_reading.tsv")
w70 <- w70[w70$score == "microglia" & w70$gene_set == "up", ]
w70t <- rd("W70_microglia_adjusted_territory", "w70_adjusted_interaction_tests.tsv")
w70t <- w70t[w70t$score == "microglia" & w70t$gene_set == "up", ]

# ---- column 1: lineage with the highest baseline share of each ALS-up gene (W56 E1, Pineda) ----
share_cols <- grep("^pineda_share_", names(spec), value = TRUE)
up <- spec[spec$module == "up", ]
up$top <- sub("^pineda_share_", "", share_cols[max.col(up[, share_cols], ties.method = "first")])
up$top_share <- apply(up[, share_cols], 1, max)
up$group <- ifelse(up$top %in% c("Excitatory neuron", "Inhibitory neuron", "Oligodendrocyte"), "Neuron / oligodendrocyte", up$top)
lineage_order <- c("Endothelial", "Vascular/Meningeal", "Microglia", "Astrocyte", "OPC", "Neuron / oligodendrocyte")
up <- up[order(match(up$group, lineage_order), -up$top_share), ]
col1 <- do.call(rbind, lapply(lineage_order, function(l) {
  d <- up[up$group == l, ]
  genes <- paste0(d$common_name, " (", sprintf("%.2f", d$top_share), ")")
  body <- paste(vapply(split(genes, ceiling(seq_along(genes) / 2)), paste, "", collapse = ", "), collapse = "\n")
  data.frame(title = paste0(l, ": ", nrow(d), if (nrow(d) == 1) " gene" else " genes"), body = body, tier = "exploratory")
}))

# ---- column 2: what is reproducible (current results) ----
w76m <- rd("W76_pineda_dependence", "w76_module_meta.tsv")
w76m <- w76m[w76m$pool == "primary_motor" & w76m$handling == "primary_BA4" & w76m$module == "up", ]
w76t <- rd("W76_pineda_dependence", "w76_w59_tests.tsv")
w76t <- w76t[w76t$handling == "primary_BA4" & w76t$analysis == "1_primary_W55_design", ]
w76p <- setNames(w76t$fry_BH, paste(w76t$region, w76t$module))
w81 <- rd("W81_myeloid_territory_interaction", "w81_combined.tsv")
w83 <- rd("W83_protein_territory_interaction", "w83_protein_interaction.tsv")
w83 <- w83[w83$summary == "mean", ]; w83p <- setNames(w83$BH_primary_one_sided, w83$protein)
w86 <- rd("W86_lineage_gradients", "w86_combined.tsv")
w86p <- setNames(w86$stouffer_p_one_sided, paste(w86$group, w86$model))
col2 <- data.frame(
  title = c("ALS-up module (15 genes)",
            "Bulk hold-out, frozen module (W55)",
            "Bulk hold-out, 34-gene consensus (W76)",
            "Ventral-horn rise (W67, W68, W77)",
            "Activated-myeloid gradient (W81, W83)",
            "Lineage components (W86)",
            "snRNA-seq synthesis (W76)",
            "Published deconvolution (W64)"),
  body = c("Discovery cohort defines candidates only",
           sprintf("Motor cortex P = %s; spinal cord P = %s", fp(w55_up[["motor_cortex"]]), fp(w55_up[["spinal_cord"]])),
           sprintf("All four primary tests confirmed\nup BH: MC %s, SC %s\ndown BH: MC %s, SC %s",
                   fp(w76p[["motor_cortex up_consensus"]]), fp(w76p[["spinal_cord up_consensus"]]),
                   fp(w76p[["motor_cortex down_consensus"]]), fp(w76p[["spinal_cord down_consensus"]])),
           sprintf("Lumbar: interaction P = %s (BH %s)\nrobust to donor omission\nCervical: P = %s (BH %s)",
                   fp(w67i$fry_p), fp(w67i$fry_BH_primary_family), fp(w68i$fry_p), fp(w68i$fry_BH_primary_family)),
           sprintf("Activated score: combined P = %s\nCD68, HLA-DR protein: BH %s, %s\n(vimentin shows the same gradient)",
                   fp(w81$stouffer_p_one_sided[w81$score == "activated"]), fp(w83p[["CD68"]]), fp(w83p[["HLA_DRA"]])),
           sprintf("Myeloid P = %s; vascular P = %s\nmodule astrocyte genes P = %s",
                   fp(w86p[["myeloid unadjusted"]]), fp(w86p[["vascular unadjusted"]]), fp(w86p[["astrocyte unadjusted"]])),
           sprintf("Shared Pineda donors counted once\nd = %.2f, z-test P = %s; HKSJ P = %s",
                   w76m$pooled_d, fp(w76m$z_p), fp(w76m$hksj_p)),
           sprintf("Motor cortex P = %s (median log2FC %.2f)\nSpinal cord P = %s (median log2FC %.2f)",
                   fp(w64_p[["motor_cortex"]]), w64$median_logFC[w64$region == "motor_cortex"],
                   fp(w64_p[["spinal_cord"]]), w64$median_logFC[w64$region == "spinal_cord"])),
  tier = c("candidate", "confirmed", "confirmed", "exploratory", "exploratory", "exploratory", "not_supported", "model")
)

# ---- column 3: pathway context (W63, preranked GSEA on the discovery-agnostic meta statistic) ----
emt <- g("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"); ecm <- g("GOBP_EXTERNAL_ENCAPSULATING_STRUCTURE_ORGANIZATION")
ifn <- g("HALLMARK_INTERFERON_GAMMA_RESPONSE"); tnf <- g("HALLMARK_TNFA_SIGNALING_VIA_NFKB")
cmp <- g("GOBP_COMPLEMENT_ACTIVATION"); ang <- g("HALLMARK_ANGIOGENESIS")
oxp <- g("HALLMARK_OXIDATIVE_PHOSPHORYLATION"); dna <- g("HALLMARK_DNA_REPAIR")
not_sets <- c("GOBP_ASTROCYTE_ACTIVATION", "GOBP_GLIAL_CELL_ACTIVATION", "GOBP_MAINTENANCE_OF_BLOOD_BRAIN_BARRIER")
col3 <- data.frame(
  title = c("ECM remodelling (up)", "Interferon and NF-κB (up)", "Complement activation (up)", "Angiogenesis (up)",
            "OXPHOS, DNA repair (down)", "Astrocyte/glial activation, BBB upkeep"),
  body = c(sprintf("EMT NES %.2f, FDR %s\nECM organisation FDR %s", emt$NES, fp(emt$padj), fp(ecm$padj)),
           sprintf("IFN-γ FDR %s; TNFα–NF-κB FDR %s", fp(ifn$padj), fp(tnf$padj)),
           sprintf("NES %.2f, FDR %s (C1R, C1S, C3, C1QB, C2)", cmp$NES, fp(cmp$padj)),
           sprintf("NES %.2f, FDR %s", ang$NES, fp(ang$padj)),
           sprintf("NES %.2f and %.2f, FDR %s and %s", oxp$NES, dna$NES, fp(oxp$padj), fp(dna$padj)),
           sprintf("Not enriched (FDR %s–%s)", fp(min(w63$padj[w63$pathway %in% not_sets])),
                   fp(max(w63$padj[w63$pathway %in% not_sets])))),
  tier = c(rep("exploratory", 5), "not_supported")
)

# ---- column 4: candidate communication axes (W65; liana Consensus; no tests) ----
col4 <- data.frame(
  title = c("Complement", "Angiopoietin", "Stem-cell factor", "Ephrin and EGF", "Annexin A1"),
  body = c(sprintf("C3→CR1 higher; C3→C3AR1, LRP1 lower\nC3–C3AR1 co-detected above matched\npairs (W66): SC P = %s, MC P = %s", fp(c3p[["LSC"]]), fp(c3p[["MTC"]])), "ANGPT1→TEK, ITGA5/ITGB1 lower",
           "KITLG→KIT lower; KITLG→EPOR higher", "EFNA5→EPH, EGF→ERBB3/4: mixed",
           "ANXA1→EGFR, DYSF higher"),
  tier = "hypothesis"
)

# ---- layout (1 unit = 1 mm) ----
W <- 183; COL_W <- 41.5; GAP <- (W - 4 * COL_W - 4) / 3
col_x0 <- 2 + (0:3) * (COL_W + GAP)
LINE <- 2.35; TOP <- 78
stack <- function(d, col) {
  n_lines <- lengths(strsplit(d$body, "\n", fixed = TRUE))
  h <- 3.6 + n_lines * LINE + 1.2
  gap <- 1.8
  y1 <- TOP - c(0, cumsum(h + gap))[seq_len(nrow(d))]
  cbind(d, col = col, x0 = col_x0[col], x1 = col_x0[col] + COL_W, y1 = y1, y0 = y1 - h)
}
boxes <- rbind(stack(col1, 1), stack(col2, 2), stack(col3, 3), stack(col4, 4))
boxes$xm <- (boxes$x0 + boxes$x1) / 2
BOTTOM <- min(boxes$y0) - 6
H <- TOP + 10
write_source(boxes, out, "evidence_map_boxes")

headers <- data.frame(
  x = col_x0 + COL_W / 2, y = TOP + 6.5,
  title = c("Cell sources", "Reproducible ALS programme", "Pathway context", "Candidate communication axes"),
  sub = c("Lineage with highest baseline share (W56)", "Prespecified tests (W55-W87)", "Astrocyte-compartment meta-analysis (W63)", "Ligand–receptor pairs (W65)")
)
arrows <- data.frame(x = col_x0[1:3] + COL_W + 0.6, xend = col_x0[2:4] - 0.6, y = (TOP + BOTTOM) / 2 + 3, yend = (TOP + BOTTOM) / 2 + 3)

tier_fill <- c(candidate = "#EFE3DF", confirmed = "#EAD7A8", model = "#C9D6E3", exploratory = "white",
               hypothesis = "white", not_supported = "#EDEDED")
tier_lab <- c(candidate = "Candidate definition (discovery)", confirmed = "Confirmed (prespecified hold-out)",
              model = "Supportive, model-dependent", exploratory = "Exploratory association",
              hypothesis = "Hypothesis only (no test)", not_supported = "Not supported")
boxes$tier <- factor(boxes$tier, levels = names(tier_fill))
boxes$lty <- ifelse(boxes$tier == "hypothesis", "dashed", "solid")
boxes$text_col <- ifelse(boxes$tier == "not_supported", "#6B6B6B", PAL$ink)

fig <- ggplot() +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4, colour = PAL$neutral,
               arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  geom_rect(data = boxes, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = tier, linetype = lty),
            colour = PAL$ink, linewidth = 0.25) +
  geom_text(data = boxes, aes(x = xm, y = y1 - 2.1, label = title, colour = text_col), fontface = "bold", size = 1.95,
            family = "Arial", vjust = 0.5) +
  geom_text(data = boxes, aes(x = xm, y = y1 - 3.9, label = body, colour = text_col), size = 1.8, family = "Arial",
            vjust = 1, lineheight = 0.92) +
  geom_text(data = headers, aes(x = x, y = y, label = title), fontface = "bold", size = 2.3, family = "Arial") +
  geom_text(data = headers, aes(x = x, y = y - 3, label = sub), size = 1.85, family = "Arial", colour = "#555555") +
  annotate("text", x = W / 2, y = BOTTOM + 2.5, size = 1.8, family = "Arial", colour = "#555555",
           label = "Evidence map, not a mechanism: arrows give the order of analyses, not signalling. Numbers in brackets are baseline lineage shares. MC, motor cortex; SC, spinal cord.") +
  scale_fill_manual(values = tier_fill, labels = tier_lab, name = NULL, drop = FALSE) +
  scale_linetype_identity() +
  scale_colour_identity() +
  guides(fill = guide_legend(nrow = 1, override.aes = list(colour = PAL$ink, linewidth = 0.25,
                                                           linetype = c(rep("solid", 4), "dashed", "solid")))) +
  coord_fixed(xlim = c(0, W), ylim = c(BOTTOM, H), expand = FALSE, clip = "off") +
  theme_void(base_family = "Arial") +
  theme(legend.position = "bottom", legend.text = element_text(size = 5.6), legend.key.size = unit(2.6, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 1, 1, 1))

save_pub_r(fig, out, "FigureNCS10_evidence_map", width_mm = 183, height_mm = H - BOTTOM + 8)
cat("NC Fig. S10 written to", out, "\n")
