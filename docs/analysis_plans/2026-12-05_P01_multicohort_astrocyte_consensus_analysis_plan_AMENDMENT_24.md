# Amendment 24: lineage-resolved territory gradients of the ALS-up module (W86)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 14, 19, 21 and 22
Status: committed **before** any W86 model was fitted. Post hoc and exploratory.

## Why

The ALS-up module contains myeloid-expressed genes (GPNMB, C3). The finding that the module gradient follows an activated-myeloid gradient (W78, W81) could therefore reflect those genes alone. W86 asks whether the module genes assigned to astrocyte and vascular lineages also show the motor-territory gradient, and whether they still do after adjustment for the activated-myeloid score.

## Already observed (declared)

- All W72, W77, W78, W81, W83, W84 and W85 outputs, including the per-gene ALS-up interaction logFC with 95% CIs in W77 (`w77_gene_interaction_ci.tsv`).
- The W72 lineage shares of the 15 genes in ALS cervical spinal-cord nuclei (Zelic GSE287257), which define the groups below.
- No gene-group interaction test or adjusted gene-group model has been fitted.

## Gene groups (fixed from W72 ALS-cord lineage shares)

A gene is assigned to its top lineage if that lineage holds at least 40% of the summed lineage CPM, and the lineage is one of astrocyte, microglia or vascular. Otherwise the gene is unassigned.

- **Myeloid:** GPNMB, C3, ANG.
- **Astrocyte:** EGF, LTF, AL133482.1, ANGPT1, LINC02668, LINC01094.
- **Vascular:** RAMP3, EMP3, ANXA1.
- **Unassigned (not tested):** AP000487.1, STPG1, KITLG.

Genes absent from a cohort's filtered expression set are dropped for that cohort, and the number tested is reported.

## Data and models

Use the W67 lumbar grey and W68 cervical grey comparisons, with the same units, donors and design as W77.

For each group and cohort:

1. **Fry interaction.** The donor-blocked fry interaction test of the group, as in W67/W68.
2. **Donor-level effect.** The motor-minus-sensory difference of the group score (mean voom log-CPM of the group genes), regressed on disease. Covariates: sex and age in lumbar, none in cervical. Report β with its 95% CI.
3. **Activated-adjusted effect.** The same donor-level model plus the motor-minus-sensory difference of the W78 activated-myeloid score.

## Families

- **Primary.** The unadjusted donor-level effect of the astrocyte and vascular groups. For each group, combine lumbar and cervical by a Stouffer test of one-sided P values (ALS > control). Apply BH over 2.
- **Secondary.** The activated-adjusted effect of the astrocyte and vascular groups, combined in the same way. The myeloid group is reported for reference.

## Reading

- If the astrocyte or vascular group shows a positive gradient with BH < 0.05, the module gradient is not carried by myeloid genes alone.
- If that gradient also persists after activated-myeloid adjustment (combined one-sided P < 0.05), the non-myeloid component is not explained by the myeloid gradient. This supports a multicellular co-response.
- If only the myeloid group shows a gradient, the manuscript narrows its claim to a myeloid response.

## Outputs

`results/W86_lineage_gradients/`, with a log.
