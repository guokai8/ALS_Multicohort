# Amendment 19: spatial donor influence and interaction CIs (W77), myeloid-adjustment table with abundance versus activation (W78), discovery label permutation (W79), and NYGC ALS-Glia conditioning (W80)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 10, 11, 13 and 18
Status: committed **before** any W77–W80 output was computed. Post hoc, prompted by the review and the literature scan. Exploratory.

## Already observed (declared)

- All committed W67, W68 and W70 outputs, including the lumbar and cervical interaction P/FDR values and the W70 attenuation values.
- The W76 results (Amendment 18), including the 34-gene revised consensus signature.
- The W01/W33 discovery model and its 29 FDR < 0.05 genes.
- The published DANCer subtype paper (O'Neill et al. 2025, Cell Rep 44:115402). No per-sample subtype label has been read.

## W77: spatial donor influence and interaction effect sizes

**Inputs.** The W67 lumbar grey comparison (ventral versus dorsal horn) and the W68 cervical primary grey comparison (anterior horn versus other grey), each with the same donors, design and blocking as the original. W77 adds no new filters.

**Effect size with CI.** For each cohort, the ALS-up module interaction is estimated as follows:

- Score each unit with the mean voom log-CPM over the module genes present.
- Take the within-donor motor-minus-sensory difference.
- Regress that difference on disease, plus sex and age in lumbar (W67 covariates). The model has no covariates in cervical (W68 primary).
- Report the disease coefficient as the interaction (log2 scale), its 95% CI, and the coefficient divided by the residual SD (standardised).

This is a donor-level summary of the fry interaction. The fry P values themselves are not replaced. Gene-level interaction logFC with 95% CIs (`topTable(confint = TRUE)`) is reported for the module genes.

**Leave-one-donor-out.**

- Drop each donor in turn and re-run the full fry interaction model and the donor-level effect.
- Report the range of the effect, the maximum fry P, and the number of drops that change the direction.
- Highlight control-donor drops (5 lumbar, 7 cervical).

**Influence reading.** The interaction is called donor-driven if any single drop reverses the direction, or raises the fry P above 0.20 when the full-data P is below 0.05.

## W78: myeloid adjustment table and abundance versus activation

**Table.** For each cohort (lumbar, cervical) and each score set (W70 microglia, homeostatic, activated), report the donor-level interaction effect (W77 method) without and with the unit-level score:

- β, SE and 95% CI in each model;
- attenuation = 1 − β_adjusted / β_unadjusted, with a donor bootstrap 95% CI (2000 resamples of donors, stratified by disease, seed 20261205).

The fry P from W70 is unchanged and is reported alongside.

**Abundance versus activation.** One joint model contains both the homeostatic score and the activated score. Report the interaction β for this model, its attenuation, and the two score coefficients. The two scores are correlated, so report their correlation within each cohort as well.

- If the activated score attenuates the interaction more than the homeostatic score does, the reading is "activation-linked".
- If both attenuate it similarly, the reading is "abundance-linked".
- The reading is descriptive. Both scores still mix abundance and state.

**Bulk composition.** Repeat the NYGC spinal-cord ALS-up fry test (W55 primary design) four ways:

1. adding only the homeostatic microglial score;
2. adding only the activated score;
3. adding both;
4. adding both plus the vascular score.

The marker lists are those of W59/W56-E3a. ITGAX, CD163, CD68, TREM2 and TYROBP form the activated score. CSF1R, P2RY12 and CX3CR1 already form the W55 micro score, together with PTPRC. The homeostatic score is P2RY12, CX3CR1 and TMEM119.

## W79: discovery label permutation

**Question.** How unusual is it to obtain 29 FDR < 0.05 genes from 11 ALS versus 7 control donors with this design?

**Method.**

- Use the W33 model exactly: TMM, voom, `eBayes(trend = TRUE)`, `~ disease + age + sex + PMI + tissue_subregion`, on the 18 W33 libraries.
- Permute the disease labels across the 18 donors. Enumerate all C(18, 7) = 31,824 assignments, or a random 5,000 with seed 20261205 if run time exceeds 2 h.
- Record for each permutation: the number of FDR < 0.05 genes, the minimum P, and the fry P of the frozen up and down modules.

**Outputs.**

- The empirical P of observing 29 or more FDR < 0.05 genes.
- The empirical P of the module fry statistics.
- The same restricted to permutations that keep the CGND-HRA library composition balanced. This is a sensitivity analysis for the tissue-program imbalance (W62).

## W80: NYGC ALS-Glia subtype conditioning

**Labels.** DANCer subtype assignments (ALS-Ox, ALS-Glia, ALS-TE) per NYGC sample, from the supplementary data of O'Neill et al. 2025 or GEO GSE272626/GSE272624/GSE308462.

**If labels are obtained:**

- Report the ALS-up module score by subtype, within ALS, in motor cortex and spinal cord.
- Re-run the W55 primary fry test with subtype added as a covariate. ALS donors without a label are dropped. Controls have no subtype and are kept with the reference level.
- Re-run the same test within ALS-Glia excluded.

**Reading.**

- If the association persists in samples that are not ALS-Glia, the module is not reducible to that subtype.
- If the association is confined to ALS-Glia, report that as an overlap.

**If labels are not obtainable from public files,** W80 is not run and the manuscript states this.

## Outputs

`results/W77_spatial_donor_influence/`, `results/W78_myeloid_adjustment_table/`, `results/W79_discovery_permutation/` and `results/W80_nygc_subtype_conditioning/`, each with a log.
