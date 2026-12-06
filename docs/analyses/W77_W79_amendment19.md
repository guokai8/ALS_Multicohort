# W77–W79 (Amendment 19)

## W77 Spatial donor influence and interaction effect sizes

Script: `scripts/run_w77_spatial_donor_influence.R` (helpers in `w77_spatial_inputs.R`). It reuses the W67 lumbar grey comparison and the W68 cervical primary grey comparison, with the same donors and model. Both fry interaction P values reproduce (0.0116 and 0.0403).

The donor-level effect is the motor-minus-sensory ALS-up score difference regressed on disease. Covariates are sex and age in lumbar, none in cervical.

| Cohort | ALS / control | β (log2) | 95% CI | Standardised | fry P |
|---|---|---|---|---|---|
| Lumbar GSE330224 | 18 / 5 | 0.34 | 0.06–0.63 | 1.39 | 0.012 |
| Cervical GSE288365 | 9 / 7 | 0.39 | 0.02–0.75 | 1.14 | 0.040 |

Leave-one-donor-out (`w77_leave_one_donor_out.tsv`):

- **Lumbar (23 drops).** No drop reverses the direction. β ranges from 0.29 to 0.45, and the maximum fry P is 0.046 (control H45 dropped).
- **Cervical (16 drops).** No drop reverses the direction. β ranges from 0.31 to 0.48, and the maximum fry P is 0.14 (control NEUXW599BNC dropped). 7 of 16 drops give P ≥ 0.05.
- By the Amendment 19 rule, neither interaction is donor-driven. The cervical result is fragile, consistent with its FDR of 0.081.

## W78 Myeloid adjustment table, abundance versus activation

Script: `scripts/run_w78_myeloid_adjustment_table.R`. Attenuation CIs come from a donor bootstrap: 2000 resamples, stratified by disease, seed 20261205.

| Cohort | Model | β (95% CI) | Attenuation (95% CI) | fry P |
|---|---|---|---|---|
| Lumbar | unadjusted | 0.34 (0.06, 0.63) | — | 0.012 |
| | + microglia (W70) | 0.15 (−0.16, 0.46) | 56% (1, 137) | 0.061 |
| | + homeostatic | 0.26 (−0.03, 0.55) | 23% (−13, 87) | 0.013 |
| | + activated | 0.11 (−0.22, 0.44) | 67% (12, 136) | 0.18 |
| | + both | 0.11 (−0.23, 0.44) | 68% (5, 159) | 0.13 |
| Cervical | unadjusted | 0.39 (0.02, 0.75) | — | 0.040 |
| | + microglia (W70) | 0.07 (−0.40, 0.55) | 81% (14, 255) | 0.31 |
| | + homeostatic | 0.38 (−0.06, 0.82) | 2% (−58, 48) | 0.083 |
| | + activated | −0.04 (−0.52, 0.44) | 111% (13, 347) | 0.45 |
| | + both | −0.02 (−0.53, 0.49) | 105% (5, 353) | 0.52 |

- Homeostatic and activated scores correlate at r = 0.47 in lumbar and 0.62 in cervical across units.
- In NYGC spinal-cord bulk (`w78_nygc_spinal_split_myeloid.tsv`), ALS-up fry P is:
  - W55 primary: 2.9e-7;
  - + homeostatic: 3.4e-7;
  - + activated: 4.5e-3;
  - + both: 1.6e-3;
  - + both and vascular: 5.0e-3.

**Reading.** In both spatial cohorts and in bulk, adjusting for activated-myeloid markers attenuates the ALS-up association. Homeostatic markers do not. The pattern is "activation-linked" under the Amendment 19 rule. The attenuation CIs are wide, and both scores still mix cell abundance and cell state, so the reading is descriptive.

## W79 Discovery label permutation

Script: `scripts/run_w79_discovery_permutation.R`, run on studio with 14 cores in 50 min. It enumerates all C(18, 7) = 31,824 control-label assignments under the W33 model. The observed labels reproduce 29 FDR < 0.05 genes.

| Permutation set | n | P(≥ 29 FDR genes) | P(min P ≤ observed) | P(module fry ≤ observed, expected direction): up / down |
|---|---|---|---|---|
| All assignments | 31,824 | 0.011 | 0.027 | 3.1e-5 / 3.1e-5 |
| Programme-preserving (2 CGND + 5 U54 controls) | 78 | 0.23 | 0.27 | 0.013 / 0.013 |

The module fry P is circular for the observed labels, because the modules were selected from this contrast. That row is a sanity check, not evidence.

**Reading.**

- Across all relabellings, 29 genes is unusual (P = 0.011).
- When only labels that keep the tissue-programme composition are considered, 18 of 78 permutations give 29 or more genes. 32% give at least one FDR gene, against 4% across all permutations.
- The discovery gene count is therefore not distinguishable from what the U54/CGND programme difference produces by itself. This is consistent with the W62 confounder audit.
- The modules rest on external replication (NYGC bulk, spatial, protein), not on the discovery FDR. The manuscript should say so explicitly.

## W80 NYGC ALS-Glia subtype conditioning (Amendments 19–20)

Script: `scripts/run_w80_nygc_subtype_conditioning.R`. Labels are built by `scripts/build_w80_dancer_labels.py` into `metadata/oneill2025_dancer_subtypes.tsv` (not redistributed; O'Neill et al. 2025, Tables S1B and S1G). The model is the W55 primary design with the disease term replaced by a group factor. ALS samples without a label are dropped.

ALS-up module, blocked fry, BH over the 4 primary contrasts:

| Region | Contrast | ALS donors | Control donors | fry P | BH |
|---|---|---|---|---|---|
| Motor cortex | labelled ALS − Control (reference) | 78 | 12 | 9.2e-4 | — |
| | ALS-Glia − Control | 16 | 12 | 2.1e-5 | 4.2e-5 |
| | ALS-non-Glia − Control | 71 | 12 | 6.6e-3 | 6.6e-3 |
| | ALS-Ox − Control | 59 | 12 | 3.7e-3 | — |
| | ALS-TE − Control | 12 | 12 | 0.085 | — |
| Spinal cord | labelled ALS − Control (reference) | 99 | 32 | 1.7e-6 | — |
| | ALS-Glia-cord − Control | 69 | 32 | 1.1e-8 | 4.2e-8 |
| | ALS-non-Glia (Ox-cord) − Control | 53 | 32 | 1.3e-4 | 1.8e-4 |

Within ALS, the ALS-up score differs by subtype (Kruskal–Wallis P = 5.8e-5 in cortex and 2.4e-16 in cord). It is highest in ALS-Glia.

**Reading.** The association is strongest in ALS-Glia but holds in ALS-non-Glia samples in both regions (BH < 0.01). The module is therefore not reducible to the ALS-Glia subtype. These are the same NYGC samples, so this result is a decomposition of the hold-out, not independent validation.

## W81 Territory interaction of the myeloid scores (Amendment 21)

Script: `scripts/run_w81_myeloid_territory_interaction.R`. Donor-level motor-minus-sensory score difference regressed on disease. Same units and donors as W77/W78.

| Score | Lumbar β (95% CI), P | Cervical β (95% CI), P | Stouffer one-sided P |
|---|---|---|---|
| **Activated (primary)** | 0.71 (0.28, 1.13), 0.0024 | 1.02 (0.51, 1.53), 0.0007 | **3e-6** |
| Microglia (W70 set) | 0.62 (0.18, 1.06), 0.0087 | 0.80 (0.34, 1.26), 0.0022 | 3e-5 |
| Homeostatic | 0.48 (−0.15, 1.11), 0.13 | 0.51 (−0.01, 1.03), 0.055 | 0.0075 |
| Activated − homeostatic | 0.23 (−0.36, 0.82), 0.43 | 0.51 (−0.13, 1.15), 0.11 | 0.045 |

Leave one donor out for the activated score: no drop reverses the sign. The maximum P is 0.015 in lumbar (H45 dropped) and 0.002 in cervical.

**Reading.**

- The activated-myeloid score is itself larger in ALS motor than in sensory grey matter, in both cohorts, and the result is robust to single donors.
- The homeostatic score shows a weaker, non-significant interaction in each cohort.
- The state index (activated − homeostatic) is only marginal, so the data do not cleanly separate cell state from microglial number.
- Together with W78, the motor-territory ALS-up signal co-localises with a motor-territory myeloid-activation gradient.

## W82 Onset site (Amendment 21)

Script: `scripts/run_w82_onset_site.R`. W55 primary design with Control / ALS_limb / ALS_bulbar. ALS-up module, blocked fry.

| Region | Limb − Control | Bulbar − Control | Limb − Bulbar |
|---|---|---|---|
| Motor cortex (52 limb, 26 bulbar, 12 control donors) | P 0.021 (BH 0.021) | P 0.0033 (BH 0.0044) | P 0.24 |
| Spinal cord (63, 29, 32) | P < 1e-5 (BH 1e-5) | P 1e-5 (BH 1e-5) | P 0.84 |
| Cervical only | P < 1e-5 | P < 1e-5 | P 0.44 |
| Lumbar only | P 0.14 | P 0.055 | P 0.44 |

**Reading.**

- The ALS-up association holds in both onset groups in each region (BH < 0.05). There is no limb versus bulbar difference.
- This matches Barretto et al., who report glial changes independent of onset site.
- In lumbar cord alone, the bulk association is weaker in both onset groups.

## W83 Protein territory interaction (Amendment 22)

Script: `scripts/run_w83_w84_protein_and_specificity.R`. Data: GSE288365 CytAssist antibody CLR, anterior horn versus other grey, 9 ALS and 7 control donors. Model: donor mean motor-minus-sensory difference regressed on disease.

| Protein | Role | β (95% CI) | one-sided P | BH (primary) |
|---|---|---|---|---|
| CD68 | primary | 0.34 (0.10, 0.57) | 0.0039 | 0.0051 |
| HLA-DRA | primary | 0.33 (0.09, 0.56) | 0.0051 | 0.0051 |
| CD163, ITGAM, PTPRC | secondary | −0.10 to 0.02 | ≥ 0.37 | — |
| PECAM1 | negative control | 0.01 (−0.05, 0.08) | 0.32 | — |
| ACTA2 | negative control | 0.40 (0.13, 0.67) | 0.0034 | — |
| VIM | negative control | 0.71 (0.43, 0.99) | 4e-5 | — |

- The median-summary sensitivity gives the same result.
- Leave one donor out: CD68 β stays between 0.28 and 0.37 (max P 0.020); HLA-DRA between 0.28 and 0.37 (max P 0.020).

**Post hoc, not in Amendment 22.**

- Across donors, the CD68 interaction difference correlates with VIM at r = 0.86 and with ACTA2 at r = 0.39.
- Adjusting for VIM removes the CD68 effect (β −0.11, P 0.41) and the HLA-DRA effect (β 0.08, P 0.67).
- Adjusting for ACTA2 leaves both effects (P 0.034 and 0.012).

**Reading.**

- The primary criterion is met: CD68 and HLA-DRA protein rise more in ALS anterior horn than in other grey matter.
- The negative-control criterion is not met. VIM and ACTA2 show the same pattern, and PECAM1 does not.
- VIM is not myeloid-specific. It is an intermediate filament raised in reactive astrocytes and in macrophages.
- The protein data therefore show a reactive-glial (myeloid and astrocytic) gradient in ALS anterior horn, not a myeloid-specific one. The endothelial marker PECAM1 is unchanged.

## W84 Anatomical specificity of the activated-myeloid gradient (Amendment 22)

Each comparison first reproduces its W67/W68 ALS-up fry P (0.417, 0.141, 0.773).

| Comparison | ALS-up interaction fry P | Activated β (95% CI) | one-sided P | BH (3) |
|---|---|---|---|---|
| Lumbar white (lateral funiculus vs dorsal columns), 18/5 | 0.42 | 0.80 (0.10, 1.51) | 0.014 | 0.023 |
| Cervical white (lateral/ventral vs dorsal columns), 9/7 | 0.14 | 0.62 (0.07, 1.17) | 0.015 | 0.023 |
| Motor cortex (layer 5 vs layers 2–3), 22/5 | 0.77 | −0.06 (−0.48, 0.37) | 0.60 | 0.60 |

In lumbar white matter, the homeostatic score also rises (β 0.78, P 0.008). In cervical white matter, it does not (β −0.22).

**Reading.**

- The activated-myeloid gradient extends to the spinal motor tracts but is absent in motor cortex layers. This matches Barretto et al.
- The ALS-up module follows the gradient only in grey matter (W67, W68, W81). In white matter it does not.
- Myeloid activation is therefore not sufficient for the module signal. The module marks a grey-matter co-response with myeloid, astrocytic and vascular components.

## W85 Grey–white coupling (Amendment 23)

Script: `scripts/run_w85_grey_white_coupling.R`. Data: four territory units per donor. Mixed models with a donor intercept (lmerTest, Satterthwaite).

| Test | Lumbar estimate (P) | Cervical estimate (P) | Stouffer one-sided P | BH |
|---|---|---|---|---|
| 1 Module gradient, disease × grey (primary) | 0.11 (0.52) | 0.02 (0.90) | 0.29 | 0.58 |
| 2 Module–activation coupling × grey (primary) | −0.01 (0.92) | −0.10 (0.50) | 0.71 | 0.71 |
| 3 Activated gradient, disease × grey | 0.06 (0.85) | 0.36 (0.027) | 0.045 | — |

- Coupling slopes of the module gradient on the activation gradient are similar in the two compartments: grey 0.33 and 0.43, white 0.35 and 0.47, all P < 0.04.
- Mean ALS-up gradient (ALS / control): grey 0.34 / 0.04 (lumbar) and 0.37 / 0.02 (cervical); white 0.24 / 0.05 and 0.34 / 0.01.
- Leave one donor out for test 1: 5 of 16 cervical drops reverse the sign.

**Reading.** The primary criterion is not met.

- The ALS-up gradient is not established to be larger in grey than in white matter.
- Its coupling to myeloid activation is the same in both compartments.
- The W84 contrast (white-matter module P = 0.42 and 0.14) reflects lower power, not a demonstrated dissociation.
- The manuscript must not claim a grey/white dissociation. The supported statement is that the module gradient tracks the activated-myeloid gradient across spinal motor territories, in grey and white matter alike, and not in motor cortex layers (W84).

## W86 Lineage-resolved territory gradients (Amendment 24)

Script: `scripts/run_w86_lineage_gradients.R`. Gene groups follow the W72 ALS-cord top lineage (≥ 40% of summed CPM). Model: donor-level motor-minus-sensory group score regressed on disease, without and with the activated-myeloid score difference.

| Group (genes tested) | Lumbar β (95% CI), P | Cervical β (95% CI), P | Stouffer one-sided P | After activated adjustment |
|---|---|---|---|---|
| Myeloid (GPNMB, C3, ANG / GPNMB, C3) | 1.00 (0.53, 1.46), 3e-4 | 1.08 (0.33, 1.82), 0.008 | 3e-6 (reference) | 0.55 (P 0.035) / −0.03 (P 0.93); combined 0.076 |
| Vascular (RAMP3, EMP3, ANXA1) | 0.60 (0.25, 0.95), 0.002 | 0.40 (0.00, 0.79), 0.049 | **2e-4 (BH 3e-4)** | 0.25 (P 0.18) / −0.17 (P 0.43); combined 0.35 |
| Astrocyte (EGF, LTF, ANGPT1, LINC01094 / LTF, ANGPT1) | 0.13 (−0.50, 0.77), 0.66 | −0.17 (−0.79, 0.45), 0.56 | 0.54 (BH 0.54) | combined 0.71 |

**Reading.**

- The module gradient is not carried by myeloid genes alone. The vascular group shows a motor-territory gradient in both cohorts (primary criterion met).
- The astrocyte-assigned genes show no gradient in either cohort.
- After adjustment for the activated-myeloid score, neither the vascular nor the astrocyte group retains a gradient (secondary criterion not met). The vascular gradient therefore co-varies with myeloid activation rather than independently of it.
- The supported statement is that the motor-territory signal is a myeloid–vascular co-response that tracks myeloid activation. The astrocyte-expressed module genes do not follow the territory gradient, even though they were selected from astrocyte-annotated nuclei.

## W87 Generality across independent astrocyte-nucleus signatures (Amendment 25)

Scripts: `scripts/build_w87_signature_sets.py`, `scripts/run_w87_signature_generality.R`. Five ALS-up astrocyte-nucleus sets (top 100 each, discovery module and score genes removed). Lineage classes come from the W72 Zelic ALS-cord shares.

Lineage composition (astrocyte : non-astrocyte genes; fraction astrocyte of assigned):

| Set | Composition |
|---|---|
| S1 Masrori SC sALS | 12 : 11 (0.52) |
| S2 Masrori SC C9 | 1 : 6 |
| S3 Masrori MC sALS | 16 : 19 (0.46) |
| S4 Pineda BA4 | 11 : 36 (0.23) |
| S5 Li BA4 C9 | 27 : 36 (0.43) |

Even independent astrocyte-nucleus ALS-up sets are mostly non-astrocyte genes in ALS cord.

Territory gradient (Stouffer one-sided P, lumbar and cervical):

| Set | Astrocyte genes | Non-astrocyte genes | Non-astrocyte − astrocyte (primary) |
|---|---|---|---|
| S1 | 0.015 | 0.19 | 0.94 (BH 0.96) |
| S3 | 0.043 | 0.024 | 0.76 (BH 0.96) |
| S5 | 4e-5 | 0.019 | 0.96 (BH 0.96) |
| S4 | lumbar only, β 0.42 (P 0.039) | 0.96 | lumbar β −0.85 (P 0.010) |
| S2 | too few genes | 0.93 | not testable |

Sign test: 0 of 3 testable sets have a positive difference.

**Reading.** The primary criterion is not met; the W86 pattern does not generalise.

- In the three testable independent sets, the astrocyte-assigned genes do show a motor-territory gradient (S1, S3, S5; S4 in lumbar).
- Their non-astrocyte genes do not show a larger gradient. In S4 the astrocyte genes show the larger gradient.
- The absence of a gradient for the astrocyte genes of the discovery module (W86) is therefore specific to that module. It cannot be stated as a general property of astrocyte-nucleus signatures.
- Positive finding: astrocyte-expressed ALS genes from independent nuclear studies also rise more in ALS motor than in sensory grey matter. The motor-territory response therefore includes an astrocytic component, consistent with the vimentin protein gradient (W83).
