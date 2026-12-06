# Amendment 21: territory interaction of the myeloid scores themselves (W81) and onset-site dependence of the ALS-up association (W82)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 13 and 19
Status: committed **before** any W81 or W82 model was fitted. Post hoc and exploratory, prompted by W78 and by Barretto et al. 2026.

## Already observed (declared)

- All W70, W77 and W78 outputs. These include `w70_microglial_score_by_territory.tsv`: the descriptive ALS − control means of the unit-level microglia, homeostatic and activated scores in each territory, with Wilcoxon P values.
  - In lumbar, the activated score is −0.04 in motor territory versus −0.65 in sensory territory.
  - In cervical, it is +1.83 versus +0.81.
  - No interaction model of these scores has been fitted.
- Barretto et al. 2026 (bioRxiv 10.64898/2026.07.24.740361), full text. In the same lumbar data, reactive-microglia scores rose within the ventral horn and homeostatic scores fell in the dorsal horn, by a separate Welch t test per region. They also report that glial changes do not depend on the site of symptom onset.
- Counts of onset-site labels. NYGC W55 ALS samples by region and cord level, Limb versus Bulbar:
  - motor cortex 160 versus 92;
  - cervical 121 versus 66;
  - lumbar 114 versus 64;
  - thoracic 16 versus 12.

  Among the 18 GSE330224 lumbar ALS donors used in W67, 7 are Limb, 2 are Bulbar and 9 are unknown.

## W81: territory × disease interaction of the myeloid scores

**Question.** Is myeloid activation itself larger in ALS motor territory than in sensory territory, as opposed to only explaining the ALS-up interaction?

**Inputs.** The W67 lumbar grey comparison and the W68 cervical primary grey comparison, with the same units and donors as W77/W78. Unit scores are those of W70/W78 (TMM log-CPM, prior 1): microglia (W70 set), homeostatic, and activated.

**Model.** For each cohort and score:

- Take the within-donor motor-minus-sensory difference of the score.
- Regress it on disease, with sex and age in lumbar and no covariates in cervical.
- Report β, SE, 95% CI and P.

**Primary family.** The activated score in the two cohorts. Combine them with a Stouffer test of one-sided P values, prespecified direction ALS > control. The microglia and homeostatic scores are secondary.

**Ratio.** The activated-minus-homeostatic difference, as a donor-level state index. Report it as secondary.

**Robustness.** Leave one donor out for the activated score.

**Reading.**

- If the activated score shows a positive interaction with combined P < 0.05, myeloid activation is itself concentrated in ALS motor territory.
- If the homeostatic score does not show this, the territory difference concerns cell state more than microglial number.

## W82: onset-site dependence of the ALS-up association in NYGC bulk

**Question.** Barretto et al. found glial changes independent of onset site. Is the ALS-up module association likewise independent of onset site?

**Inputs.** The W55 sample set and primary design. ALS samples with `site_of_motor_onset` equal to Limb or Bulbar are kept. ALS samples with other or missing onset are dropped. All controls are kept.

**Model.** The W55 primary design with the disease term replaced by a group factor: Control, ALS_limb, ALS_bulbar. Blocked fry on donor.

- **Primary family.** ALS_limb − Control and ALS_bulbar − Control in motor cortex and spinal cord, BH over 4.
- **Secondary.** ALS_limb − ALS_bulbar in each region.
- **Secondary.** The same three contrasts within each cord level (cervical, lumbar).

The cord-level analysis tests the onset-proximity hypothesis:

- Bulbar onset should be closest to cervical cord.
- Limb onset should be closest to lumbar cord, for lower-limb onset. Upper versus lower limb is not distinguished in the label, so this is coarse.

**Reading.**

- If both onset groups differ from control in the expected direction and limb versus bulbar is not significant, the association does not depend on onset site, consistent with Barretto et al.
- A limb versus bulbar difference is reported with its direction.

## Outputs

`results/W81_myeloid_territory_interaction/` and `results/W82_onset_site/`, each with a log.
