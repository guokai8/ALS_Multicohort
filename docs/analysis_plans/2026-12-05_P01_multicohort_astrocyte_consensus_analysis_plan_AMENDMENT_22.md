# Amendment 22: protein-level territory interaction (W83) and anatomical specificity of the myeloid-activation gradient (W84)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 10, 11 and 21
Status: committed **before** any W83 or W84 model was fitted. Post hoc and exploratory.

## Already observed (declared)

- All W67, W68, W70, W77, W78 and W81 outputs. These include:
  - the W68 spot-level RNA–protein Spearman correlations;
  - the W67 cortex layer 5 versus layers 2–3 and white-matter (lateral funiculus versus dorsal columns) ALS-up interaction tests, which are null;
  - the W68 cervical white-matter ALS-up interaction test.
- In W81, the activated-myeloid RNA score has a positive territory × disease interaction in lumbar and cervical grey matter (Stouffer one-sided P = 3e-6).
- No territory or disease summary of the protein counts has been computed. No myeloid-score interaction has been fitted in white matter or cortex.

## W83: protein-level territory interaction (GSE288365 CytAssist antibody panel)

**Input.** The W68 spot table: CLR-transformed protein counts per spot, isotypes removed, as built by `build_w68_gse288365_pseudobulk.R`.

**Units.**

- Motor territory: spots annotated `Anterior_horns`. Sensory territory: `Grey_matter`, the W68 primary grey comparison.
- Use the same donors as W68 primary, excluding NEUVM032BF2 and NEUWD570BTK. Keep donors with both territories.

**Statistic.**

- For each donor, protein and territory, take the mean spot CLR.
- Take the motor-minus-sensory difference per donor and regress it on disease, with no covariates, as in W68 primary.
- Report β, SE, 95% CI, two-sided P and one-sided P (ALS > control).

**Proteins.**

- **Primary:** CD68 and HLA-DRA, the two activation markers already associated with the module in W68 C. BH over 2 is applied to the one-sided P.
- **Secondary:** CD163, ITGAM and PTPRC.
- **Negative-control proteins:** PECAM1, ACTA2 and VIM. These have no myeloid-activation expectation. They are reported so that a panel-wide shift can be recognised.

**Robustness.** Leave one donor out for the primary proteins. A sensitivity version uses the per-donor median spot CLR instead of the mean.

**Reading.** If CD68 or HLA-DRA shows a positive interaction with BH < 0.05, and the negative-control proteins do not show the same, then the myeloid-activation gradient of W81 is supported at the protein level.

## W84: anatomical specificity of the activated-myeloid gradient

**Question.** Is the W81 gradient specific to spinal motor grey matter? Barretto et al. report most glial change in the white matter around the ventral horn.

**Comparisons.** Each uses the unit-level activated, homeostatic and microglia scores, with the W81 donor-level model:

1. Lumbar white: lateral funiculus versus dorsal columns (W67 white comparison). Covariates: sex and age.
2. Cervical white: lateral/ventral white versus dorsal columns (W68 white comparison). No covariates.
3. Motor cortex: layer 5 versus layers 2–3 (W67 secondary comparison). Covariates: sex and age.

**Reading.**

- A positive activated-score interaction in white matter extends the gradient to the motor tracts.
- A null result in white matter and cortex, together with W81, places it in spinal motor grey matter.
- The contrast that matters is the anatomical pattern across all five comparisons. The 3 new interactions are tested at BH < 0.05 over these 3.

## Outputs

`results/W83_protein_territory_interaction/` and `results/W84_gradient_specificity/`, each with a log.
