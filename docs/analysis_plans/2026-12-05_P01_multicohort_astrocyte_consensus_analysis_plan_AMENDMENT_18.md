# Amendment 18: donor dependence between Pineda BA4 and BA9 in the age correction, module pools and consensus signature (W76)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 4, 5, 6 and 7
Status: committed **before** any W76 output was computed. Post hoc and review-prompted. It corrects an analysis error.

## Why

Pineda BA4 (2019 campaign) and Pineda BA9 (batch 210526) come from the same brain donors.

- In the manifest (`metadata/pineda_sample_manifest.tsv`, Condition ALS or PN), all 30 BA4 donors are also among the 39 BA9 donors.
- After the W58 loader filters (age present, library size > 0), BA4 has 30 donors (16 ALS, 14 control) and BA9 has 38 donors (23 ALS, 15 control). 29 donors are in both.
- Each region has one unit per donor. W58, W60 and W61 treated the two regions as independent cohorts in four places:

1. **Age pool.** `age_cohorts` (W58, A4.3) and `ELIGIBLE` (W60) include both regions. The pooled age slope gives the Ulm age correction, and that correction enters the primary motor-cortex pool.
2. **Module pools.** `secondary_all_independent` and `sens_all_ulm_uncorrected` include both regions.
3. **Genome-wide meta.** Runs (i) and (ii) include both regions. Run (ii) defines the consensus signature that W59 tests (Amendment 5).
4. **Reproducibility matrix.** It includes the BA4 to BA9 pair.

Counting the same donors twice understates the standard errors, which inflates the pooled precision. The primary pool lists only BA4, so it is affected only through point 1.

## Already observed (declared)

- The donor overlap above.
- All committed W58, W59, W60 and W61 outputs. In particular:
  - primary motor pool for up: d = 0.48, z P = 0.028, Knapp–Hartung P = 0.14;
  - secondary 5-cohort pool for up: d = 0.49, P = 0.0094;
  - W58 age pool for up: beta = 0.0254 per year (SE 0.0105, k = 5);
  - the 158-gene consensus (85 up, 73 down) and its W59 results.
- No pooled estimate without BA9, and no joint Pineda model, has been computed or seen.

## Pineda handling

- **Primary: BA4 only.** BA4 is the motor-cortex region, it is the region of the primary pool, and it is the region processed within one campaign (Amendment 3). Wherever W58 or W60 used both regions, drop BA9.
- **Sensitivity S1: BA9 only.** Replace BA4 by BA9 wherever both were used. The primary motor pool keeps BA4, because BA9 is not motor cortex.
- **Sensitivity S2: joint Pineda contrast.** One contrast is built from all BA4 and BA9 units.
  - Gene level: limma-voom on the union of units with `~ disease + region + age + sex`, plus `duplicateCorrelation` blocking on donor, and a robust consensus correlation, as in `fit_cohort` with `block = TRUE`.
  - Module level: unit scores are centred within region, then averaged per donor, then fitted with `lm(score ~ disease + age + sex)` at one row per donor. d = coefficient / residual SD, as in W58.
  - The joint contrast replaces both regions in the age pool, the all-cohort pool and the genome-wide runs.

Nothing else changes: cohort fits, models, filters, `DELTA_AGE_ULM = -11.1`, REML, and the consensus criteria (meta BH < 0.05, at least 2/3 same sign, leave-one-cohort-out max BH < 0.10).

## Analyses

1. **Age pool and Ulm correction.** Recompute the module-level and gene-level age pools under the primary, S1 and S2 handling. Re-correct Ulm at module and gene level.
2. **Primary motor pool** (Li, Ulm age-corrected, Pineda BA4). For each handling, report:
   - the REML z test, the Knapp–Hartung test and the 95% prediction interval;
   - leave-one-out estimates;
   - the decomposition of the change from W58 into the change in the Ulm correction and everything else.

   The uncorrected-Ulm pool is unchanged and is reported as the reference.
3. **All-cohort pool**, replacing `secondary_all_independent`: Li, Ulm age-corrected, Pineda (BA4 / BA9 / joint) and Zelic, k = 4. Report the same statistics as analysis 2.
4. **Age ≥ 70 sensitivity (W60).** Primary uses BA4 only, which is the existing `secondary_age70_BA4_only` estimate. S1 uses BA9 only. The primary motor pool is re-run with the z and Knapp–Hartung tests.
5. **Genome-wide consensus.**
   - Run (i) with discovery: 5 cohorts, `min_k = 3`, so up to two may be missing as before.
   - Run (ii) without discovery: 4 cohorts, `min_k = 3`, so up to one may be missing as before.
   - Leave-one-cohort-out as in W58: `max(3, min_k - 1)`.
   - Run (iii) is recomputed only because the Ulm gene correction changes.
   - Report the gene counts for each handling and the overlap with the 158-gene signature (counts and Jaccard index).
6. **Revised consensus signature and NYGC test.**
   - Signature: run (ii) under the primary handling, with W55 and W56-E3a composition markers removed (Amendment 5 rule).
   - Freeze it with its SHA-256, then run W59 tests 1–4 unchanged, with BH over the 4 primary tests.
   - Run the S1 and S2 signatures as sensitivities.
7. **Reproducibility matrix.** Recompute it and flag the BA4 to BA9 cell as non-independent. Exclude that cell from any summary.

## Reporting rules

- The primary handling replaces the W58/W60/W61 numbers in the manuscript. Old numbers are kept in the supplement as a superseded record.
- If the primary motor pool for up has z P ≥ 0.05, report it as not significant. Explain why with the decomposition from analysis 2, the leave-one-out estimates, the per-cohort effects and the age-slope estimates. Do not search for an alternative specification to restore significance.
- If the revised consensus has fewer genes than 158, or fails W59 test 1, report the revised result and remove the claims that relied on the 158-gene signature.
- Downstream analyses that read W58 outputs (W59, W60, W61, W63, W64, W69, W73 and figure scripts) are re-run in the reproduction audit (A1). Differences are tabulated there.

## Outputs

`results/W76_pineda_dependence/`:
- `w76_age_pool.tsv`
- `w76_ulm_corrected_effects.tsv`
- `w76_module_meta.tsv`
- `w76_module_meta_loo.tsv`
- `w76_age70_meta.tsv`
- `w76_genome_wide_meta.tsv.gz`
- `w76_consensus_genes.tsv`
- `w76_consensus_overlap.tsv`
- `w76_frozen_consensus_signature_{primary,S1,S2}.tsv`
- `w76_w59_tests.tsv`
- `w76_reproducibility_matrix.tsv`
- `w76_model.log`
