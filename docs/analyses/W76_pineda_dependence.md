# W76 Pineda BA4/BA9 donor dependence (Amendment 18)

Script: `scripts/run_w76_pineda_dependence.R` (sources `w58_cohort_fits.R` and the W55 helpers). Run on studio with edgeR 4.8.1, limma 3.66.0 and metafor (`W76_CORES=12`, about 1 h).

Pineda BA4 has 30 donors and BA9 has 38 after the W58 loader filters. 29 donors are in both regions. W58 treated the two regions as independent in the age pool, the all-cohort module pools and the genome-wide consensus.

## Reproduction checks (`w76_model.log`)

The `w58_original` handling (BA4 + BA9) reproduces the committed results:

- W58 per-cohort effects, the age pool and the module pools, plus the W61 Knapp–Hartung tests, to within 1e-8.
- The W60 BA4-only age ≥ 70 pool.
- The W58 genome-wide meta, gene for gene.
- The W59 signature, all 158 genes with the same direction.
- The W59 NYGC tests. The largest relative difference in fry P is 5e-5. It comes from edgeR 4.8.1 on studio versus 4.8.2 in the committed run.

## Results

**Age pool** (`w76_age_pool.tsv`), ALS-up, standardised slope per year:

- W58 (BA4 + BA9): +0.025 (SE 0.011, I² 0.4%).
- With Pineda counted once, the slope is −0.010 (SE 0.033, I² 77%) under every handling. The cohorts disagree in sign: Li −0.086, Zelic −0.097, Pineda BA4 +0.038, discovery +0.029.
- The Ulm age correction therefore drops from +0.39 to about 0 SD (`w76_primary_pool_decomposition.tsv`).

**Primary motor pool** (Li, Ulm, Pineda BA4), ALS-up:

| Handling | d | z P | Knapp–Hartung P |
|---|---|---|---|
| W58 | 0.48 | 0.028 | 0.14 |
| BA4 / BA9 / joint | 0.39–0.40 | 0.15 | 0.32–0.33 |
| Ulm uncorrected (reference) | 0.33 | 0.15 | — |

The whole change comes from the Ulm age correction. The other two cohort effects are unchanged.

**Age ≥ 70 sensitivity** (`w76_age70_meta.tsv`) is unstable. It has 7 ALS versus 9–10 control donors, and the slope estimate is +0.070 with BA4 and +0.081 with BA9.

**Genome-wide consensus, run (ii)** (`w76_consensus_overlap.tsv`):

- The 159 consensus genes fall to 35 with BA4 only, 12 with BA9 only and 31 with the joint model. 28, 11 and 30 of them, respectively, are in the W58 set, all with the same direction.
- In run (iii), which has no BA9, the count falls from 111 to 80–88 through the gene-level Ulm correction alone.
- The new handlings use `min_k = 3` with 4 cohorts. This tests more genes than W58, so part of the drop comes from the larger BH family.

**Revised signature in NYGC bulk** (`w76_w59_tests.tsv`). The primary signature has 21 up and 13 down genes (sha256 `2b6ec75f...`).

- W55 design: confirmed in all 4 tests (BH 0.0012–0.0099). W58 confirmed only 3 of 4, because motor-cortex up had P = 0.096.
- Adding the myeloid and vascular scores keeps motor cortex (BH 0.034) and loses spinal cord (up P = 0.32), as in W58.
- Excluding the overlap-fingerprinted donors keeps spinal cord, motor-cortex down, and loses motor-cortex up (P = 0.61), as in W58.
- The S2 joint signature (30 genes) gives the same pattern.
- The S1 BA9 signature (11 genes) is not confirmed.

## Reading

- The positive W58 primary pool depended on an age slope that was inflated by counting the same Pineda donors twice. With independent contrasts, the external nuclear estimate is positive but not significant (d ≈ 0.4, P = 0.15). This matches the uncorrected-Ulm sensitivity.
- The 158-gene consensus also depended on the double counting. A smaller signature with independent contrasts, 34 genes, replicates in NYGC bulk at least as well as the 158-gene one, with the same composition sensitivity in spinal cord.
