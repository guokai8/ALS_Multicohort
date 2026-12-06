# Amendment 20: W80 design correction (stratified contrasts instead of a subtype covariate)

Date: 2026-12-05
Amends: Amendment 19, section W80
Status: committed **before** any W80 model was fitted. The only W80 inputs read so far are the subtype labels and their counts per region and diagnosis.

## Why

Amendment 19 planned to add the DANCer subtype as a covariate next to disease and to keep controls "with the reference level". This design is not identifiable. In motor cortex every control is "Not applicable", so subtype is defined only within ALS. A factor with levels Control and the ALS subtypes is then a refinement of the disease indicator, and the disease coefficient cannot be estimated next to it.

## Labels (already read)

Source: O'Neill et al. 2025, Cell Rep 44:115402, Table S1B (cortex) and Table S1G (cord), matched to W55 samples by `rna_id`.

W55 sample table, all samples:

| Region | Group | ALS-Glia | ALS-Ox | ALS-TE | Other | No label |
|---|---|---|---|---|---|---|
| Motor cortex | ALS | 32 | 150 | 16 | — | 75 |
| Motor cortex | Control | — | — | — | 24 "Not applicable" | 9 |
| Spinal cord | ALS | 213 (Glia-cord) | 135 (Ox-cord) | — | — | 84 |
| Spinal cord | Control | 13 (Glia-cord) | 46 (Ox-cord) | — | — | 23 |

The cord classifier assigns labels to controls too. These control labels are not used. Every control is treated as Control.

## Corrected design

Use the W55 primary design, prepare() and covariates, with blocked fry on donor. The single disease term is replaced by a group factor with Control as the reference. ALS samples without a label are dropped. All controls are kept.

1. **Glia split.** Groups are Control, ALS-Glia and ALS-non-Glia.
   - Contrasts: ALS-Glia − Control and ALS-non-Glia − Control.
   - This is the primary W80 test. BH is applied over 2 contrasts × 2 regions.
2. **Per subtype.** Groups are Control and each subtype separately: cortex Glia/Ox/TE, cord Glia-cord/Ox-cord.
   - Each subtype is contrasted with Control. Reported descriptively.
3. **Within ALS.** The ALS-up module score of each sample is the mean voom log-CPM of the module genes. Report it by subtype, with a Kruskal–Wallis test.
4. **Reference.** The W55 primary fry on the same labelled-ALS-plus-control sample set, so that dropping unlabelled samples is accounted for.

## Reading (unchanged from Amendment 19)

- If ALS-non-Glia − Control is in the expected direction with BH < 0.05 in a region, the module is not reducible to ALS-Glia in that region.
- If only ALS-Glia − Control holds, report that as an overlap.

Output: `results/W80_nygc_subtype_conditioning/`.
