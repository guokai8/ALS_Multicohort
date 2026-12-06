# Amendment 25: do independent ALS astrocyte-nucleus signatures show the same lineage pattern in spinal motor territories? (W87)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 14, 21 and 24
Status: committed **before** any W87 spatial model was fitted. Post hoc and exploratory.

## Why

W86 found that within the 15-gene ALS-up module, the motor-territory gradient is carried by myeloid- and vascular-assigned genes, while astrocyte-assigned genes show none. W87 asks whether this holds for ALS-up gene sets derived from astrocyte-annotated nuclei in other, independent studies. If it does, the result is a general property of astrocyte-nucleus signatures and not of one module.

## Already observed (declared)

- All W53, W54, W72, W77, W81 and W86 outputs.
- While preparing this amendment, for Masrori et al. 2025 astrocyte DE (STable25, STable27, STable28), only the number of genes at p_val_adj < 0.05 per sign and the logFC of 10 marker genes were read. In this workbook ALS effect = −avg_log2FC (W53).
- For the Pineda BA4 2019-campaign genome-wide model (W51), only the count of FDR < 0.05 genes (4) and of genes with P < 0.01 and logFC > 0.5 (336) was read.
- No territory statistic for any of these sets has been computed.

## Source signatures (ALS-up in astrocyte-annotated nuclei)

All sets exclude the 29 W34 module genes, the W70 myeloid score genes and the W83 protein-panel genes, so that no set overlaps the discovery module or the scores used for adjustment.

| Set | Source | Rule |
|---|---|---|
| S1 Masrori SC sALS | Masrori 2025 STable28, astrocytes, sALS vs healthy, spinal cord | −avg_log2FC > 0.25 and p_val_adj < 0.05; top 100 by effect |
| S2 Masrori SC C9 | STable27, C9-ALS vs healthy, spinal cord | same |
| S3 Masrori MC sALS | STable25, sALS vs healthy, motor cortex | same |
| S4 Pineda BA4 | W51 2019-campaign model without PMI, astrocyte pseudobulk | logFC > 0.5 and P < 0.01; top 100 by P |
| S5 Li BA4 C9 | W54 primary C9-ALS vs control, astrocyte pseudobulk | logFC > 0.5 and P < 0.01; top 100 by P |

Masrori p values treat nuclei as replicates (W53), so they are used only for selection, not as evidence.

## Lineage assignment (one rule for all sets)

Use the W72 Zelic ALS-cord lineage pseudobulk: 6 lineages, units with at least 20 nuclei, ALS donors. The share of a gene in a lineage is its mean CPM across ALS donors in that lineage divided by the sum over the 6 lineages, as in W72.

- A gene is **astrocyte** if the astrocyte share is ≥ 0.40 and the astrocyte share is the largest.
- A gene is **non-astrocyte** if a non-astrocyte lineage has the largest share and that share is ≥ 0.40. Within non-astrocyte genes, the microglia/vascular subset is reported separately.
- Other genes are unassigned and not tested.
- Genes with mean CPM < 1 across all lineages are dropped.

For each set, report the number and fraction of genes in each class. **Descriptive prediction:** most genes in an astrocyte-nucleus ALS-up set are astrocyte-assigned.

## Territory test (W86 model)

Use the W67 lumbar grey and W68 cervical grey comparisons with the same units, donors and design as W77/W86. For each set × class (astrocyte, non-astrocyte), and each cohort:

- The donor-level motor-minus-sensory difference of the class score (mean voom log-CPM of the class genes present) is regressed on disease. Covariates: sex and age in lumbar, none in cervical.
- Cohorts are combined by a Stouffer test of one-sided P values (ALS > control).

A class with fewer than 5 genes present in a cohort is not tested in that cohort.

## Primary comparison

The **difference** in the gradient between the non-astrocyte and astrocyte classes of the same set:

- Within each donor, take Δ(non-astrocyte) − Δ(astrocyte), regress it on disease, and combine the two cohorts as above.
- The one-sided direction is non-astrocyte > astrocyte.
- BH is applied over the 5 sets.

**Summary.** A sign test across sets: in how many of the testable sets is the difference positive?

## Reading

- If the non-astrocyte − astrocyte difference is positive in most sets, and BH < 0.05 in at least 3 sets, the W86 pattern generalises: in spinal motor territories, the disease gradient of astrocyte-nucleus ALS signatures is carried by their non-astrocyte genes.
- If not, the W86 result is reported as specific to the discovery module.

## Outputs

`results/W87_signature_generality/`, with a log and the gene sets with their lineage classes.
