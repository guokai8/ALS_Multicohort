# Amendment 23: is the ALS-up module more strongly coupled to the activated-myeloid gradient in spinal grey matter than in spinal white matter? (W85)

Date: 2026-12-05
Amends: plan v1.0 (sha256 da63b81a...bfb3bd); Amendments 21 and 22
Status: committed **before** any W85 model was fitted. Post hoc and exploratory.

## Why

W84 found that the activated-myeloid score has a positive territory × disease interaction in white matter (motor tracts versus dorsal columns), whereas the ALS-up module does not. In grey matter both are positive (W67/W68/W81).

"Significant in one place, not significant in another" is not a test of difference. W85 tests the difference directly.

## Already observed (declared)

- All W67, W68, W77, W78, W81, W83 and W84 outputs. These include the per-compartment donor-level interaction β for the ALS-up module and for the activated score.
- No joint grey–white model and no coupling slope have been computed.

## Data

For each cohort, take the four territory units per donor with the same donors as W67/W68 primary:

- **Lumbar GSE330224:** ventral horn, dorsal horn, lateral funiculus and dorsal columns. Donors are kept if they have all four.
- **Cervical GSE288365:** anterior horn, other grey, lateral/ventral white and dorsal columns. Donors NEUVM032BF2 and NEUWD570BTK are excluded. Donors are kept if they have all four.

**Unit scores.**

- ALS-up: mean voom log-CPM of the module genes. voom is run once over all four territories of the cohort, with design `~ territory * disease`.
- Activated: the W70/W78 TMM log-CPM score (prior 1), computed over the same four-territory unit set and centred.

For each donor and compartment c ∈ {grey, white}:

- Δup_c = motor − sensory ALS-up score.
- Δact_c = motor − sensory activated score.

## Tests

**1. Disease × compartment on the module gradient (primary).**

- Fit `Δup ~ disease * compartment (+ sex + age in lumbar)` with a donor random intercept, using `lmerTest`, Satterthwaite df.
- The coefficient `diseaseALS:compartmentgrey` is the extra ALS module gradient in grey compared with white.
- One-sided in the expected direction (grey > white).

**2. Coupling difference.**

- Fit `Δup ~ Δact * compartment (+ disease + sex + age in lumbar)` with a donor random intercept.
- The coefficient `Δact:compartmentgrey` tests whether the module gradient tracks the activation gradient more strongly in grey than in white.
- Report the slope in each compartment as well.

**3. Same for the activated score.** Fit `Δact ~ disease * compartment` and report the result. Expected null: the activation gradient is present in both compartments.

Each cohort is fitted separately. Two cohorts are combined by a Stouffer test of one-sided P values (directions as above). **Primary family:** tests 1 and 2, combined P each, BH over 2.

**Robustness.** Leave one donor out for test 1 in each cohort.

## Reading

- If test 1 is positive with BH < 0.05, and test 3 shows no corresponding grey-versus-white difference, then the module gradient is grey-matter-specific while the activated-myeloid gradient is not.
- If test 2 is also positive, the module follows myeloid activation more closely in grey matter.
- Either result supports the reading that the module marks a grey-matter co-response rather than myeloid activation alone. A null result in test 1 means that the W84 contrast is not established, and the manuscript must not claim a grey/white dissociation.

## Outputs

`results/W85_grey_white_coupling/`, with a log.
