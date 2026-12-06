#!/usr/bin/env python3
"""Build the NC v4 Supplementary Tables (Additional file 1) from the v2 tables plus W76-W87.

Sheet labels follow the uploaded v2 workbook: S1 test registry, S2 deviations, S3a-S3t
exploratory context. This script adds:
  S0   analysis plan and amendments 1-25 (SHA-256, plan commit, governed result commit);
  S1   W76-W87 registry rows and a `status` column (superseded W58/W59/W60/W61 rows marked);
  S3u-S3ae compact W76-W87 result tables.
All values are read from committed result tables and git; nothing is re-computed.

Usage: build_nc_supplementary_tables.py <results_dir> <out.xlsx>
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "supplementary_tables"
PLANS = ROOT / "docs" / "analysis_plans"
COLS = pd.read_csv(DOCS / "Supplementary_Table_S2_test_registry.tsv", sep="\t", nrows=0).columns.tolist()

# amendment, analyses governed, scope, result commit
NEW_PLANS = [
    (18, "W76", "Pineda BA4/BA9 donor dependence in the age pool, module pools and consensus signature", "5e58ff5"),
    (19, "W77-W80", "Spatial donor influence and CIs, myeloid adjustment table, discovery label permutation, ALS-Glia conditioning", "3db9b6d"),
    (20, "W80", "Correction of the W80 design to stratified subtype contrasts", "96ae59e"),
    (21, "W81, W82", "Territory interaction of the myeloid scores; onset-site dependence in NYGC bulk", "92c56e1"),
    (22, "W83, W84", "Protein territory interaction; anatomical specificity of the activated-myeloid gradient", "71c299d"),
    (23, "W85", "Grey-white coupling of the module and activated-myeloid gradients", "a6a74e1"),
    (24, "W86", "Lineage-resolved territory gradients of the ALS-up module", "24c0d67"),
    (25, "W87", "Lineage pattern in independent astrocyte-nucleus ALS-up signatures", "513ebf6"),
]
SUPERSEDED = {
    "W58": "Superseded by W76 (Pineda BA4 and BA9 share 29 donors; pools with both regions and the age pool double-count them)",
    "W60": "Superseded by W76 (age pool counted shared Pineda donors twice)",
    "W61": "Superseded by W76 (Knapp-Hartung on W58 pools; see W76 rows)",
    "W59": "Superseded by W76 (158-gene signature counted shared Pineda donors twice; 34-gene signature in W76 rows)",
}


def git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout.strip()


def commit_info(rev: str) -> tuple[str, str]:
    h, t = git("show", "-s", "--format=%h|%ad", "--date=format:%Y-%m-%d %H:%M:%S %z", rev).split("|")
    return h, t


def plan_table() -> pd.DataFrame:
    old = pd.read_csv(DOCS / "Supplementary_Table_S1_analysis_plan_documents.tsv", sep="\t")
    rows = []
    for n, governs, scope, res_rev in NEW_PLANS:
        path = next(PLANS.glob(f"*_AMENDMENT_{n}.md"))
        revs = git("log", "--reverse", "--format=%h", "--", str(path.relative_to(ROOT))).split()
        first, last = commit_info(revs[0]), commit_info(revs[-1])
        res = commit_info(res_rev)
        if not last[1] < res[1]:
            raise RuntimeError(f"Amendment {n} is not committed before its result commit")
        status = next(l for l in path.read_text().splitlines() if l.startswith("Status:")).removeprefix("Status:").replace("**", "").strip()
        rows.append({"document": f"docs/analysis_plans/{path.name}", "version": f"Analysis document {n}", "scope": scope,
                     "governs": governs, "commit": first[0], "commit_time": first[1],
                     "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "status_at_commit": status,
                     "governed_result_commit": res[0], "governed_result_time": res[1],
                     "later_edit_commit": last[0] if len(revs) > 1 else ""})
    return pd.concat([old.assign(later_edit_commit=""), pd.DataFrame(rows)], ignore_index=True)


def r(res: Path, rel: str) -> pd.DataFrame:
    return pd.read_csv(res / rel, sep="\t")


def row(analysis, test_id, phase, cohort, region, contrast, design, gene_set, effect_type, effect, src,
        lo=None, hi=None, fry=None, other_type=None, other=None, fdr=None, fam=None, n_case=None, n_control=None, n_genes=None):
    return {"analysis": analysis, "test_id": test_id, "phase": phase, "cohort": cohort, "region": region, "contrast": contrast,
            "design": design, "gene_set": gene_set, "n_case": n_case, "n_control": n_control, "n_genes_tested": n_genes,
            "effect_type": effect_type, "effect": effect, "effect_ci_low": lo, "effect_ci_high": hi, "fry_p": fry,
            "camera_p": None, "other_p_type": other_type, "other_p": other, "fdr": fdr, "fdr_family": fam,
            "source_file": f"results/{src}"}


COH = {"lumbar_GSE330224": "GSE330224 Visium lumbar cord", "cervical_GSE288365": "GSE288365 Visium CytAssist cervical cord"}
GREY = "motor vs sensory grey matter"


def registry_rows(res: Path) -> pd.DataFrame:
    out = []
    # W76: primary motor pool per Pineda handling, and the 34-gene consensus NYGC tests.
    src = "W76_pineda_dependence/w76_module_meta.tsv"
    for _, m in r(res, src).query("pool == 'primary_motor'").iterrows():
        out.append(row("W76", f"primary_motor:{m.handling}", "Post hoc correction (analysis document 18, primary)" if m.handling == "primary_BA4"
                       else "Post hoc correction (analysis document 18, sensitivity)" if m.handling != "w58_original" else "Reproduction of superseded W58 pool",
                       "Li 2023; Ulm (age-corrected); Pineda BA4", "motor cortex", "ALS vs control", f"REML random effects; Pineda handling {m.handling}",
                       "ALS-up module (15 genes)" if m.module == "up" else "ALS-down module (14 genes)", "pooled d", m.pooled_d, src,
                       m.z_ci_low, m.z_ci_high, other_type="z P; Knapp-Hartung P in design", other=m.z_p, n_genes=None)
                   | {"design": f"REML random effects; Pineda handling {m.handling}; Knapp-Hartung P = {m.hksj_p:.3g}"})
    src = "W76_pineda_dependence/w76_w59_tests.tsv"
    t = r(res, src)
    for _, m in t[t.handling.isin(["primary_BA4", "S1_BA9", "S2_joint"])].iterrows():
        prim = m.handling == "primary_BA4" and m.analysis == "1_primary_W55_design"
        out.append(row("W76", f"{m.handling}:{m.analysis}:{m.region}", "Confirmatory replacement of W59 (analysis document 18)" if prim else
                       "Sensitivity (analysis document 18)", "NYGC bulk hold-out", m.region, "ALS vs control", f"W59 design {m.analysis}",
                       f"Consensus {m.module.split('_')[0]} ({m.n_module_genes_tested} genes, {m.handling})", "median logFC", m.median_logFC, src,
                       fry=m.fry_p, fdr=m.fry_BH, fam="BH over 4 per design", n_case=m.n_als_donors, n_control=m.n_control_donors,
                       n_genes=m.n_module_genes_tested))
    # W77: donor-level interaction effect sizes.
    src = "W77_spatial_donor_influence/w77_interaction_effect_sizes.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W77", f"{m.cohort}:donor_level_interaction", "Exploratory (analysis document 19)", COH[m.cohort], GREY,
                       "Territory x disease interaction", "Donor motor-minus-sensory ALS-up score ~ disease", "ALS-up module (15 genes)",
                       "beta (log2)", m.beta, src, m.ci_low, m.ci_high, fry=m.fry_p, other_type="lm P", other=m.p, n_case=m.n_als, n_control=m.n_control))
    # W78: myeloid adjustment, bulk split.
    src = "W78_myeloid_adjustment_table/w78_adjusted_interaction_table.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W78", f"{m.cohort}:{m.model}", "Exploratory (analysis document 19)", COH[m.cohort], GREY, "Territory x disease interaction",
                       f"Donor-level model + {m.model}; attenuation {m.attenuation:.2f}", "ALS-up module (15 genes)", "beta (log2)", m.beta, src,
                       m.ci_low, m.ci_high, fry=m.fry_p, other_type="lm P", other=m.p, n_case=m.n_als, n_control=m.n_control))
    src = "W78_myeloid_adjustment_table/w78_nygc_spinal_split_myeloid.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W78", f"nygc_spinal:{m.design}", "Exploratory (analysis document 19)", "NYGC bulk hold-out", "spinal_cord", "ALS vs control",
                       f"W55 primary + {m.design}", "ALS-up module (15 genes)", "median logFC", m.median_logFC, src, fry=m.fry_p,
                       n_case=m.n_als_donors, n_control=m.n_control_donors, n_genes=m.n_module_genes_tested))
    # W79: discovery permutation.
    src = "W79_discovery_permutation/w79_permutation_summary.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W79", f"label_permutation:{m.set}", "Post hoc (analysis document 19)", "GSE330130 discovery", "motor cortex",
                       "ALS vs control (relabelled)", f"W33 model; {m.n_perm} label assignments", "Discovery genome-wide", "n FDR < 0.05 genes (observed 29)",
                       29, src, other_type="empirical P (>= 29 genes)", other=m.p_n_fdr05_ge_observed, n_case=11, n_control=7))
    # W80, W82.
    src = "W80_nygc_subtype_conditioning/w80_subtype_contrasts.tsv"
    for _, m in r(res, src).query("module == 'up'").iterrows():
        out.append(row("W80", f"{m.region}:{m.contrast}", "Exploratory (analysis documents 19-20)" + (", primary" if m.grouping == "glia_split" else ""),
                       "NYGC bulk hold-out", m.region, m.contrast, f"W55 primary design, group factor ({m.grouping})", "ALS-up module (15 genes)",
                       "fry direction " + m.fry_direction, None, src, fry=m.fry_p, fdr=m.fry_BH_primary,
                       fam="BH over 4 (glia split)" if m.grouping == "glia_split" else None, n_case=m.n_donors_group, n_control=m.n_control_donors))
    src = "W82_onset_site/w82_onset_contrasts.tsv"
    for _, m in r(res, src).query("module == 'up'").iterrows():
        out.append(row("W82", f"{m.region}:{m.level}:{m.contrast}", "Exploratory (analysis document 21)", "NYGC bulk hold-out", f"{m.region} ({m.level})",
                       m.contrast, "W55 primary design, Control / ALS_limb / ALS_bulbar", "ALS-up module (15 genes)", "fry direction " + m.fry_direction,
                       None, src, fry=m.fry_p, fdr=m.fry_BH_primary, fam="BH over 4" if pd.notna(m.fry_BH_primary) else None))
    # W81, W84 myeloid scores.
    src = "W81_myeloid_territory_interaction/w81_score_interaction.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W81", f"{m.cohort}:{m.score}", "Exploratory (analysis document 21)" + (", primary" if m.score == "activated" else ""),
                       COH[m.cohort], GREY, "Territory x disease interaction", "Donor motor-minus-sensory score ~ disease", f"{m.score} myeloid score",
                       "beta", m.beta, src, m.ci_low, m.ci_high, other_type="one-sided P", other=m.p_one_sided, n_case=m.n_als, n_control=m.n_control))
    src = "W84_gradient_specificity/w84_gradient_specificity.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W84", f"{m.comparison}:{m.score}", "Exploratory (analysis document 22)", m.comparison, m.comparison, "Territory x disease interaction",
                       f"Donor-level model; ALS-up fry P = {m.ALS_up_fry_p:.3g}", f"{m.score} myeloid score", "beta", m.beta, src, m.ci_low, m.ci_high,
                       other_type="one-sided P", other=m.p_one_sided, fdr=m.BH_activated_one_sided,
                       fam="BH over 3 (activated)" if pd.notna(m.BH_activated_one_sided) else None, n_case=m.n_als, n_control=m.n_control))
    # W83 protein.
    src = "W83_protein_territory_interaction/w83_protein_interaction.tsv"
    for _, m in r(res, src).query("summary == 'mean'").iterrows():
        out.append(row("W83", f"cervical:{m.protein}", f"Exploratory (analysis document 22, {m.role})", COH["cervical_GSE288365"],
                       "anterior horn vs other grey", "Territory x disease interaction", "Donor mean CLR motor-minus-sensory ~ disease",
                       f"Protein {m.protein}", "beta (CLR)", m.beta, src, m.ci_low, m.ci_high, other_type="one-sided P", other=m.p_one_sided,
                       fdr=m.BH_primary_one_sided, fam="BH over 2 (primary)" if pd.notna(m.BH_primary_one_sided) else None,
                       n_case=m.n_als, n_control=m.n_control))
    # W85.
    src = "W85_grey_white_coupling/w85_tests.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W85", f"{m.cohort}:{m.test}", "Exploratory (analysis document 23)" + (", primary (not met)" if not m.test.startswith("3") else ""),
                       COH[m.cohort], "grey and white matter", m.term, "lmer with donor intercept", "ALS-up module / activated score",
                       "estimate", m.estimate, src, other_type="one-sided P", other=m.p_one_sided, n_case=m.n_als, n_control=m.n_control))
    # W86, W87.
    src = "W86_lineage_gradients/w86_group_gradients.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W86", f"{m.cohort}:{m.group}:{m.model}", "Exploratory (analysis document 24)", COH[m.cohort], GREY,
                       "Territory x disease interaction", f"Donor-level model ({m.model})", f"ALS-up {m.group} genes ({m.genes})", "beta",
                       m.beta, src, m.ci_low, m.ci_high, fry=m.fry_p, other_type="one-sided P", other=m.p_one_sided,
                       n_case=m.n_als, n_control=m.n_control, n_genes=m.n_genes))
    src = "W87_signature_generality/w87_territory_tests.tsv"
    for _, m in r(res, src).iterrows():
        out.append(row("W87", f"{m.cohort}:{m.set}:{m.contrast}", "Exploratory (analysis document 25)" +
                       (", primary (not met)" if m.contrast == "non_astrocyte_minus_astrocyte" else ""), COH[m.cohort], GREY,
                       "Territory x disease interaction", "Donor-level model", f"{m.set} {m.contrast} genes", "beta", m.beta, src,
                       m.ci_low, m.ci_high, other_type="one-sided P", other=m.p_one_sided, n_genes=m.n_genes))
    return pd.DataFrame(out).reindex(columns=COLS)


def result_sheets(res: Path) -> dict[str, pd.DataFrame]:
    keep = lambda df, cols: df[[c for c in cols if c in df.columns]]
    return {
        "S3u": keep(r(res, "W76_pineda_dependence/w76_module_meta.tsv"),
                    ["pool", "handling", "module", "k", "cohorts", "pooled_d", "z_ci_low", "z_ci_high", "z_p", "hksj_p", "I2"]),
        "S3v": r(res, "W76_pineda_dependence/w76_consensus_overlap.tsv"),
        "S3w": r(res, "W77_spatial_donor_influence/w77_interaction_effect_sizes.tsv").merge(
            r(res, "W77_spatial_donor_influence/w77_donor_influence_summary.tsv").drop(columns=["full_beta", "full_fry_p"]), on="cohort"),
        "S3x": keep(r(res, "W78_myeloid_adjustment_table/w78_adjusted_interaction_table.tsv"),
                    ["cohort", "model", "fry_p", "beta", "ci_low", "ci_high", "p", "attenuation", "attenuation_ci_low", "attenuation_ci_high"]),
        "S3y": keep(r(res, "W80_nygc_subtype_conditioning/w80_subtype_contrasts.tsv"),
                    ["region", "grouping", "contrast", "module", "n_donors_group", "n_control_donors", "fry_direction", "fry_p", "fry_BH_primary"]),
        "S3z": r(res, "W81_myeloid_territory_interaction/w81_score_interaction.tsv"),
        "S3aa": keep(r(res, "W82_onset_site/w82_onset_contrasts.tsv"),
                     ["region", "level", "contrast", "module", "n_limb_donors", "n_bulbar_donors", "n_control_donors", "fry_direction", "fry_p", "fry_BH_primary"]),
        "S3ab": r(res, "W83_protein_territory_interaction/w83_protein_interaction.tsv"),
        "S3ac": r(res, "W84_gradient_specificity/w84_gradient_specificity.tsv"),
        "S3ad": pd.concat([r(res, "W85_grey_white_coupling/w85_tests.tsv").assign(table="per cohort"),
                           r(res, "W85_grey_white_coupling/w85_combined.tsv").assign(table="combined")], ignore_index=True),
        "S3ae": pd.concat([r(res, "W86_lineage_gradients/w86_group_gradients.tsv").assign(analysis="W86 module lineage groups"),
                           r(res, "W87_signature_generality/w87_territory_tests.tsv").assign(analysis="W87 independent signatures")], ignore_index=True),
    }


README = [
    ("S0", "Analysis plan v1.0 and analysis documents 1-25: commit, commit time, SHA-256, status at commit and the commit of the governed results. Each document precedes its results."),
    ("S1", "Registry of every test of the frozen modules and consensus signatures (W08, W50-W87). `status` marks results superseded by W76 because Pineda BA4 and BA9 share 29 donors."),
    ("S2", "Deviations from the plan and analysis documents, with reasons and timing."),
    ("S3a-S3t", "Exploratory biological context (W63-W75), as in the earlier submission."),
    ("S3u-S3v", "W76: module pools by Pineda handling; consensus gene counts and overlap with the superseded 158-gene signature."),
    ("S3w", "W77: donor-level ALS-up territory interaction with 95% CI and leave-one-donor-out summary."),
    ("S3x", "W78: ALS-up interaction without and with myeloid scores, with bootstrap attenuation CIs."),
    ("S3y, S3aa", "W80 molecular-subtype and W82 onset-site contrasts in NYGC bulk."),
    ("S3z, S3ac", "W81 myeloid-score territory gradients in spinal grey matter; W84 in white matter and motor cortex."),
    ("S3ab", "W83 protein territory interaction (cervical CytAssist)."),
    ("S3ad", "W85 grey-white joint models (primary criteria not met)."),
    ("S3ae", "W86 module lineage groups and W87 independent astrocyte-nucleus signatures (W87 primary criterion not met)."),
]


def main() -> None:
    res, out = Path(sys.argv[1]), Path(sys.argv[2])
    s1 = pd.read_csv(DOCS / "Supplementary_Table_S2_test_registry.tsv", sep="\t")
    # Only results that used both Pineda regions or the double-counted age pool are superseded; per-cohort
    # effects and the uncorrected-Ulm motor pool (Li, Ulm raw, Pineda BA4) are unaffected.
    affected = {"primary_motor_independent", "secondary_all_independent", "sens_all_ulm_uncorrected", "Ulm_M1_agecorrected",
                "w60_primary_motor_age70"}
    base = s1["test_id"].str.split(":").str[0]
    hit = ((s1.analysis == "W58") & base.isin(affected)) | ((s1.analysis == "W61") & base.isin(affected)) | s1.analysis.isin(["W59", "W60"])
    s1.insert(2, "status", "Current")
    s1.loc[hit, "status"] = s1.loc[hit, "analysis"].map(SUPERSEDED)
    new = registry_rows(res)
    new.insert(2, "status", "Current")
    new.loc[new.test_id.str.contains("w58_original"), "status"] = "Reproduction of the superseded W58 pool"
    s1 = pd.concat([s1, new], ignore_index=True)
    sheets = {"README": pd.DataFrame(README, columns=["table", "description"]), "S0": plan_table(), "S1": s1,
              "S2": pd.read_csv(DOCS / "Supplementary_Table_S3_deviations.tsv", sep="\t")}
    for k, f in zip("abcdefghijklmnopqrst", sorted(DOCS.glob("Supplementary_Table_S4?_*.tsv"))):
        sheets[f"S3{k}"] = pd.read_csv(f, sep="\t")
    sheets |= result_sheets(res)
    with pd.ExcelWriter(out) as xl:
        for name, df in sheets.items():
            df.to_excel(xl, sheet_name=name, index=False)
    for name, df in sheets.items():
        print(f"{name}\t{len(df)}")


if __name__ == "__main__":
    main()
