"""Assemble the Nature Communications Source Data workbook: one sheet per main-figure panel.

Panels reused from the v2 figure scripts take their source TSVs from the v2 figure folders; panels drawn for the
NC figures take them from the FigNC* folders. Usage: build_nc_source_data.py <out.xlsx>
"""

import sys

import pandas as pd

from p01_paths import project_root

FIG = project_root() / "results" / "Figures_v2"
PANELS = [
    ("Fig1a", "FigNC1_design", "panel_a_logic"),
    ("Fig1b", "Fig1_study_design", "panel_c_cohorts"),
    ("Fig2a", "Fig5_NYGC_bulk_holdout", "panel_a_frozen_module_tests"),
    ("Fig2b", "FigS3_holdout_genes", "gene_level_fold_changes"),
    ("Fig2c", "FigNC2_bulk", "panel_c_subtype_onset"),
    ("Fig3a", "FigNC3_territory_gradient", "panel_a_interaction_effects"),
    ("Fig3b", "FigNC3_territory_gradient", "panel_b_leave_one_donor_out"),
    ("Fig3c", "FigNC3_territory_gradient", "panel_c_protein_interaction"),
    ("Fig3d", "FigNC3_territory_gradient", "panel_d_myeloid_adjustment"),
    ("Fig4a", "FigNC4_components", "panel_a_lineage_share"),
    ("Fig4b", "FigNC4_components", "panel_b_module_groups"),
    ("Fig4c", "FigNC4_components", "panel_c_independent_sets"),
    ("Fig5a", "Fig3_cohort_confounding", "panel_a_pineda_prefix_by_condition"),
    ("Fig5b", "Fig3_cohort_confounding", "panel_c1_ulm_age_by_group"),
    ("Fig5c_depth", "Fig3_cohort_confounding", "panel_d1_li_astrocyte_depth"),
    ("Fig5c_tests", "Fig3_cohort_confounding", "panel_d2_li_depth_adjustment"),
    ("Fig5d", "FigNC5_nuclear_design", "panel_d_age_slopes"),
    ("Fig5e", "FigNC5_nuclear_design", "panel_e_forest"),
]


def main() -> None:
    out = sys.argv[1]
    index = []
    with pd.ExcelWriter(out) as xw:
        for sheet, folder, name in PANELS:
            path = FIG / folder / "source_data" / f"{name}.tsv"
            df = pd.read_csv(path, sep="\t")
            df.to_excel(xw, sheet_name=sheet, index=False)
            index.append({"sheet": sheet, "rows": len(df), "source_file": f"{folder}/source_data/{name}.tsv"})
        pd.DataFrame(index).to_excel(xw, sheet_name="Index", index=False)
    print(pd.DataFrame(index).to_string(index=False))


if __name__ == "__main__":
    main()
