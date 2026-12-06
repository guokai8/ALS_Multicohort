#!/usr/bin/env bash
# A1 reproduction audit: re-run the W50-W75 builders and analyses in pipeline
# order into a separate project root, then compare every result table with the
# submitted 07_results (compare_a1_results.py).
#
# Usage: run_a1_reproduction_audit.sh <audit_root> <source_data_root> <submitted_results_dir>
# The audit root must already hold a copy of the release-candidate results/,
# metadata/, pseudobulk/ and an intermediate/ directory (the discovery outputs
# W01-W34 are inputs and are not re-run).
set -uo pipefail

AUDIT_ROOT=$1
export P01_PROJECT_ROOT=$AUDIT_ROOT
export P01_SOURCE_DATA_ROOT=$2
export P01_PLAN_ROOT=$AUDIT_ROOT/reports
SUBMITTED=$3
SCRIPTS=$(cd "$(dirname "$0")" && pwd)
RSCRIPT=${RSCRIPT:-Rscript}
PYTHON=${PYTHON:-python3}
LOG=$AUDIT_ROOT/a1_logs
mkdir -p "$LOG" "$P01_PLAN_ROOT"

STEPS=(
  run_w50_pineda_final15_validation.py run_w50_post_hoc_depth.py build_w51_pineda_astrocyte_pseudobulk.py
  run_w51_pineda_ba4_discovery_matched_limma.R run_w51_post_hoc_batch_verification.py
  run_w51_post_hoc_campaign2019.R run_w51_post_hoc_pmi_vs_composition.R run_w51_pineda_s06_lookup.py
  build_w52_ulm_astrocyte_pseudobulk.py run_w52_ulm_motor_cortex_validation.R
  run_w52_post_hoc_age_bias_bound.R run_w54_annotation_rule_check_ulm.py
  build_w54_li2023_astrocyte_pseudobulk.py run_w54_li2023_motor_cortex_validation.R run_w54_post_hoc_depth.R
  run_w53_masrori_astrocyte_lookup.py
  build_w55_nygc_holdout_inputs.py run_w55_nygc_bulk_holdout.R run_w55_clinical_source_data.R
  build_w56_lineage_pseudobulk.py run_w56_e1_celltype_specificity.py run_w56_e2_celltype_disease_shift.R
  run_w56_e3_nygc_composition_retest.R build_w57_ambient_inputs.py run_w57_ambient_contamination_test.R
  run_w56_e3_gene_source_data.R
  build_w58_zelic_astrocyte_pseudobulk.py run_w58_multicohort_meta.R
  run_w59_nygc_consensus_signature_holdout.R run_w60_age70_sensitivity.R
  run_w61_small_k_meta_inference.R run_w62_discovery_confounder_audit.R
  run_w63_pathway_context.R run_w64_bulk_published_composition.R run_w65_ligand_receptor_context.R
  build_w66_visium_pseudobulk.py run_w66_spatial_disease_tests.R run_w66_spatial_colocalisation.py
  run_w66_post_hoc_sensitivity.py build_w67_annotation_pseudobulk.py run_w67_motor_selectivity.R
  extract_w68_gse288365_metadata.R build_w68_gse288365_pseudobulk.R run_w68_replication.R
  run_w68_protein_colocalisation.R run_w69_dose_response_and_combination.R
  run_w70_microglia_adjusted_territory.R
  build_w71_maniatis_pseudobulk.py run_w71_mouse_time_course.R run_w71_human_colocalisation.py
  run_w72_zelic_disease_cell_source.py run_w72_lineage_de.R
  run_w73_generic_signature_comparison.R run_w74_within_lineage_source.R run_w75_spinal_cord_proteome.R
)

# START_FROM=<step name> resumes after a partial run; earlier steps are skipped.
STATUS=$LOG/a1_step_status.tsv
[ -n "${START_FROM:-}" ] || printf "step\texit_code\tminutes\n" > "$STATUS"
SKIP_LIST=${SKIP_STEPS:-}
started=${START_FROM:+no}
cd "$(dirname "$SCRIPTS")"
for s in "${STEPS[@]}"; do
  [ "$s" = "${START_FROM:-}" ] && started=yes
  [ "${started:-yes}" = no ] && continue
  case " $SKIP_LIST " in *" $s "*) echo "A1 step $s skipped"; continue ;; esac
  t0=$(date +%s)
  case $s in
    run_w51_post_hoc_pmi_vs_composition.R)  # takes the W51 results folder as its only argument
      "$RSCRIPT" "$SCRIPTS/$s" "$AUDIT_ROOT/results/W51_Pineda_BA4_discovery_matched_limma" > "$LOG/${s%.*}.log" 2>&1 ;;
    *.R) "$RSCRIPT" "$SCRIPTS/$s" > "$LOG/${s%.*}.log" 2>&1 ;;
    *.py) "$PYTHON" "$SCRIPTS/$s" > "$LOG/${s%.*}.log" 2>&1 ;;
  esac
  rc=$?
  printf "%s\t%s\t%.1f\n" "$s" "$rc" "$(echo "($(date +%s) - $t0) / 60" | bc -l)" >> "$STATUS"
  echo "A1 step $s exit $rc"
done
"$PYTHON" "$SCRIPTS/compare_a1_results.py" "$SUBMITTED" "$AUDIT_ROOT/results" "$LOG/a1_table_comparison.tsv"
echo "A1 DONE"
