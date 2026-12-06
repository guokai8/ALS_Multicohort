"""W50 post hoc (labelled as such): Pineda BA4 ALS vs PN module and pseudobulk scores adjusted for sex and
log10 astrocyte library depth. Reconstructs w50_post_hoc_depth_adjusted.tsv from w50_donor_module_scores.tsv
with the W50 model (run_w50_pineda_final15_validation.fit). The script was missing from the release and was
recovered during the A1 reproduction audit.
"""

import numpy as np
import pandas as pd

from p01_paths import project_root
from run_w50_pineda_final15_validation import contrast_frame, fit

OUT = project_root() / "results" / "W50_Pineda_final15_validation"


def main() -> None:
    scores = pd.read_csv(OUT / "w50_donor_module_scores.tsv", sep="\t")
    scores["log10_library_size"] = np.log10(scores["mean_library_size"])
    rows = []
    for module in ("up", "down"):
        sub = contrast_frame(scores[scores["module"].eq(module) & scores["scope"].eq("BA4")], "ALS_vs_PN")
        for response in ("module_score", "pseudobulk_score"):
            r = fit(sub, response, ["Sex", "log10_library_size"])
            rows.append({"module": module, "response": response, "covariates": r["covariates"], "beta": r["beta"],
                         "ci_low": r["ci_low"], "ci_high": r["ci_high"], "p_value": r["p_value"],
                         "n": r["n_case_donors"] + r["n_control_donors"], "analysis": "post_hoc_BA4_depth_adjusted"})
    pd.DataFrame(rows).to_csv(OUT / "w50_post_hoc_depth_adjusted.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
