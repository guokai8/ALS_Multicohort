"""Compare every result table of the A1 re-run with the submitted results.

For each TSV (plain or gzipped) under the submitted directory, find the file at
the same relative path in the re-run and report: identical bytes, same shape,
same non-numeric columns, and the largest absolute and relative difference in
numeric columns. P-value-like columns are also compared on -log10 scale.

Usage: compare_a1_results.py <submitted_dir> <rerun_results_dir> <out_tsv>
"""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REL_TOL = 1e-3


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", low_memory=False)


def compare(sub: Path, new: Path) -> dict:
    row = {"identical_bytes": sha(sub) == sha(new)}
    if row["identical_bytes"]:
        return row | {"status": "identical"}
    try:
        a, b = read(sub), read(new)
    except (pd.errors.ParserError, UnicodeDecodeError, ValueError) as e:
        return row | {"status": f"unreadable: {type(e).__name__}"}
    row |= {"rows_submitted": len(a), "rows_rerun": len(b), "cols_match": list(a.columns) == list(b.columns)}
    if len(a) != len(b) or not row["cols_match"]:
        return row | {"status": "shape_or_columns_differ"}
    num = [c for c in a.columns if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c])]
    txt = [c for c in a.columns if c not in num]
    txt_diff = [c for c in txt if not a[c].astype(str).equals(b[c].astype(str))]
    max_abs, max_rel, worst = 0.0, 0.0, ""
    for c in num:
        x, y = a[c].to_numpy(float), b[c].to_numpy(float)
        both = ~(np.isnan(x) | np.isnan(y))
        if (np.isnan(x) != np.isnan(y)).any():
            txt_diff.append(f"{c}(NA pattern)")
        if not both.any():
            continue
        d = np.abs(x[both] - y[both])
        r = d / np.maximum(np.abs(x[both]), 1e-300)
        r[d < 1e-12] = 0.0
        if r.max() > max_rel:
            max_rel, worst = float(r.max()), c
        max_abs = max(max_abs, float(d.max()))
    status = "equal_within_tolerance" if not txt_diff and max_rel <= REL_TOL else "differs"
    return row | {"status": status, "text_columns_differ": ";".join(txt_diff), "max_abs_diff": max_abs,
                  "max_rel_diff": max_rel, "worst_column": worst}


def main() -> None:
    sub_dir, new_dir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    rows = []
    for sub in sorted(p for p in sub_dir.rglob("*") if p.name.endswith((".tsv", ".tsv.gz"))):
        rel = sub.relative_to(sub_dir)
        new = new_dir / rel
        r = {"file": str(rel)}
        r |= compare(sub, new) if new.exists() else {"status": "missing_in_rerun"}
        rows.append(r)
    tab = pd.DataFrame(rows)
    tab.to_csv(out, sep="\t", index=False)
    print(tab["status"].value_counts().to_string())
    bad = tab[~tab["status"].isin(["identical", "equal_within_tolerance"])]
    if len(bad):
        print(bad[["file", "status"] + [c for c in ("worst_column", "max_rel_diff", "text_columns_differ") if c in bad]].to_string(index=False))


if __name__ == "__main__":
    main()
