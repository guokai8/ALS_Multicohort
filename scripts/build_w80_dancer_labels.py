"""W80 input: DANCer subtype labels per NYGC sample from O'Neill et al. 2025 (Cell Rep 44:115402),
Supplementary Data 2 (Tables S1B cortex and S1G cord).

Download NIHMS2069122-supplement-3.xlsx from PMC12011103 (Europe PMC supplementary files) and place it under
<P01_SOURCE_DATA_ROOT>/Other_Datasets/ONeill2025_DANCer/. Writes metadata/oneill2025_dancer_subtypes.tsv,
which is not redistributed in this repository.
"""

import csv
from pathlib import Path

import openpyxl

from p01_paths import source_data_root

SRC = source_data_root() / "Other_Datasets" / "ONeill2025_DANCer" / "NIHMS2069122-supplement-3.xlsx"
OUT = Path(__file__).resolve().parents[1] / "metadata" / "oneill2025_dancer_subtypes.tsv"
SHEETS = {"TableS1B": "S1B_cortex", "TableS1G": "S1G_cord"}


def main() -> None:
    wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
    rows = []
    for sheet, label in SHEETS.items():
        data = list(wb[sheet].iter_rows(min_row=2, values_only=True))
        header = [str(h) for h in data[0]]
        col = {h: header.index(h) for h in ("Sample", "Tissue", "Patient ID", "Group", "ALS Subtype")}
        for r in data[1:]:
            if r[0]:
                rows.append([r[col["Sample"]], r[col["Tissue"]], r[col["Patient ID"]], r[col["Group"]], r[col["ALS Subtype"]], label])
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["rna_id", "tissue", "patient_id", "group", "dancer_subtype", "source_table"])
        w.writerows(rows)
    print(f"wrote {len(rows)} labels to {OUT}")


if __name__ == "__main__":
    main()
