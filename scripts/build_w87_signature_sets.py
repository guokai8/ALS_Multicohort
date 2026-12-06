"""W87 (Amendment 25): build independent astrocyte-nucleus ALS-up gene sets and their lineage classes.

Sets S1-S3 come from Masrori et al. 2025 astrocyte DE (ALS effect = -avg_log2FC, W53),
S4 from the W51 Pineda BA4 2019-campaign model, S5 from the W54 Li C9-ALS model.
Lineage classes use the W72 Zelic ALS-cord lineage pseudobulk (units with >= 20 nuclei).
"""

import logging

import numpy as np
import pandas as pd

from p01_paths import project_root, source_data_root

logging.basicConfig(level=logging.INFO, format="%(message)s")
logger = logging.getLogger(__name__)

ROOT = project_root()
RES = ROOT / "results"
OUT = RES / "W87_signature_generality"
MASRORI = source_data_root() / "Other_Datasets/Masrori2025_NatNeuro/files/41593_2025_2075_MOESM2_ESM.xlsx"
TOP_N = 100
EXCLUDE = {"P2RY12", "CX3CR1", "CSF1R", "PTPRC", "CD68", "TREM2", "TYROBP", "CD163", "ITGAX", "TMEM119",
           "ITGAM", "HLA-DRA", "PECAM1", "ACTA2", "VIM"}


def masrori(sheet: str) -> list[str]:
    t = pd.read_excel(MASRORI, sheet_name=sheet)
    t = t.rename(columns={t.columns[0]: "gene"})
    t["als_logfc"] = -t["avg_log2FC"]
    t = t[(t["als_logfc"] > 0.25) & (t["p_val_adj"] < 0.05)]
    return t.sort_values("als_logfc", ascending=False)["gene"].astype(str).tolist()


def limma_table(path, annotation) -> list[str]:
    t = pd.read_csv(path, sep="\t")
    t["gene"] = t["gene_id"].map(annotation)
    t = t[(t["logFC"] > 0.5) & (t["P.Value"] < 0.01) & t["gene"].notna()]
    return t.sort_values("P.Value")["gene"].astype(str).tolist()


def lineage_classes() -> pd.DataFrame:
    d = RES / "W72_zelic_disease_cell_source" / "inputs"
    units = pd.read_csv(d / "w72_lineage_units.tsv", sep="\t")
    counts = pd.read_csv(d / "w72_lineage_pseudobulk_counts.tsv.gz", sep="\t", index_col=0)
    keep = units[(units["n_nuclei"] >= 20) & (units["disease"] == "ALS")]
    cpm = counts[keep["unit"]].div(counts[keep["unit"]].sum(axis=0), axis=1) * 1e6
    mean = cpm.T.join(keep.set_index("unit")["lineage"]).groupby("lineage").mean().T
    share = mean.div(mean.sum(axis=1), axis=0)
    top = share.idxmax(axis=1)
    top_share = share.max(axis=1)
    cls = np.where(top_share < 0.40, "unassigned", np.where(top == "Astrocyte", "astrocyte", "non_astrocyte"))
    out = pd.DataFrame({"top_lineage": top, "top_share": top_share, "class": cls, "max_mean_cpm": mean.max(axis=1)})
    out.loc[out["max_mean_cpm"] < 1, "class"] = "low_expression"
    out["myeloid_vascular"] = out["top_lineage"].isin(["Microglia", "Vascular"]) & (out["class"] == "non_astrocyte")
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    seed = RES / "W34_synapse_resolved_regulatory_reanalysis" / "inputs" / "rna_seed_lists"
    module = set()
    for d in ("up", "down"):
        module |= set(pd.read_csv(seed / f"GSE330130_MTC_RNA__Astrocyte.FDR05_logFC025_{d}.tsv", sep="\t")["common_name"])
    excl = EXCLUDE | module
    pin_ann = pd.read_csv(RES / "W51_Pineda_BA4_discovery_matched_limma" / "w51_pineda_gene_annotation.tsv", sep="\t")
    pin_map = dict(zip(pin_ann["ENSEMBL"], pin_ann["Gene"]))
    li_ann = pd.read_csv(RES / "W54_Li2023_motor_cortex_validation" / "w54_li2023_gene_annotation.tsv", sep="\t")
    li_map = dict(zip(li_ann.iloc[:, 0], li_ann.iloc[:, 1]))
    raw = {
        "S1_Masrori_SC_sALS": masrori("STable28"),
        "S2_Masrori_SC_C9": masrori("STable27"),
        "S3_Masrori_MC_sALS": masrori("STable25"),
        "S4_Pineda_BA4": limma_table(RES / "W51_Pineda_BA4_discovery_matched_limma" / "w51_campaign2019_primary_no_PMI_genome_wide.tsv.gz", pin_map),
        "S5_Li_BA4_C9": limma_table(RES / "W54_Li2023_motor_cortex_validation" / "w54_primary_C9ALS_rule_genome_wide.tsv.gz", li_map),
    }
    cls = lineage_classes()
    rows = []
    for name, genes in raw.items():
        genes = [g for g in dict.fromkeys(genes) if g not in excl][:TOP_N]
        for rank, g in enumerate(genes, 1):
            c = cls.loc[g] if g in cls.index else None
            rows.append({"set": name, "rank": rank, "gene": g,
                         "class": c["class"] if c is not None else "not_in_lineage_data",
                         "top_lineage": c["top_lineage"] if c is not None else None,
                         "top_share": c["top_share"] if c is not None else None,
                         "myeloid_vascular": bool(c["myeloid_vascular"]) if c is not None else False})
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "w87_gene_sets.tsv", sep="\t", index=False)
    summary = tab.groupby(["set", "class"]).size().unstack(fill_value=0)
    summary["frac_astrocyte_of_assigned"] = summary.get("astrocyte", 0) / (summary.get("astrocyte", 0) + summary.get("non_astrocyte", 0))
    summary.to_csv(OUT / "w87_class_summary.tsv", sep="\t")
    logger.info("lineage classes per set:\n%s", summary.round(2).to_string())


if __name__ == "__main__":
    main()
