"""W51 lookup (descriptive): the 29 frozen module genes in the Pineda et al. 2024 author astrocyte DE tables
(Synapse Supplemental Materials S06; GFAP-neg and GFAP-pos astrocytes; BA4/BA9 x sALS/C9ALS).
Reconstructs w51_pineda_S06_author_DE_lookup.tsv. The script was missing from the release and was recovered
during the A1 reproduction audit.
"""

import pandas as pd

from p01_paths import project_root, source_data_root

OUT = project_root() / "results" / "W51_Pineda_BA4_discovery_matched_limma"
S06 = source_data_root() / "Other_Datasets/Pineda_snRNAseq/synapse_download/Supplemental Materials/S06 - DEGs cell type-specific"
SEED = project_root() / "results" / "W34_synapse_resolved_regulatory_reanalysis" / "inputs" / "rna_seed_lists"
TABLES = {"BA4_SALS": "6_1", "BA4_C9ALS": "6_2", "BA9_SALS": "6_5", "BA9_C9ALS": "6_6"}
SUBTYPES = ("Glia.Astro.GFAP-neg", "Glia.Astro.GFAP-pos")


def main() -> None:
    modules = pd.concat([
        pd.read_csv(SEED / f"GSE330130_MTC_RNA__Astrocyte.FDR05_logFC025_{d}.tsv", sep="\t")[["gene_id", "common_name", "logFC"]].assign(module=d)
        for d in ("up", "down")])
    rows = []
    for comparison, prefix in TABLES.items():
        path = S06 / f"{prefix}_deg_res_{comparison}.xlsx"
        for subtype in SUBTYPES:
            de = pd.read_excel(path, sheet_name=subtype)[["ENSEMBL", "logFC", "pvalue", "padj"]]
            m = modules.merge(de, left_on="gene_id", right_on="ENSEMBL", how="left")
            rows.append(m.assign(comparison=comparison, subtype=subtype))
    out = pd.concat(rows, ignore_index=True)
    out = out[["gene_id", "common_name", "logFC_x", "module", "ENSEMBL", "logFC_y", "pvalue", "padj", "comparison", "subtype"]] \
        if "logFC_x" in out.columns else out
    out.to_csv(OUT / "w51_pineda_S06_author_DE_lookup.tsv", sep="\t", index=False)
    print(out.groupby(["comparison", "subtype"])["padj"].apply(lambda s: s.notna().sum()).to_string())


if __name__ == "__main__":
    main()
