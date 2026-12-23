"""Write Supplemental_Table_S1.xlsx, Supplemental_Table_S2.xlsx and Supplemental_Table_S3.xlsx into
reproducible_analysis/. Run after the notebook's last cell (which writes zdna_statistics_all_panels.xlsx):
    conda activate py_env && python make_supplemental_tables.py"""
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

OUT = Path("/work/10906/geomeg/vista/zdna/assembly_databases_new/reproducible_analysis")
N_ASSEMBLIES = 323959
LEGENDS = {
    "S1": "Pairwise comparisons of species-level predicted Z-DNA/Z-RNA density among superkingdoms (Fig. 2A). "
          "Two-sided Mann–Whitney U tests on species-level non-STR and raw densities, with P-values adjusted by the "
          "Holm–Bonferroni method across the six comparisons of each measure. P-values of 0 are smaller than the "
          "smallest number representable in double precision.",
    "S2": f"The {N_ASSEMBLIES:,} genome assemblies analyzed in this study: NCBI assembly accession, organism name, "
          "species taxonomy identifier and superkingdom.",
    "S3": "Statistics underlying every figure panel and Table 1, written by the analysis code (Supplementary Code). "
          "One sheet per panel, in figure order; the 'section' column names each table within a sheet.",
}


def write(df, name):
    with pd.ExcelWriter(OUT / f"Supplemental_Table_{name}.xlsx") as w:
        pd.DataFrame({f"Supplementary Table {name}": [LEGENDS[name]]}).to_excel(w, sheet_name="Legend", index=False)
        df.to_excel(w, sheet_name=f"Table {name}", index=False)
    print(f"Supplemental_Table_{name}.xlsx: {len(df):,} rows")


# S1: the Fig. 2A Mann–Whitney table, without the notebook's section labels.
s1 = pd.read_csv(OUT / "statistics/supplemental_table_s1.tsv", sep="\t", keep_default_na=False, na_values=[""])
s1 = s1[s1["section"].eq("stats_fig2a_supplementary_table1_mannwhitney_holm")]
write(s1.drop(columns="section").dropna(axis=1, how="all"), "S1")

# S2: the analyzed assemblies.
m = pd.read_csv(OUT / "metadata/all_metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
if "species_taxid" not in m:
    m = m.rename(columns={"ncbi_summary_species_taxid": "species_taxid"})
s2 = m[["assembly_accession", "organism_name", "species_taxid", "superkingdom"]] \
    .sort_values(["superkingdom", "assembly_accession"])
analyzed = pd.read_csv(OUT / "analysis/densities_observed.tsv", sep="\t", usecols=["assembly_accession"]).assembly_accession
assert len(s2) == s2.assembly_accession.nunique() == N_ASSEMBLIES and set(s2.assembly_accession) == set(analyzed)
write(s2, "S2")

# S3: the per-panel statistics workbook with a legend sheet in front.
wb = load_workbook(OUT / "zdna_statistics_all_panels.xlsx")
ws = wb.create_sheet("Legend", 0)
ws["A1"], ws["A2"] = "Supplementary Table S3", LEGENDS["S3"]
wb.save(OUT / "Supplemental_Table_S3.xlsx")
print(f"Supplemental_Table_S3.xlsx: {len(wb.sheetnames) - 1} panel sheets")
