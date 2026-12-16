import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. TCGA_S1 exact NPM1/TP53/CBF counts ===")
tcga_s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
def is_pos(series):
    s = series.fillna("").astype(str).str.strip()
    return (s != "") & (~s.isin(["None", "none", "WT", "NA", "nan", "-"]))

for col in ["NPM1", "TP53", "MYH11-CBFB", "RUNX1-RUNX1T1", "FLT3", "DNMT3A", "KIT"]:
    if col in tcga_s1.columns:
        print(f"  TCGA_S1 {col}: {is_pos(tcga_s1[col]).sum()} positive (examples: {tcga_s1.loc[is_pos(tcga_s1[col]), col].head(3).tolist()})")

print("\n=== 2. StJude MOESM4 Supplementary Table 1 header ===")
st1 = pd.read_excel(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx", sheet_name="Supplementary Table 1", skiprows=1)
print("StJude ST1 shape:", st1.shape)
print("StJude ST1 cols:", list(st1.columns))

print("\n=== 3. TARGET-AML check (CBF + OS + genes) ===")
t_pat = pd.read_csv(BASE / "TARGET-AML" / "非测序数据" / "cbioportal_aml_target_2018_pub_clinical_patient.tsv", sep="\t", comment="#")
t_smp = pd.read_csv(BASE / "TARGET-AML" / "非测序数据" / "cbioportal_aml_target_2018_pub_clinical_sample.tsv", sep="\t", comment="#")
print("TARGET pat cols:", list(t_pat.columns))
print("TARGET smp cols:", list(t_smp.columns))
t_genes = pd.read_csv(BASE / "TARGET-AML" / "测序数据" / "aml_target_2018_pub_data_mrna_seq_rpkm.txt", sep="\t", usecols=[0, 1])
print("TARGET genes:", len(t_genes), "cols:", list(t_genes.columns))
if "PRIMARY_CYTOGENETIC_CODE" in t_pat.columns:
    print("TARGET PRIMARY_CYTOGENETIC_CODE:", t_pat["PRIMARY_CYTOGENETIC_CODE"].value_counts().head(10).to_dict())

print("\n=== 4. Zeng_2025 Sheet S7 exact Fusion & Mutation counts across LOCAL RDS studies ===")
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations")
local_studies = {
    "Abbas_2021", "Bailur_2020", "BeneytoCalabuig_2023", "Ennis_2023",
    "Kuusanmaki_2023", "Lasry_2022", "Mumme_2023_AML", "Mumme_2023_MPAL",
    "Naldini_2023", "Petti_2019", "RodriguezMeira_2023", "vanGalen_2019",
    "Wang_2024", "This_Study"
}
s7_loc = s7[s7["Study"].isin(local_studies)].copy()
print(f"Total S7 rows={len(s7)}, in local RDS={len(s7_loc)}")
print("Local Key_Fusions:", s7_loc["Key_Fusions"].value_counts(dropna=False).to_dict())
print("Local Fusion (CBF/RUNX1):", s7_loc[s7_loc["Fusion"].astype(str).str.contains("CBFB|MYH11|RUNX1|inv\\(16\\)|t\\(8;21\\)", case=False, na=False)][["Study", "Sample_ID", "patientID", "Fusion", "Key_Fusions", "Translocation"]].to_string())
print("Local NPM1 MUT:", (s7_loc["NPM1"] == "MUT").sum(), s7_loc[s7_loc["NPM1"] == "MUT"]["Study"].value_counts().to_dict())
print("Local TP53 MUT:", (s7_loc["TP53"] == "MUT").sum(), s7_loc[s7_loc["TP53"] == "MUT"]["Study"].value_counts().to_dict())
