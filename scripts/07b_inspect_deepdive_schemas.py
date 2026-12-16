import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. Finland_VENHMA schema ===")
fv1 = pd.read_excel(BASE / "Finland_VENHMA" / "非测序数据" / "File1_Cohort_annotation_113pts.xlsx")
print("VENHMA File1 cols:", list(fv1.columns))
print("  NPM1:", fv1["NPM1"].value_counts(dropna=False).to_dict())
print("  Response_group:", fv1["Response_group"].value_counts(dropna=False).to_dict())
print("  Best_response_VEN/HMA:", fv1["Best_response_VEN/HMA"].value_counts(dropna=False).to_dict())
print("  RNA_seq:", fv1["RNA_seq"].value_counts(dropna=False).to_dict())
fv2 = pd.read_excel(BASE / "Finland_VENHMA" / "测序数据" / "File2_Log2CPM_filteredgenes_74pts.xlsx", nrows=5)
print("VENHMA File2 cols[:10]:", list(fv2.columns[:10]), "total cols:", fv2.shape[1])

print("\n=== 2. GSE6891 harmonized clinical ===")
g68 = pd.read_csv(BASE / "GSE6891" / "非测序数据" / "项目整理注释" / "GSE6891_clinical_join_all.csv")
print("GSE6891 clin shape:", g68.shape, "cols:", list(g68.columns))
for c in g68.columns:
    txt = g68[c].astype(str)
    n16 = txt.str.contains(r"inv\(?16|t\(16;16|CBFB", case=False, regex=True).sum()
    n821 = txt.str.contains(r"t\(8;21|RUNX1-RUNX1T1|AML1-ETO", case=False, regex=True).sum()
    if n16 >= 5 or n821 >= 5:
        print(f"  GSE6891 [{c}] inv16={n16}, t821={n821}")
    if any(k in c.lower() for k in ["os", "efs", "surv", "stat", "npm", "flt3", "cyto", "risk"]):
        print(f"  GSE6891 col {c}: {g68[c].value_counts(dropna=False).head(5).to_dict()}")

print("\n=== 3. GSE37642 GPL570 & GPL96 clinical ===")
g37 = pd.read_csv(BASE / "GSE37642" / "非测序数据" / "GSE37642_GEO_clinical_table.tsv", sep="\t")
print("GSE37642 platforms:", g37["Sample_platform_id"].value_counts().to_dict())
print("GSE37642 runx1-runx1t1 by platform:\n", pd.crosstab(g37["Sample_platform_id"], g37["char_runx1-runx1t1_fusion"].fillna("NA")))

print("\n=== 4. GSE10358 clinical ===")
g10 = pd.read_csv(BASE / "GSE10358" / "非测序数据" / "GSE10358_GEO_clinical_table.tsv", sep="\t")
print("GSE10358 cols:", list(g10.columns))
for c in g10.columns:
    if any(k in c.lower() for k in ["os", "efs", "vital", "cyto", "npm", "flt3"]):
        print(f"  GSE10358 {c}: {g10[c].value_counts(dropna=False).head(5).to_dict()}")

print("\n=== 5. FIMM_AML_Malani2022 clinical & drug ===")
f1 = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_1.1_Clinical_summary_186_Patients.xlsx")
print("FIMM File1 shape:", f1.shape, "cols[:20]:", list(f1.columns[:20]))
f0 = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_0_Common_sample_annotation_252S.xlsx")
print("FIMM File0 shape:", f0.shape, "cols:", list(f0.columns))
