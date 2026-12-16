import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. BeatAML2 schema & subtype counts ===")
b_exp_path = BASE / "BeatAML2" / "测序数据" / "BeatAML_normalized_expression.txt"
b_head = pd.read_csv(b_exp_path, sep="\t", nrows=5)
print("BeatAML2 expr cols[:10]:", list(b_head.columns[:10]), "total cols:", b_head.shape[1])
print(b_head.iloc[:3, :6])

b_clin = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "BeatAML_clinical.xlsx")
print("BeatAML2 clinical shape:", b_clin.shape)
print("BeatAML2 clinical cols:", list(b_clin.columns))
for col in ["NPM1", "TP53", "consensus_sex", "specificDxAtAcquisition", "ELN2017", "vitalStatus", "overallSurvival", "isDenovo", "isRelapse", "specimenGroups", "cumulativeChemo"]:
    if col in b_clin.columns:
        vc = b_clin[col].value_counts(dropna=False).head(6).to_dict()
        print(f"  {col}: {vc}")
# Check fusion / karyotype columns
for col in b_clin.columns:
    if any(k in col.lower() for k in ["fusion", "karyo", "cbf", "runx", "myh11", "npm", "tp53", "blast", "surv", "vital"]):
        print(f"  [match col] {col}: {b_clin[col].dropna().astype(str).head(4).tolist()}")

print("\n=== 2. BeatAML2 van Galen cell types ===")
vg = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "beataml2_manuscript_vg_cts.xlsx")
print("vg_cts shape:", vg.shape, "cols:", list(vg.columns[:15]))

print("\n=== 3. TCGA-LAML local STAR files & clinical ===")
star_dir = BASE / "TCGA_LAML" / "测序数据" / "TCGA" / "GDCdata" / "TCGA-LAML" / "Transcriptome_Profiling" / "Gene_Expression_Quantification"
star_files = list(star_dir.rglob("*.tsv"))
print("TCGA STAR tsv count:", len(star_files))
if star_files:
    df_s = pd.read_csv(star_files[0], sep="\t", comment="#", nrows=10)
    print("STAR sample cols:", list(df_s.columns))
    print(df_s.head(6))

tcga_s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx", sheet_name=None)
print("TCGA_S1 sheets:", list(tcga_s1.keys()))
for sname, sdf in list(tcga_s1.items())[:3]:
    print(f"  Sheet '{sname}': {sdf.shape}, cols[:12]={list(sdf.columns[:12])}")

tcga_pat = pd.read_csv(BASE / "TCGA-LAML" / "非测序数据" / "cbioportal_laml_tcga_pan_can_atlas_2018_clinical_patient.tsv", sep="\t", comment="#")
tcga_smp = pd.read_csv(BASE / "TCGA-LAML" / "非测序数据" / "cbioportal_laml_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t", comment="#")
print("TCGA cBio patient:", tcga_pat.shape, list(tcga_pat.columns))
print("TCGA cBio sample:", tcga_smp.shape, list(tcga_smp.columns))

fus = pd.read_csv(BASE / "TCGA_LAML" / "测序数据" / "FUSION_GENES.txt", sep="\t")
print("TCGA FUSION_GENES:", fus.shape, list(fus.columns))
print(fus.head(5))

print("\n=== 4. StJude Pediatric AML 2024 ===")
sj_head = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "测序数据" / "aml_stjude_2024_data_mrna_seq_cpm.txt", sep="\t", nrows=5)
print("StJude expr cols[:8]:", list(sj_head.columns[:8]), "total cols:", sj_head.shape[1])
sj_pat = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_patient.tsv", sep="\t", comment="#")
sj_smp = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_sample.tsv", sep="\t", comment="#")
print("StJude patient:", sj_pat.shape, list(sj_pat.columns))
print("StJude sample:", sj_smp.shape, list(sj_smp.columns))
for col in sj_smp.columns:
    if any(k in col.lower() for k in ["sub", "group", "fus", "mut", "npm", "tp53", "cbf", "runx"]):
        print(f"  StJude smp {col}: {sj_smp[col].value_counts().head(10).to_dict()}")

print("\n=== 5. Zeng_2025_AML_21cohorts metadata table ===")
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
xl = pd.ExcelFile(zeng_xl)
print("Zeng_2025 supp sheets:", xl.sheet_names)
for sn in xl.sheet_names[:4]:
    d = pd.read_excel(zeng_xl, sheet_name=sn, nrows=5)
    print(f"  {sn}: cols={list(d.columns[:12])}")
