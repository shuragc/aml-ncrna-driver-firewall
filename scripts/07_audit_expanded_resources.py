import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")

print("=== 1. Expanded Driver Counts in Our 4 Prepared Bulk Cohorts ===")
# BeatAML2
bm = pd.read_parquet(PROC / "beataml2_meta.parquet")
fus_bm = bm["consensusAMLFusions"].fillna("").astype(str)
dx_bm = bm["specificDxAtAcquisition"].fillna("").astype(str)
bm_kmt2a = fus_bm.str.contains("KMT2A|MLL", case=False) | dx_bm.str.contains("KMT2A|MLL|11q23", case=False)
print(f"BeatAML2 (n={len(bm)}): FLT3_ITD={bm['FLT3_ITD_mut'].sum()}, DNMT3A={bm['DNMT3A_wes_mut'].sum()}, IDH1={bm['IDH1_wes_mut'].sum()}, IDH2={bm['IDH2_wes_mut'].sum()}, KMT2A_r={bm_kmt2a.sum()}")

# GSE146173
gse = pd.read_parquet(PROC / "gse146173_meta.parquet")
def yes_cnt(s): return (s.fillna("").astype(str).str.upper() == "YES").sum()
gse_kmt2a = gse["char_cytogenetics"].fillna("").astype(str).str.contains(r"11q23|t\(9;11\)|t\(v;11\)|MLL|KMT2A", case=False, regex=True).sum()
print(f"GSE146173 (n={len(gse)}): FLT3_ITD={yes_cnt(gse['char_flt3-itd'])}, DNMT3A={yes_cnt(gse['char_dnmt3a'])}, IDH1={yes_cnt(gse['char_idh1'])}, IDH2={yes_cnt(gse['char_idh2'])}, KMT2A_r={gse_kmt2a}")

# TCGA-LAML (check TCGA_S1 for IDH1, IDH2, MLL)
s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
tcga = pd.read_parquet(PROC / "tcga_laml_meta.parquet")
s1["patient_id"] = "TCGA-AB-" + s1["TCGA Patient ID"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
s1_sub = s1[s1["patient_id"].isin(set(tcga["patient_id"]))]
def tcga_pos(col):
    if col not in s1_sub.columns: return 0
    v = s1_sub[col].fillna("").astype(str).str.strip()
    return int(((v != "") & (~v.isin(["None", "none", "WT", "NA", "nan", "-"]))).sum())
print(f"TCGA_LAML (n={len(tcga)}): FLT3={tcga['FLT3_mut'].sum()}, DNMT3A={tcga['DNMT3A_mut'].sum()}, IDH1={tcga_pos('IDH1')}, IDH2={tcga_pos('IDH2')}, MLL_partner={tcga_pos('MLL-partner')}, MLLT10={tcga_pos('MLLT10-partner')}")

# StJude
sj = pd.read_parquet(PROC / "stjude_meta.parquet")
print(f"StJude (n={len(sj)}): FLT3={sj['FLT3_st7_mut'].sum()}, KMT2Ar={(sj['MOLECULAR_CATEGORY']=='KMT2Ar').sum()}, NUP98r={(sj['MOLECULAR_CATEGORY']=='NUP98r').sum()}")

print("\n=== 2. Expanded Driver Counts in Zeng_2025 scRNA-seq (9 Local RDS Studies) ===")
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations")
loc9 = {"Kuusanmaki_2023", "RodriguezMeira_2023", "Wang_2024", "Mumme_2023_AML", "This_Study", "BeneytoCalabuig_2023", "Ennis_2023", "Naldini_2023", "Lasry_2022"}
s7_9 = s7[s7["Study"].isin(loc9)]
for col in ["FLT3_ITD", "DNMT3A", "IDH1", "IDH2", "NPM1", "TP53"]:
    print(f"  scRNA {col} MUT: {(s7_9[col]=='MUT').sum()}")
print("  scRNA Key_Fusions:", s7_9["Key_Fusions"].value_counts().to_dict())

print("\n=== 3. BeatAML2 Drug Sensitivity Files ===")
drug_path = BASE / "BeatAML2" / "非测序数据" / "EZH2项目归档_20261030" / "data" / "BeatAML2" / "beataml_probit_curve_fits_v4_dbgap.txt"
df_drug = pd.read_csv(drug_path, sep="\t", nrows=5)
print("BeatAML2 probit drug cols:", list(df_drug.columns))
print(df_drug.head(3).to_string())
df_fam = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "EZH2项目归档_20261030" / "data" / "BeatAML2" / "beataml_drug_families.xlsx")
print("BeatAML2 drug families shape:", df_fam.shape, "cols:", list(df_fam.columns))

print("\n=== 4. Finland_VENHMA (Venetoclax+HMA Clinical Cohort) ===")
fv_dir = BASE / "Finland_VENHMA"
for f in sorted(fv_dir.rglob("*")):
    if f.is_file():
        print(f"  {f.relative_to(fv_dir)} ({f.stat().st_size/1024/1024:.2f} MB)")
fv_clin = fv_dir / "非测序数据" / "File1_Cohort_annotation_113pts.xlsx"
if not fv_clin.exists():
    cands = list(fv_dir.rglob("*File1*.xlsx"))
    if cands: fv_clin = cands[0]
if fv_clin.exists():
    xl = pd.ExcelFile(fv_clin)
    print("  VENHMA File1 sheets:", xl.sheet_names)
    d1 = pd.read_excel(xl, sheet_name=0)
    print("  VENHMA File1 shape:", d1.shape, "cols[:20]:", list(d1.columns[:20]))

print("\n=== 5. Adult CBF-AML Microarray Survival Cohorts (GSE6891, GSE37642, GSE10358, FIMM_AML) ===")
for gse_id in ["GSE6891", "GSE37642", "GSE10358", "FIMM_AML_Malani2022"]:
    gdir = BASE / gse_id
    print(f"\n  --- {gse_id} ---")
    for f in sorted(gdir.rglob("*")):
        if f.is_file() and f.stat().st_size > 10000:
            print(f"    {f.relative_to(gdir)} ({f.stat().st_size/1024/1024:.2f} MB)")
