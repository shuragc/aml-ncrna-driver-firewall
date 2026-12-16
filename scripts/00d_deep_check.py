import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. Check RUNX1T1 in BeatAML2 raw counts ===")
b_cnt_genes = pd.read_csv(BASE / "BeatAML2" / "测序数据" / "beataml_waves1to4_counts_dbgap.txt", sep="\t", usecols=["stable_id", "display_label", "biotype"])
print("BeatAML2 raw counts genes:", len(b_cnt_genes))
for g in ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1"]:
    m = b_cnt_genes[b_cnt_genes["display_label"] == g]
    print(f"  {g}: {m.to_dict(orient='records')}")
# Also check by Ensembl ID ENSG00000079102 (RUNX1T1)
print("  ENSG00000079102:", b_cnt_genes[b_cnt_genes["stable_id"].str.startswith("ENSG00000079102")].to_dict(orient="records"))

print("\n=== 2. Check TCGA_LAML STAR file mapping & TCGA_S1 subtype counts ===")
tcga_s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
print("TCGA_S1 shape:", tcga_s1.shape)
print("  NPM1 mut:", tcga_s1["NPM1"].astype(str).str.strip().replace("nan", "").ne("").sum())
print("  TP53 mut:", tcga_s1["TP53"].astype(str).str.strip().replace("nan", "").ne("").sum())
print("  MYH11-CBFB:", tcga_s1["MYH11-CBFB"].astype(str).str.contains("CBFB", na=False).sum())
print("  RUNX1-RUNX1T1:", tcga_s1["RUNX1-RUNX1T1"].astype(str).str.contains("RUNX1", na=False).sum())
print("  RNAseq data?:", tcga_s1["RNAseq data?"].value_counts(dropna=False).to_dict())

ss = pd.read_csv(BASE / "TCGA_LAML" / "非测序数据" / "gdc_sample_sheet.2019-11-28.tsv", sep="\t")
print("gdc_sample_sheet shape:", ss.shape, "cols:", list(ss.columns))
print(ss.head(3).to_string())

# Also check TCGA/TCGA.rda and MANIFEST.txt
man = BASE / "TCGA_LAML" / "非测序数据" / "TCGA" / "MANIFEST.txt"
if man.exists():
    print("TCGA/MANIFEST.txt head:\n", man.read_text(encoding="utf-8", errors="ignore")[:400])

print("\n=== 3. Check StJude 2024 subtypes + survival (MOESM4) + ncRNAs ===")
sj_smp = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_sample.tsv", sep="\t", comment="#")
print("StJude MOLECULAR_CATEGORY full:", sj_smp["MOLECULAR_CATEGORY"].value_counts(dropna=False).to_dict())
mo4 = pd.read_excel(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx", sheet_name=0)
print("MOESM4 sheet0 shape:", mo4.shape, "cols[:25]:", list(mo4.columns[:25]))
# Check survival columns across sheets of MOESM4
xl4 = pd.ExcelFile(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx")
for sn in xl4.sheet_names:
    d = pd.read_excel(xl4, sheet_name=sn, nrows=3)
    surv_cols = [c for c in d.columns if any(k in str(c).lower() for k in ["os", "efs", "surv", "status", "time", "vital", "relap", "event", "npm1", "tp53", "cbf", "runx"])]
    if surv_cols:
        print(f"  MOESM4 '{sn}': {surv_cols[:15]}")

print("\n=== 4. Check Zeng_2025 Sheet S7 (proper header) across local RDS cohorts ===")
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations")
print("S7 cols:", list(s7.columns))
local_rds = [p.name for p in (BASE / "Zeng_2025_AML_21cohorts" / "测序数据").glob("*.rds")]
print("Local RDS files:", local_rds)
# Find Study column and driver/fusion/NPM1/TP53 columns
for col in s7.columns:
    if any(k in str(col).lower() for k in ["study", "sample", "patient", "time", "npm1", "tp53", "cbf", "runx", "fusion", "karyo", "driver", "mut"]):
        print(f"  S7 col: {col}")
for gcol in ["Study", "Driver_Mutations", "Fusion_Gene", "Primary_Fusion", "NPM1", "TP53", "CBFB_MYH11", "RUNX1_RUNX1T1"]:
    if gcol in s7.columns:
        print(f"  {gcol}: {s7[gcol].value_counts().head(10).to_dict()}")
# Cross-tab Study x key drivers
if "Study" in s7.columns:
    for col in s7.columns:
        if any(k in str(col).upper() for k in ["NPM1", "TP53", "CBFB", "RUNX1", "FUSION"]):
            sub = s7[s7[col].astype(str).str.contains("MUT|CBFB|RUNX1-RUNX1T1|RUNX1T1|MYH11|Positive", case=False, na=False)]
            if len(sub) > 0:
                print(f"  [{col}] matches={len(sub)} by Study:", sub["Study"].value_counts().to_dict())
