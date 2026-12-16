import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. BeatAML2 subtype counts (overlapping RNA-seq) ===")
b_exp_cols = pd.read_csv(BASE / "BeatAML2" / "测序数据" / "BeatAML_normalized_expression.txt", sep="\t", nrows=1).columns.tolist()
b_rna_samples = set(b_exp_cols[4:])
b_biotypes = pd.read_csv(BASE / "BeatAML2" / "测序数据" / "BeatAML_normalized_expression.txt", sep="\t", usecols=["stable_id", "display_label", "biotype"])
print(f"BeatAML2 total genes={len(b_biotypes)}, RNA samples={len(b_rna_samples)}")
print("BeatAML2 top biotypes:", b_biotypes["biotype"].value_counts().head(12).to_dict())

b_clin = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "BeatAML_clinical.xlsx")
b_clin_rna = b_clin[b_clin["dbgap_rnaseq_sample"].isin(b_rna_samples)].copy()
print(f"BeatAML2 clinical rows matching RNA-seq: {len(b_clin_rna)} (unique subjects: {b_clin_rna['dbgap_subject_id'].nunique()})")
print("BeatAML2 consensusAMLFusions (RNA-matched):", b_clin_rna["consensusAMLFusions"].value_counts().head(12).to_dict())
print("BeatAML2 NPM1 positive (RNA-matched):", (b_clin_rna["NPM1"] == "positive").sum())
print("BeatAML2 TP53 non-null (RNA-matched):", b_clin_rna["TP53"].notna().sum())
# Check if AML only (exclude non-AML) & de novo vs all
b_aml = b_clin_rna[b_clin_rna["ELN2017"] != "NonAML"].copy()
b_aml_uniq = b_aml.sort_values(["isDenovo", "dbgap_rnaseq_sample"], ascending=[False, True]).drop_duplicates("dbgap_subject_id")
print(f"BeatAML2 unique AML patients with RNA-seq: {len(b_aml_uniq)}")
print("  NPM1-mut:", (b_aml_uniq["NPM1"] == "positive").sum())
print("  TP53-mut:", b_aml_uniq["TP53"].notna().sum())
print("  CBFB-MYH11:", b_aml_uniq["consensusAMLFusions"].astype(str).str.contains("CBFB-MYH11", case=False, na=False).sum())
print("  RUNX1-RUNX1T1:", b_aml_uniq["consensusAMLFusions"].astype(str).str.contains("RUNX1-RUNX1T1", case=False, na=False).sum())
print("  Check key genes in BeatAML2:", {g: (b_biotypes["display_label"] == g).sum() for g in ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "LINC00649", "HOTAIRM1", "HOTTIP", "MEG3", "NEAT1", "MALAT1"]})

print("\n=== 2. TCGA-LAML subtype counts ===")
tcga_s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
print("TCGA_S1 cols[0:40]:", list(tcga_s1.columns[:40]))
# Inspect columns mentioning NPM1, TP53, fusion, karyotype, cytogenetics
for c in tcga_s1.columns[:80]:
    if any(k in str(c).lower() for k in ["npm1", "tp53", "fus", "cyto", "risk", "mll", "cbf", "runx", "myh11", "rnaseq", "os", "surv", "expir", "blast", "wbc"]):
        print(f"  TCGA_S1 col: {c} -> {tcga_s1[c].dropna().head(4).tolist()}")

# Check how TCGA STAR filenames map to TCGA patient barcodes
gdc_dir = BASE / "TCGA_LAML" / "测序数据" / "TCGA" / "GDCdata" / "TCGA-LAML" / "Transcriptome_Profiling" / "Gene_Expression_Quantification"
star_files = list(gdc_dir.rglob("*.tsv"))
# Check if there is a manifest or sample sheet in TCGA_LAML
for p in (BASE / "TCGA_LAML").rglob("*"):
    if p.is_file() and any(k in p.name.lower() for k in ["manifest", "sample", "sheet", "meta", "gdc", "rda", "rdata", "clin"]):
        print("  TCGA_LAML aux:", p.relative_to(BASE / "TCGA_LAML"))

print("\n=== 3. StJude Pediatric AML 2024 subtype & ncRNA counts ===")
sj_genes = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "测序数据" / "aml_stjude_2024_data_mrna_seq_cpm.txt", sep="\t", usecols=["Hugo_Symbol"])
print(f"StJude total genes={len(sj_genes)}")
print("  Check key genes in StJude:", {g: (sj_genes["Hugo_Symbol"] == g).sum() for g in ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "LINC00649", "HOTAIRM1", "HOTTIP", "MEG3", "NEAT1", "MALAT1"]})
sj_smp = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_sample.tsv", sep="\t", comment="#")
print("StJude MOLECULAR_CATEGORY:", sj_smp["MOLECULAR_CATEGORY"].value_counts().head(15).to_dict())
print("StJude WHO5_CATEGORY:", sj_smp["WHO5_CATEGORY"].value_counts().head(15).to_dict())
sj_xl = pd.ExcelFile(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx")
print("StJude MOESM4 sheets:", sj_xl.sheet_names)
for sn in sj_xl.sheet_names[:3]:
    d = pd.read_excel(sj_xl, sheet_name=sn, nrows=3)
    print(f"  {sn}: cols[:15]={list(d.columns[:15])}")

print("\n=== 4. Zeng_2025 scAML Patient Annotations (Sheet S7) ===")
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations", skiprows=1)
print("S7 shape:", s7.shape, "cols:", list(s7.columns))
print(s7.head(3).to_string())
for col in s7.columns:
    if any(k in str(col).lower() for k in ["study", "cohort", "genet", "sub", "npm1", "tp53", "cbf", "runx", "fus", "mut", "driver"]):
        print(f"  S7 {col}: {s7[col].value_counts().head(12).to_dict()}")
