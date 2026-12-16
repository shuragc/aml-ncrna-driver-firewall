from pathlib import Path
import pandas as pd

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")

# 1. Export Zeng_2025 Sheet S7 cleanly for R
zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations")
s7["NPM1_mut"] = (s7["NPM1"].astype(str) == "MUT").astype(int)
s7["TP53_mut"] = (s7["TP53"].astype(str) == "MUT").astype(int)
s7["CBFB_MYH11"] = (s7["Key_Fusions"].astype(str) == "CBFB-MYH11").astype(int)
s7["RUNX1_RUNX1T1"] = (s7["Key_Fusions"].astype(str) == "RUNX1-RUNX1T1").astype(int)
keep_s7 = ["custombatch", "Study", "Sample_ID", "patientID", "Timepoint", "AgeGroup", "Differentiation_Pattern", "Hierarchy_Class", "Fusion", "Key_Fusions", "Key_Mutations", "del17_17p", "NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1"]
s7[keep_s7].to_csv(PROC / "zeng_sc_patient_annotations.csv", index=False)
print("Exported zeng_sc_patient_annotations.csv:", s7.shape)

# 2. Export target-gene + signaling + meta CSVs for survival cohorts (BeatAML2, GSE146173, TCGA_LAML)
target_genes = Path("data/processed/sc_target_genes.txt").read_text(encoding="utf-8").splitlines()
for cname, ef, mf, sf, idcol in [
    ("BeatAML2", "beataml2_expr_log2cpm.parquet", "beataml2_meta.parquet", "beataml2_signaling.parquet", "dbgap_rnaseq_sample"),
    ("GSE146173", "gse146173_expr_log2cpm.parquet", "gse146173_meta.parquet", "gse146173_signaling.parquet", "sample_id"),
    ("TCGA_LAML", "tcga_laml_expr_log2tpm.parquet", "tcga_laml_meta.parquet", "tcga_laml_signaling.parquet", "patient_id"),
]:
    expr = pd.read_parquet(PROC / ef)
    meta = pd.read_parquet(PROC / mf).drop_duplicates(idcol).set_index(idcol)
    sig = pd.read_parquet(PROC / sf)
    common = [s for s in meta.index if s in expr.columns]
    meta = meta.loc[common]
    sig = sig.loc[common]
    present = [g for g in target_genes if g in expr.index]
    expr_t = expr.loc[present, common].T
    # Prefix expression cols slightly or keep exact names & save separate csvs
    meta.reset_index().rename(columns={idcol: "sample_id"}).to_csv(PROC / f"{cname.lower()}_meta.csv", index=False)
    sig.reset_index().rename(columns={"index": "sample_id"}).to_csv(PROC / f"{cname.lower()}_sig.csv", index=False)
    expr_t.reset_index().rename(columns={"index": "sample_id"}).to_csv(PROC / f"{cname.lower()}_targets_expr.csv", index=False)
    print(f"Exported {cname} CSVs: n={len(common)}, target_genes={len(present)}")
