import os
import numpy as np
import pandas as pd

WH = r"D:\onedrive\03-仓储\09_大件"
BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")

# Reload existing Table 14, drop unmapped GSE197377 UCSC integer rows and old S5 rows, append clean 3-block GSE196477 S5 rows
df = pd.read_csv(os.path.join(TAB, "14_causal_perturbation_benchmark.csv"))
df = df[~df["study"].isin(["GSE197377", "GSE196477"])].copy()

TARGETS = [
    "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FLT3", "DNMT3A", "IDH1", "IDH2",
    "HOXA9", "HOXA10", "HOXA7", "HOXA11", "HOXA13", "HOXA5", "MEIS1", "MYC", "BCL2", "MCL1",
    "CDKN1A", "CD14", "LYZ", "MPO", "CDK6", "PBX3",
    "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "SNHG5", "SNHG1", "DANCR",
    "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "PROSER2-AS1", "CASC15",
    "HOTTIP", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "HOTAIRM1", "MEIS1-AS3",
    "FGD5-AS1", "CKMT2-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "NNT-AS1", "LINC-PINT", "MEG3"
]
TSET = set(TARGETS)

s5_path = os.path.join(WH, "GSE196477", "测序数据",
                       "GSE196477_RNAseq-diffexp_OCIAML3-NPM1c-FKBP12_dTag13_OCIAML3_Selinexor_6h_Supp_S5.xlsx")
s5_raw = pd.read_excel(s5_path, header=None)
blocks = [
    ("OCIAML3_NPM1c_dTAG_3h", 0, 1, 2),
    ("OCIAML3_NPM1c_dTAG_24h", 4, 5, 6),
    ("OCIAML3_Selinexor_6h", 8, 9, 10),
]
s5_rows = []
for lbl, gc, lc, qc in blocks:
    bdf = s5_raw.iloc[4:, [gc, lc, qc]].dropna(subset=[gc]).copy()
    bdf.columns = ["gene", "log2FC", "padj"]
    bdf["gene"] = bdf["gene"].astype(str).str.strip()
    bdf["log2FC"] = pd.to_numeric(bdf["log2FC"], errors="coerce")
    bdf["padj"] = pd.to_numeric(bdf["padj"], errors="coerce")
    hit = bdf[bdf["gene"].isin(TSET)].drop_duplicates("gene")
    present = set(hit["gene"])
    for _, r in hit.iterrows():
        s5_rows.append({
            "study": "GSE196477", "direction": "Reverse_Driver_to_ncRNA",
            "model_system": "OCI-AML3 (NPM1c)", "perturbation": "NPM1c_dTAG_Uckelmann2023",
            "contrast": lbl, "gene": r["gene"], "log2FC": r["log2FC"],
            "pvalue": np.nan, "padj": r["padj"], "ctrl_expr": np.nan, "pert_expr": np.nan,
            "expr_unit": "DESeq2_TableS5", "note": "DEG_significant"
        })
    # Explicitly record key null genes (not in DEG sheet => NS) for transparent plotting!
    for key_g in ["NPM1", "NEAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "MYC", "BCL2", "CD14", "LYZ", "HOXA9", "HOXA10-AS", "HOTTIP", "MEIS1"]:
        if key_g not in present:
            s5_rows.append({
                "study": "GSE196477", "direction": "Reverse_Driver_to_ncRNA",
                "model_system": "OCI-AML3 (NPM1c)", "perturbation": "NPM1c_dTAG_Uckelmann2023",
                "contrast": lbl, "gene": key_g, "log2FC": 0.0,
                "pvalue": np.nan, "padj": 1.0, "ctrl_expr": np.nan, "pert_expr": np.nan,
                "expr_unit": "DESeq2_TableS5", "note": "Not_in_DEG_list_NS"
            })

final_df = pd.concat([df, pd.DataFrame(s5_rows)], ignore_index=True)
final_df.to_csv(os.path.join(TAB, "14_causal_perturbation_benchmark.csv"), index=False)
print(f"Finalized 14_causal_perturbation_benchmark.csv: {final_df.shape}")
print(final_df.groupby(["study", "direction", "contrast"]).size().to_string())
