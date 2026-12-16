import os
import pandas as pd

print("=== 1. Clinseq_AML ===")
c_dir = r"C:\omics_data_repos\Clinseq_AML"
for rel in [r"测序数据\expression_published.tsv", r"测序数据\variants_published.tsv", r"非测序数据\clinical_os.tsv", r"非测序数据\Clinseq_AML.csv"]:
    fp = os.path.join(c_dir, rel)
    if os.path.exists(fp):
        sep = "\t" if fp.endswith(".tsv") else ","
        df = pd.read_csv(fp, sep=sep, nrows=5)
        full = pd.read_csv(fp, sep=sep, low_memory=False)
        print(f"  {rel}: shape={full.shape}, cols[:12]={list(df.columns)[:12]}")
        if "expression" in rel:
            gcol = full.columns[0]
            genes = set(full[gcol].astype(str))
            hits = [g for g in ["NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "HOXA10-AS", "HOXA9", "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FTX", "LINC00649", "BCL2", "MCL1"] if g in genes]
            print(f"    Key genes found ({len(hits)}): {hits}")

print("\n=== 2. AML_StateSpace_2025 ===")
s_dir = r"C:\omics_data_repos\AML_StateSpace_2025"
for rel in [
    r"非测序数据\细胞注释与核查\StateSpace_NPM1_clinical.csv",
    r"非测序数据\原文及配套资料\repository\R\data\NPM1_survival_data_Clinseq.csv",
    r"非测序数据\原文及配套资料\repository\R\data\NPM1_survival_data_Lund.csv",
    r"非测序数据\原文及配套资料\repository\R\data\sample_data.csv",
]:
    fp = os.path.join(s_dir, rel)
    if os.path.exists(fp):
        df = pd.read_csv(fp, low_memory=False)
        print(f"  {os.path.basename(fp)}: shape={df.shape}, cols[:12]={list(df.columns)[:12]}")
        print("    head(2):", df.head(2).to_dict("records"))

# Also check if KI_geneExpression.rds has full lncRNAs (via R later) and check AML_AFG16_CCR2022 sheets
print("\n=== 3. AML_AFG16_CCR2022 ===")
afg = r"C:\omics_data_repos\AML_AFG16_CCR2022\非测序数据\ccr-22-1618_supplementary_tables_s1-_s16_suppts16.xlsx"
if not os.path.exists(afg):
    for dp, _, fns in os.walk(r"C:\omics_data_repos\AML_AFG16_CCR2022"):
        for fn in fns:
            if fn.endswith(".xlsx"):
                afg = os.path.join(dp, fn)
if os.path.exists(afg):
    xl = pd.ExcelFile(afg)
    print("  Sheets:", xl.sheet_names)
