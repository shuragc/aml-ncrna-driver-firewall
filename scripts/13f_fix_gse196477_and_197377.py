import os, gzip, glob
import numpy as np
import pandas as pd
from scipy import stats

WH = r"D:\onedrive\03-仓储\09_大件"
BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")

# Check GSE197377 DESeq2 count files + RSEM gene_ids for NPM1/NEAT1/HOXA9
d3 = os.path.join(WH, "GSE197377", "测序数据", "extracted")
print("=== Inspecting GSE197377 DESeq2 count files ===")
for fn in sorted(glob.glob(os.path.join(d3, "*count*.gz"))):
    with gzip.open(fn, "rt") as f:
        lines = [f.readline().strip() for _ in range(4)]
    print(f"  {os.path.basename(fn)}: {lines[:3]}")

# Check GSE197377 RSEM gene_id format (are they Entrez IDs or something else?)
rsem0 = pd.read_csv(os.path.join(d3, "GSM5915267_FKBP_DMSO1.genes.results.gz"), sep="\t")
print("\nGSE197377 RSEM top 10 expressed genes by TPM:")
print(rsem0.sort_values("TPM", ascending=False).head(10)[["gene_id", "transcript_id(s)", "expected_count", "TPM"]].to_string(index=False))

# Check HGNC Entrez IDs for NPM1 (4869), NEAT1 (283131), HOXA9 (3205), GAS5 (60674), MALAT1 (378938), MYC (4609), MEIS1 (4211)
for sym, eid in [("NPM1", "4869"), ("NEAT1", "283131"), ("MALAT1", "378938"), ("GAS5", "60674"),
                 ("HOXA9", "3205"), ("HOXA10", "3206"), ("HOXA10-AS", "100874265"), ("MEIS1", "4211"), ("MYC", "4609")]:
    m = rsem0[rsem0["gene_id"].astype(str) == eid]
    print(f"  Entrez {eid:10s} ({sym:10s}) in RSEM: {len(m)} rows, TPM={m['TPM'].values if len(m) else 'NONE'}")

# Also inspect GSE196477 Table S5 ALL 3 independent blocks properly!
print("\n=== Parsing GSE196477 Table S5 (3 independent gene columns: 0, 4, 8) ===")
s5_path = os.path.join(WH, "GSE196477", "测序数据",
                       "GSE196477_RNAseq-diffexp_OCIAML3-NPM1c-FKBP12_dTag13_OCIAML3_Selinexor_6h_Supp_S5.xlsx")
s5_raw = pd.read_excel(s5_path, header=None)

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
    print(f"\n  [{lbl}] total DEGs in sheet = {len(bdf)}")
    hit = bdf[bdf["gene"].isin(TSET)].drop_duplicates("gene")
    for _, r in hit.sort_values("log2FC").iterrows():
        print(f"    {r['gene']:13s}: log2FC={r['log2FC']:+6.3f}, padj={r['padj']:.3g}")
        s5_rows.append({
            "study": "GSE196477", "direction": "Reverse_Driver_to_ncRNA",
            "model_system": "OCI-AML3 (NPM1c)", "perturbation": "NPM1c_dTAG_Uckelmann2023",
            "contrast": lbl, "gene": r["gene"], "log2FC": r["log2FC"],
            "pvalue": np.nan, "padj": r["padj"], "ctrl_expr": np.nan, "pert_expr": np.nan,
            "expr_unit": "DESeq2_TableS5", "note": f"in_DEG_sheet_n={len(bdf)}"
        })

# Also extract GSE197377 using UCSC transcript_id -> RefSeq/Symbol OR check GSE197377 DESeq2 count files!
# Let's check GSE197377 Entrez IDs actually present (RSEM uses UCSC gene cluster IDs 1..31848? Let's verify!)
print("\nChecking UCSC transcript IDs in GSE197377 RSEM vs local UCSC_RefSeq_hg19/hg38:")
for dname in ["UCSC_RefSeq_hg19", "UCSC_RefSeq_hg38", "UCSC_hg38"]:
    p = os.path.join(WH, dname)
    if os.path.exists(p):
        print(" ", dname, os.listdir(p)[:5])
