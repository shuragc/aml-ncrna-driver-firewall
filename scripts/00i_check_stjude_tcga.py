import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

# 1. Check StJude MOESM4 all sheets for OS/EFS/survival
xl4 = pd.ExcelFile(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx")
print("=== StJude MOESM4 sheet titles & survival scan ===")
for sn in xl4.sheet_names:
    d0 = pd.read_excel(xl4, sheet_name=sn, nrows=2)
    title = str(d0.columns[0])[:110]
    row1 = [str(x) for x in d0.iloc[0].tolist()] if len(d0) > 0 else []
    hits = [x for x in row1 if any(k in x.lower() for k in ["os", "efs", "surv", "event", "relap", "vital", "death", "tp53", "npm1", "kit", "flt3"])]
    print(f"  {sn}: {title}")
    if hits:
        print(f"     -> cols matching: {hits[:12]}")

# 2. Check TCGA_LAML/非测序数据/TCGA/TCGA_clin.tsv & TCGA_LAML/测序数据/miRNA_GA_gene.gz
for fn in ["TCGA_LAML/非测序数据/TCGA/TCGA_clin.tsv", "TCGA_LAML/非测序数据/TCGA/TCGA_clin.txt"]:
    p = BASE / fn
    if p.exists():
        df = pd.read_csv(p, sep="\t", nrows=3)
        print(f"\n{fn} shape_head={df.shape}, cols[:15]={list(df.columns[:15])}")

mir = pd.read_csv(BASE / "TCGA_LAML" / "测序数据" / "miRNA_GA_gene.gz", sep="\t", nrows=5)
print("\nTCGA miRNA_GA_gene cols[:8]:", list(mir.columns[:8]), "total cols:", mir.shape[1])
print(mir.iloc[:3, :5])

# Also check TCGA_LAML/非测序数据/gdc_manifest_20200725_012427.txt & 012504.txt
for fn in ["gdc_manifest_20200725_012427.txt", "gdc_manifest_20200725_012504.txt", "metadata.cart.2019-11-28.json"]:
    p = BASE / "TCGA_LAML" / "非测序数据" / fn
    if p.exists():
        print(f"\n{fn} size={p.stat().st_size}: {p.read_text(encoding='utf-8', errors='ignore')[:220]}")
