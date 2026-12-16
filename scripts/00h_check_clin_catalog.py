import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== Check StJude MOESM5 ===")
xl5 = pd.ExcelFile(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM5_ESM.xlsx")
print("MOESM5 sheets:", xl5.sheet_names)
for sn in xl5.sheet_names[:4]:
    d = pd.read_excel(xl5, sheet_name=sn, nrows=3)
    print(f"  {sn}: {list(d.columns[:10])}")

print("\n=== Check AML_公开临床资料实际可下载性核验表 ===")
clin_cat = pd.read_csv(BASE / "AML_公开临床资料实际可下载性核验表_20261124.csv")
print(clin_cat.head(25).to_string(max_colwidth=45))
