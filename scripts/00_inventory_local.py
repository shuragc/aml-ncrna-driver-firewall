from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
DIRS = [
    "BeatAML2",
    "BEATAML",
    "TCGA-LAML",
    "TCGA_LAML",
    "TARGET-AML",
    "StJude_Pediatric_AML_2024",
    "NPM1_2025_Karakaslar",
    "AML_2022_ELN_Favorable-main",
    "AML_StateSpace_2025",
    "Zeng_2025_AML_21cohorts",
    "GSE116256",
    "CloneTracer_2023",
    "HGNC",
    "GENCODE_G026_recount3",
    "PROGENy",
    "MSigDB_Hallmark_2026.1",
]

for d in DIRS:
    p = BASE / d
    print(f"\n=== {d} ({'EXISTS' if p.exists() else 'MISSING'}) ===")
    if not p.exists():
        continue
    files = sorted([f for f in p.rglob("*") if f.is_file()])
    for f in files[:40]:
        rel = f.relative_to(p)
        mb = f.stat().st_size / (1024 * 1024)
        print(f"  {rel}  ({mb:.2f} MB)")
    if len(files) > 40:
        print(f"  ... (+{len(files) - 40} more files)")
