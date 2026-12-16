import os
import numpy as np
import pandas as pd

BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")
PROC = os.path.join(BASE, "data", "processed")

# 1. Check GSE146173 and TCGA_LAML meta sample ID columns & export full 3-cohort expanded6 OS
cohorts = [
    ("BeatAML2", "beataml2_meta.parquet", "beataml2_expr_log2cpm.parquet"),
    ("GSE146173", "gse146173_meta.parquet", "gse146173_expr_log2cpm.parquet"),
    ("TCGA_LAML", "tcga_laml_meta.parquet", "tcga_laml_expr_log2tpm.parquet"),
]
targets = [
    ("FLT3_ITD", "FLT3"),
    ("DNMT3A_mut", "DNMT3A"),
    ("IDH1_mut", "IDH1"),
    ("IDH2_mut", "IDH2"),
    ("KMT2A_r", "HOXA9"),
    ("KMT2A_r", "MEIS1"),
]
os_rows = []
for cname, mf, ef in cohorts:
    m = pd.read_parquet(os.path.join(PROC, mf))
    e = pd.read_parquet(os.path.join(PROC, ef))
    ecols = set(e.columns)
    # Match index or best column
    best_col = None
    best_ov = len(set(m.index) & ecols)
    for c in m.columns:
        ov = len(set(m[c].astype(str)) & ecols)
        if ov > best_ov:
            best_ov = ov
            best_col = c
    if best_col is not None:
        m = m.set_index(m[best_col].astype(str), drop=False)
    tc = "OS_days" if "OS_days" in m.columns else next((c for c in m.columns if "os_day" in c.lower() or "os_time" in c.lower()), None)
    ec = "OS_event" if "OS_event" in m.columns else next((c for c in m.columns if "os_event" in c.lower()), None)
    common = m.index.intersection(e.columns)
    m = m.loc[common]
    print(f"{cname}: matched={len(common)} via {best_col or 'index'}, tc={tc}, ec={ec}")
    for st, dg in targets:
        if st not in m.columns or dg not in e.index:
            continue
        sub = m[m[st] == True]
        n_ok = 0
        for sid, row in sub.iterrows():
            tv, ev = row[tc], row[ec]
            if pd.notna(tv) and pd.notna(ev) and float(tv) > 0:
                os_rows.append({
                    "cohort": cname, "subtype": st, "driver_gene": dg, "sample_id": sid,
                    "os_time": float(tv), "os_event": int(float(ev)),
                    "expr": float(e.loc[dg, sid])
                })
                n_ok += 1
        print(f"  {st:12s} {dg:6s}: n_os={n_ok}")

pd.DataFrame(os_rows).to_csv(os.path.join(PROC, "expanded6_adult_driver_os.csv"), index=False)
