import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")
PROC = os.path.join(BASE, "data", "processed")

# 1. Export BeatAML2 CBFB-MYH11 clinical + co-mutation + expression table
bm_meta = pd.read_parquet(os.path.join(PROC, "beataml2_meta.parquet"))
bm_expr = pd.read_parquet(os.path.join(PROC, "beataml2_expr_log2cpm.parquet"))
bm_sig = pd.read_parquet(os.path.join(PROC, "beataml2_signaling.parquet"))
bm_meta = bm_meta.set_index("dbgap_rnaseq_sample", drop=False)

cbf = bm_meta[bm_meta["CBFB_MYH11"] == True].copy()
common_cbf = cbf.index.intersection(bm_expr.columns)
cbf = cbf.loc[common_cbf].copy()
for g in ["HOXA10-AS", "HOXA9", "HOXA10", "MEIS1", "MYH11", "CBFB", "FGD5-AS1", "SNHG12"]:
    if g in bm_expr.index:
        cbf[g] = bm_expr.loc[g, common_cbf].values
for s_col in ["HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "PROGENy_MAPK", "SIG_LSC_Primitive", "SIG_Myeloid_Mature"]:
    if s_col in bm_sig.columns:
        cbf[s_col] = bm_sig.loc[common_cbf, s_col].values

print(f"=== BeatAML2 CBFB-MYH11 (n={len(cbf)}, OS events={int(cbf['OS_event'].sum())}) HOXA10-AS Correlates ===")
for col in ["HOXA9", "HOXA10", "MEIS1", "MYH11", "CBFB", "FGD5-AS1", "SNHG12",
            "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "PROGENy_MAPK",
            "SIG_LSC_Primitive", "SIG_Myeloid_Mature",
            "Age", "BM_blast", "WBC", "KIT_wes_mut", "NRAS_wes_mut", "KRAS_wes_mut", "FLT3_wes_mut", "FLT3_ITD", "isDenovo", "isRelapse"]:
    if col in cbf.columns:
        s = cbf[col]
        if not pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s):
            s = s.astype(str).str.upper().map({"TRUE": 1, "FALSE": 0, "YES": 1, "NO": 0, "1": 1, "0": 0})
        ok = s.notna() & cbf["HOXA10-AS"].notna()
        if ok.sum() >= 10:
            if pd.api.types.is_bool_dtype(s) or s.loc[ok].nunique() == 2:
                vals = s.loc[ok].astype(int)
                if vals.nunique() == 2:
                    r, p = stats.pointbiserialr(vals, cbf.loc[ok, "HOXA10-AS"])
                    m1 = cbf.loc[ok & (vals == 1), "HOXA10-AS"].mean()
                    m0 = cbf.loc[ok & (vals == 0), "HOXA10-AS"].mean()
                    print(f"  [BIN] {col:34s} (n={ok.sum():2d}, pos={int(vals.sum()):2d}): r={r:+.3f}, p={p:.4g} | pos={m1:.2f} vs neg={m0:.2f}")
            else:
                r, p = stats.spearmanr(s.loc[ok].astype(float), cbf.loc[ok, "HOXA10-AS"])
                print(f"  [NUM] {col:34s} (n={ok.sum():2d}): rho={r:+.3f}, p={p:.4g}")

cbf_out_cols = ["dbgap_rnaseq_sample", "OS_days", "OS_event", "Age", "consensus_sex", "BM_blast", "WBC",
                "isDenovo", "isRelapse", "KIT_wes_mut", "NRAS_wes_mut", "KRAS_wes_mut", "FLT3_ITD",
                "HOXA10-AS", "HOXA9", "HOXA10", "MEIS1", "MYH11", "CBFB", "FGD5-AS1", "SNHG12",
                "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "SIG_LSC_Primitive", "SIG_Myeloid_Mature"]
cbf[[c for c in cbf_out_cols if c in cbf.columns]].to_csv(os.path.join(PROC, "beataml2_cbfb_myh11_clinical.csv"), index=False)

# 2. Export Adult Bulk RNA-seq OS dataset for the 6 expanded driver targets across BeatAML2, GSE146173, TCGA-LAML
cohorts = [
    ("BeatAML2", "beataml2_meta.parquet", "beataml2_expr_log2cpm.parquet", "dbgap_rnaseq_sample", "OS_days", "OS_event"),
    ("GSE146173", "gse146173_meta.parquet", "gse146173_expr_log2cpm.parquet", None, "OS_days", "OS_event"),
    ("TCGA_LAML", "tcga_laml_meta.parquet", "tcga_laml_expr_log2tpm.parquet", None, "OS_days", "OS_event"),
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
for cname, mf, ef, idc, tcol, ecol in cohorts:
    m = pd.read_parquet(os.path.join(PROC, mf))
    e = pd.read_parquet(os.path.join(PROC, ef))
    if idc and idc in m.columns:
        m = m.set_index(idc, drop=False)
    # Find OS time & event columns if names differ
    tc = tcol if tcol in m.columns else next((c for c in m.columns if "os_time" in c.lower() or "os_days" in c.lower() or "os_month" in c.lower()), None)
    ec = ecol if ecol in m.columns else next((c for c in m.columns if "os_event" in c.lower() or "os_status" in c.lower()), None)
    print(f"Cohort {cname}: meta={m.shape}, tc={tc}, ec={ec}")
    common = m.index.intersection(e.columns)
    m = m.loc[common]
    for st, dg in targets:
        if st not in m.columns or dg not in e.index:
            continue
        sub = m[m[st] == True]
        for sid, row in sub.iterrows():
            tv = row[tc]
            ev = row[ec]
            if pd.notna(tv) and pd.notna(ev) and float(tv) > 0:
                os_rows.append({
                    "cohort": cname, "subtype": st, "driver_gene": dg, "sample_id": sid,
                    "os_time": float(tv), "os_event": int(float(ev)),
                    "expr": float(e.loc[dg, sid])
                })
pd.DataFrame(os_rows).to_csv(os.path.join(PROC, "expanded6_adult_driver_os.csv"), index=False)
print(f"Exported expanded6_adult_driver_os.csv: {len(os_rows)} patient-target rows")
