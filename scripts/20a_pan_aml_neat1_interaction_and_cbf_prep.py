import os
import numpy as np
import pandas as pd

ROOT = r"d:\onedrive\01-研究\2026-33 Multi-Omics Audit of ncRNA-Driver Regulation in AML"
PROC = os.path.join(ROOT, "data", "processed")
TAB = os.path.join(ROOT, "results", "tables")

def zscore(s):
    s = pd.to_numeric(s, errors="coerce")
    sd = s.std(ddof=1)
    if pd.isna(sd) or sd == 0:
        return pd.Series(np.nan, index=s.index)
    return (s - s.mean()) / sd

rows = []

# 1. BeatAML 2.0 (split cleanly by treatment regimen!)
bm_meta = pd.read_parquet(os.path.join(PROC, "beataml2_meta.parquet")).set_index("dbgap_rnaseq_sample", drop=False)
bm_expr = pd.read_parquet(os.path.join(PROC, "beataml2_expr_log2cpm.parquet"))
bm_sig = pd.read_parquet(os.path.join(PROC, "beataml2_signaling.parquet"))
common = bm_meta.index.intersection(bm_expr.columns)
bm = bm_meta.loc[common].copy()
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9"]:
    bm[g] = bm_expr.loc[g, common].values if g in bm_expr.index else np.nan
bm["SIG_Myeloid_Mature"] = bm_sig.loc[common, "SIG_Myeloid_Mature"].values if "SIG_Myeloid_Mature" in bm_sig.columns else np.nan

ven_cum = bm["cumulativeTreatmentRegimens"].fillna("").str.contains("venetoclax|abt-199", case=False)
ven_cur = bm["currentRegimen"].fillna("").str.contains("venetoclax|abt-199", case=False)
bm["any_ven"] = ven_cum | ven_cur
bm["ven_hma"] = (bm["cumulativeTreatmentRegimens"].fillna("").str.contains(r"venetoclax|abt-199", case=False) &
                 bm["cumulativeTreatmentRegimens"].fillna("").str.contains(r"azacitidine|decitabine", case=False))
bm["ven_cur_hma"] = (bm["currentRegimen"].fillna("").str.contains(r"venetoclax|abt-199", case=False) &
                     bm["currentRegimen"].fillna("").str.contains(r"azacitidine|decitabine", case=False))
bm["hma_only"] = (bm["cumulativeTreatmentRegimens"].fillna("").str.contains(r"azacitidine|decitabine", case=False) & ~bm["any_ven"])
bm["intensive_chemo"] = (bm["cumulativeTreatmentRegimens"].fillna("").str.contains(r"7\+3|cytarabine|hidac|idarubicin|daunorubicin", case=False) & ~bm["any_ven"])

# z-score within BeatAML2 cohort
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9", "SIG_Myeloid_Mature"]:
    bm[g + "_z"] = zscore(bm[g])

bm_valid = bm[bm["OS_days"].notna() & (bm["OS_days"] > 0) & bm["OS_event"].notna()].copy()
for sid, r in bm_valid.iterrows():
    if r["any_ven"]:
        tx = "BeatAML2_VEN"
    elif r["intensive_chemo"]:
        tx = "Chemo_Intensive"
    elif r["hma_only"]:
        tx = "HMA_Mono"
    else:
        tx = "Chemo_Other"
    rows.append({
        "cohort": "BeatAML2",
        "platform": "RNAseq",
        "therapy_group": "VEN_BeatAML2" if r["any_ven"] else "Chemo_Era",
        "therapy_detail": tx,
        "ven_hma_strict": bool(r["ven_hma"]),
        "ven_cur_hma": bool(r["ven_cur_hma"]),
        "sample_id": sid,
        "OS_days": float(r["OS_days"]),
        "OS_event": int(float(r["OS_event"])),
        "Age": float(r["Age"]) if pd.notna(r["Age"]) else np.nan,
        "NPM1_mut": bool(r["NPM1_mut"]) if pd.notna(r["NPM1_mut"]) else False,
        "TP53_mut": bool(r["TP53_mut"]) if pd.notna(r["TP53_mut"]) else False,
        "IDH2_mut": bool(r["IDH2_mut"]) if pd.notna(r["IDH2_mut"]) else False,
        "CBFB_MYH11": bool(r["CBFB_MYH11"]) if pd.notna(r["CBFB_MYH11"]) else False,
        "NEAT1": float(r["NEAT1"]),
        "NEAT1_z": float(r["NEAT1_z"]),
        "MALAT1_z": float(r["MALAT1_z"]),
        "NPM1_z": float(r["NPM1_z"]),
        "BCL2_z": float(r["BCL2_z"]),
        "MCL1_z": float(r["MCL1_z"]),
        "HOXA10AS_z": float(r["HOXA10-AS_z"]),
        "HOXA9_z": float(r["HOXA9_z"]),
        "Mono_z": float(r["SIG_Myeloid_Mature_z"]),
    })

# 2. GSE146173 (AMLCG intensive chemo)
g_meta = pd.read_parquet(os.path.join(PROC, "gse146173_meta.parquet")).set_index("sample_id", drop=False)
g_expr = pd.read_parquet(os.path.join(PROC, "gse146173_expr_log2cpm.parquet"))
g_sig = pd.read_parquet(os.path.join(PROC, "gse146173_signaling.parquet"))
if g_sig.index.dtype != object and "sample_id" in g_sig.columns:
    g_sig = g_sig.set_index("sample_id", drop=False)
common = g_meta.index.intersection(g_expr.columns)
gm = g_meta.loc[common].copy()
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9"]:
    gm[g] = g_expr.loc[g, common].values if g in g_expr.index else np.nan
gm["SIG_Myeloid_Mature"] = g_sig.reindex(common)["SIG_Myeloid_Mature"].values if "SIG_Myeloid_Mature" in g_sig.columns else np.nan
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9", "SIG_Myeloid_Mature"]:
    gm[g + "_z"] = zscore(gm[g])

tc = "OS_days" if "OS_days" in gm.columns else next(c for c in gm.columns if "os" in c.lower() and ("day" in c.lower() or "time" in c.lower()))
ec = "OS_event" if "OS_event" in gm.columns else next(c for c in gm.columns if "os" in c.lower() and ("event" in c.lower() or "status" in c.lower()))
agec = "Age" if "Age" in gm.columns else next((c for c in gm.columns if "age" in c.lower()), None)
gm_valid = gm[gm[tc].notna() & (pd.to_numeric(gm[tc], errors="coerce") > 0) & gm[ec].notna()].copy()
for sid, r in gm_valid.iterrows():
    rows.append({
        "cohort": "GSE146173",
        "platform": "RNAseq",
        "therapy_group": "Chemo_Era",
        "therapy_detail": "Chemo_Intensive",
        "ven_hma_strict": False,
        "ven_cur_hma": False,
        "sample_id": sid,
        "OS_days": float(r[tc]),
        "OS_event": int(float(r[ec])),
        "Age": float(r[agec]) if agec and pd.notna(r[agec]) else np.nan,
        "NPM1_mut": bool(r["NPM1_mut"]) if "NPM1_mut" in r and pd.notna(r["NPM1_mut"]) else False,
        "TP53_mut": bool(r["TP53_mut"]) if "TP53_mut" in r and pd.notna(r["TP53_mut"]) else False,
        "IDH2_mut": bool(r["IDH2_mut"]) if "IDH2_mut" in r and pd.notna(r["IDH2_mut"]) else False,
        "CBFB_MYH11": bool(r["CBFB_MYH11"]) if "CBFB_MYH11" in r and pd.notna(r["CBFB_MYH11"]) else False,
        "NEAT1": float(r["NEAT1"]),
        "NEAT1_z": float(r["NEAT1_z"]),
        "MALAT1_z": float(r["MALAT1_z"]),
        "NPM1_z": float(r["NPM1_z"]),
        "BCL2_z": float(r["BCL2_z"]),
        "MCL1_z": float(r["MCL1_z"]),
        "HOXA10AS_z": float(r["HOXA10-AS_z"]),
        "HOXA9_z": float(r["HOXA9_z"]),
        "Mono_z": float(r["SIG_Myeloid_Mature_z"]),
    })

# 3. TCGA-LAML (Chemo-era)
t_meta = pd.read_parquet(os.path.join(PROC, "tcga_laml_meta.parquet")).set_index("patient_id", drop=False)
t_expr = pd.read_parquet(os.path.join(PROC, "tcga_laml_expr_log2tpm.parquet"))
t_sig = pd.read_parquet(os.path.join(PROC, "tcga_laml_signaling.parquet"))
if t_sig.index.dtype != object and "patient_id" in t_sig.columns:
    t_sig = t_sig.set_index("patient_id", drop=False)
common = t_meta.index.intersection(t_expr.columns)
tm = t_meta.loc[common].copy()
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9"]:
    tm[g] = t_expr.loc[g, common].values if g in t_expr.index else np.nan
tm["SIG_Myeloid_Mature"] = t_sig.reindex(common)["SIG_Myeloid_Mature"].values if "SIG_Myeloid_Mature" in t_sig.columns else np.nan
for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9", "SIG_Myeloid_Mature"]:
    tm[g + "_z"] = zscore(tm[g])

tc = "OS_days" if "OS_days" in tm.columns else next(c for c in tm.columns if "os" in c.lower() and ("day" in c.lower() or "time" in c.lower()))
ec = "OS_event" if "OS_event" in tm.columns else next(c for c in tm.columns if "os" in c.lower() and ("event" in c.lower() or "status" in c.lower()))
agec = "Age" if "Age" in tm.columns else next((c for c in tm.columns if "age" in c.lower()), None)
tm_valid = tm[tm[tc].notna() & (pd.to_numeric(tm[tc], errors="coerce") > 0) & tm[ec].notna()].copy()
for sid, r in tm_valid.iterrows():
    rows.append({
        "cohort": "TCGA_LAML",
        "platform": "RNAseq",
        "therapy_group": "Chemo_Era",
        "therapy_detail": "Chemo_Era_TCGA",
        "ven_hma_strict": False,
        "ven_cur_hma": False,
        "sample_id": sid,
        "OS_days": float(r[tc]),
        "OS_event": int(float(r[ec])),
        "Age": float(r[agec]) if agec and pd.notna(r[agec]) else np.nan,
        "NPM1_mut": bool(r["NPM1_mut"]) if "NPM1_mut" in r and pd.notna(r["NPM1_mut"]) else False,
        "TP53_mut": bool(r["TP53_mut"]) if "TP53_mut" in r and pd.notna(r["TP53_mut"]) else False,
        "IDH2_mut": bool(r["IDH2_mut"]) if "IDH2_mut" in r and pd.notna(r["IDH2_mut"]) else False,
        "CBFB_MYH11": bool(r["CBFB_MYH11"]) if "CBFB_MYH11" in r and pd.notna(r["CBFB_MYH11"]) else False,
        "NEAT1": float(r["NEAT1"]),
        "NEAT1_z": float(r["NEAT1_z"]),
        "MALAT1_z": float(r["MALAT1_z"]),
        "NPM1_z": float(r["NPM1_z"]),
        "BCL2_z": float(r["BCL2_z"]),
        "MCL1_z": float(r["MCL1_z"]),
        "HOXA10AS_z": float(r["HOXA10-AS_z"]),
        "HOXA9_z": float(r["HOXA9_z"]),
        "Mono_z": float(r["SIG_Myeloid_Mature_z"]),
    })

# 4. Adult microarrays (strictly excluding GSE10358_Indep from primary meta; keep flag for CBF sensitivity check)
am = pd.read_csv(os.path.join(PROC, "adult_microarray_cbf_npm1_survival.csv"))
for cname, sub in am.groupby("cohort"):
    sub = sub.copy()
    for g in ["NEAT1", "MALAT1", "NPM1", "BCL2", "MCL1", "HOXA10-AS", "HOXA9", "SIG_Myeloid_Mature"]:
        sub[g + "_z"] = zscore(sub[g]) if g in sub.columns else np.nan
    sub_ok = sub[sub["OS_days"].notna() & (sub["OS_days"] > 0) & sub["OS_event"].notna()].copy()
    for _, r in sub_ok.iterrows():
        rows.append({
            "cohort": cname,
            "platform": "Microarray",
            "therapy_group": "Chemo_Era_ExcludedOverlap" if cname == "GSE10358_Indep" else "Chemo_Era",
            "therapy_detail": "Chemo_Microarray",
            "ven_hma_strict": False,
            "ven_cur_hma": False,
            "sample_id": str(r["sample_id"]),
            "OS_days": float(r["OS_days"]),
            "OS_event": int(float(r["OS_event"])),
            "Age": float(r["Age"]) if pd.notna(r["Age"]) else np.nan,
            "NPM1_mut": bool(r["NPM1_mut"]) if pd.notna(r["NPM1_mut"]) else False,
            "TP53_mut": bool(r["TP53_mut"]) if pd.notna(r["TP53_mut"]) else False,
            "IDH2_mut": False,
            "CBFB_MYH11": bool(r["CBFB_MYH11"]) if pd.notna(r["CBFB_MYH11"]) else False,
            "NEAT1": float(r["NEAT1"]) if pd.notna(r["NEAT1"]) else np.nan,
            "NEAT1_z": float(r["NEAT1_z"]) if pd.notna(r["NEAT1_z"]) else np.nan,
            "MALAT1_z": float(r["MALAT1_z"]) if pd.notna(r["MALAT1_z"]) else np.nan,
            "NPM1_z": float(r["NPM1_z"]) if pd.notna(r["NPM1_z"]) else np.nan,
            "BCL2_z": float(r["BCL2_z"]) if pd.notna(r["BCL2_z"]) else np.nan,
            "MCL1_z": float(r["MCL1_z"]) if pd.notna(r["MCL1_z"]) else np.nan,
            "HOXA10AS_z": float(r["HOXA10-AS_z"]) if pd.notna(r["HOXA10-AS_z"]) else np.nan,
            "HOXA9_z": float(r["HOXA9_z"]) if pd.notna(r["HOXA9_z"]) else np.nan,
            "Mono_z": float(r["SIG_Myeloid_Mature_z"]) if pd.notna(r["SIG_Myeloid_Mature_z"]) else np.nan,
        })

# 5. Finland_VENHMA real-world clinical cohort
fv = pd.read_csv(os.path.join(PROC, "finland_venhma_full_clinical_merged.csv"))
fv_tcol = "OS_time_months"
fv_ecol = "status"
print("Finland_VENHMA status values:", fv[fv_ecol].value_counts(dropna=False).to_dict())
# Convert status to 0/1 if string, or keep numeric
if not pd.api.types.is_numeric_dtype(fv[fv_ecol]):
    fv["_os_event"] = fv[fv_ecol].astype(str).str.lower().map(lambda x: 1 if ("dead" in x or "death" in x or x == "1") else (0 if ("alive" in x or "cens" in x or x == "0") else np.nan))
else:
    fv["_os_event"] = fv[fv_ecol].astype(float)

time_mult = 30.4375

for g_src, g_out in [("NEAT1", "NEAT1_z"), ("MALAT1", "MALAT1_z"), ("NPM1", "NPM1_z"), ("BCL2", "BCL2_z"), ("MCL1", "MCL1_z"), ("Monocytic_Score", "Mono_z")]:
    if g_src in fv.columns:
        fv[g_out] = zscore(fv[g_src])
    else:
        fv[g_out] = np.nan

def to_bool(v):
    if pd.isna(v):
        return False
    s = str(v).strip().lower()
    return s in ("1", "1.0", "true", "yes", "mut", "mutated", "positive", "y")

fv_ok = fv[pd.to_numeric(fv[fv_tcol], errors="coerce").notna() & (pd.to_numeric(fv[fv_tcol], errors="coerce") > 0) & fv["_os_event"].notna()].copy()
for _, r in fv_ok.iterrows():
    rows.append({
        "cohort": "Finland_VENHMA",
        "platform": "RNAseq",
        "therapy_group": "VEN_HMA",
        "therapy_detail": "VEN_HMA_Finland",
        "ven_hma_strict": True,
        "ven_cur_hma": True,
        "sample_id": str(r["sid"]),
        "OS_days": float(r[fv_tcol]) * time_mult,
        "OS_event": int(float(r["_os_event"])),
        "Age": np.nan,
        "NPM1_mut": to_bool(r["NPM1_mut_flag"]),
        "TP53_mut": to_bool(r["TP53_mut_flag"]),
        "IDH2_mut": to_bool(r["IDH2"]),
        "CBFB_MYH11": False,
        "NEAT1": float(r["NEAT1"]) if pd.notna(r["NEAT1"]) else np.nan,
        "NEAT1_z": float(r["NEAT1_z"]) if pd.notna(r["NEAT1_z"]) else np.nan,
        "MALAT1_z": float(r["MALAT1_z"]) if pd.notna(r["MALAT1_z"]) else np.nan,
        "NPM1_z": float(r["NPM1_z"]) if pd.notna(r["NPM1_z"]) else np.nan,
        "BCL2_z": float(r["BCL2_z"]) if pd.notna(r["BCL2_z"]) else np.nan,
        "MCL1_z": float(r["MCL1_z"]) if pd.notna(r["MCL1_z"]) else np.nan,
        "HOXA10AS_z": np.nan,
        "HOXA9_z": np.nan,
        "Mono_z": float(r["Mono_z"]) if pd.notna(r["Mono_z"]) else np.nan,
    })

df = pd.DataFrame(rows)
out_csv = os.path.join(PROC, "pan_aml_neat1_therapy_and_cbf_master.csv")
df.to_csv(out_csv, index=False)
print(f"\nSaved {out_csv}: {df.shape}")
print(df.groupby(["cohort", "therapy_group", "therapy_detail"]).agg(
    n=("sample_id", "count"),
    deaths=("OS_event", "sum"),
    neat1_ok=("NEAT1_z", lambda x: x.notna().sum()),
    cbfb_n=("CBFB_MYH11", "sum"),
    npm1_n=("NPM1_mut", "sum"),
))
