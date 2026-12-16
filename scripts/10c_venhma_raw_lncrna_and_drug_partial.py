import warnings
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")
RES = Path("results/tables")

# ---------------------------------------------------------------------------
# 1. Extract full lncRNAs (NEAT1, GAS5, ZFAS1, SNHG6, HOXA10-AS, etc.) from Finland_VENHMA Raw Salmon quant.genes.sf!
# ---------------------------------------------------------------------------
print("=== 1. Extracting lncRNAs from Finland_VENHMA Raw_RNAseq_data.zip (Salmon TPM) ===")
target_ens = {
    "ENSG00000245532": "NEAT1",
    "ENSG00000251562": "MALAT1",
    "ENSG00000181163": "NPM1",
    "ENSG00000234741": "GAS5",
    "ENSG00000177410": "ZFAS1",
    "ENSG00000245910": "SNHG6",
    "ENSG00000269893": "SNHG8",
    "ENSG00000171791": "BCL2",
    "ENSG00000143384": "MCL1",
    "ENSG00000253187": "HOXA10-AS",
    "ENSG00000078399": "HOXA9",
    "ENSG00000143995": "MEIS1",
    "ENSG00000170458": "CD14",
    "ENSG00000090382": "LYZ",
    "ENSG00000143546": "S100A8",
    "ENSG00000163220": "S100A9",
    "ENSG00000141510": "TP53",
    "ENSG00000230590": "FTX",
    "ENSG00000229989": "MIR181A1HG",
    "ENSG00000237945": "LINC00649",
}

vz = BASE / "Finland_VENHMA" / "测序数据" / "Raw_RNAseq_data.zip"
sample_tpms = {}
with zipfile.ZipFile(vz) as zf:
    for nm in zf.namelist():
        if not nm.endswith(".quant.genes.sf") or nm.startswith("__MACOSX"):
            continue
        sid = Path(nm).name.replace(".quant.genes.sf", "").strip()
        with zf.open(nm) as fh:
            d = pd.read_csv(fh, sep="\t", usecols=["Name", "TPM"])
            d["ens"] = d["Name"].astype(str).str.replace(r"\.\d+$", "", regex=True)
            sub = d[d["ens"].isin(target_ens)]
            row = {target_ens[e]: np.log2(float(t) + 1.0) for e, t in zip(sub["ens"], sub["TPM"])}
            sample_tpms[sid] = row

raw_df = pd.DataFrame.from_dict(sample_tpms, orient="index")
raw_df.index.name = "sid"
print(f"Extracted Salmon log2(TPM+1) from VENHMA raw zip: {raw_df.shape}, cols={list(raw_df.columns)}")

fv_clin = pd.read_excel(BASE / "Finland_VENHMA" / "非测序数据" / "File1_Cohort_annotation_113pts.xlsx")
fv_clin["sid"] = fv_clin["Study_subject"].astype(str).str.strip()
fv_m = fv_clin[fv_clin["sid"].isin(raw_df.index)].copy().set_index("sid")
raw_df = raw_df.loc[fv_m.index].copy()

def zscore(s): return (s - s.mean()) / (s.std() + 1e-8)
raw_df["NEAT1_minus_NPM1"] = zscore(raw_df["NEAT1"]) - zscore(raw_df["NPM1"])
raw_df["Monocytic_Score"] = raw_df[["CD14", "LYZ", "S100A8", "S100A9"]].apply(zscore).mean(axis=1)
raw_df["MCL1_minus_BCL2"] = zscore(raw_df["MCL1"]) - zscore(raw_df["BCL2"])

merged_vh = fv_m[["Best_response_VEN/HMA", "Response_group", "status", "OS_time_months", "NPM1", "TP53", "FLT3_itd", "DNMT3A", "IDH1", "IDH2", "del_17p", "blasts_bm_scr"]].rename(
    columns={"NPM1": "NPM1_mut_flag", "TP53": "TP53_mut_flag"}
).join(raw_df)
merged_vh.reset_index().to_csv(PROC / "finland_venhma_raw_lncrna_merged.csv", index=False)

rows_vh = []
for sub_lbl, mask in [
    ("All_VENHMA_Treated", fv_m["Response_group"].isin(["responder", "refractory"])),
    ("All_Incl_ExVivoRes", fv_m["Response_group"].isin(["responder", "refractory", "Ex_vivo_VEN_res"])),
    ("NPM1_mut_VENHMA", (fv_m["NPM1"] == "Yes") & fv_m["Response_group"].isin(["responder", "refractory", "Ex_vivo_VEN_res"])),
]:
    sm = fv_m.loc[mask]
    is_res = (~(sm["Response_group"] == "responder")).astype(int)
    for ft in raw_df.columns:
        v1 = raw_df.loc[sm.index[is_res == 1], ft].dropna()
        v0 = raw_df.loc[sm.index[is_res == 0], ft].dropna()
        if len(v1) < 2 or len(v0) < 2:
            continue
        u, p = stats.mannwhitneyu(v1, v0)
        rows_vh.append({
            "subset": sub_lbl, "feature": ft,
            "n_res": len(v1), "n_rsp": len(v0),
            "med_res": float(v1.median()), "med_rsp": float(v0.median()),
            "delta": float(v1.median() - v0.median()),
            "auc_resistance": float(u / (len(v1) * len(v0))),
            "mw_p": float(p),
        })
df_vh = pd.DataFrame(rows_vh)
df_vh.to_csv(RES / "11c_finland_venhma_raw_lncrna_response.csv", index=False)
print("\nFinland VEN+HMA Clinical Resistance (with NEAT1, GAS5, ZFAS1, SNHG6, HOXA10-AS!):")
print(df_vh[df_vh["subset"] == "All_VENHMA_Treated"].sort_values("mw_p").round(4).to_string(index=False))

# Check correlation of NEAT1 vs NPM1/GAS5 in Finland_VENHMA too!
r_nn, p_nn = stats.spearmanr(raw_df["NEAT1"], raw_df["NPM1"])
r_ng, p_ng = stats.spearmanr(raw_df["NPM1"], raw_df["GAS5"])
print(f"\nFinland_VENHMA (n={len(raw_df)}): NEAT1 vs NPM1 rho={r_nn:.3f} (p={p_nn:.3g}) | NPM1 vs GAS5 rho={r_ng:.3f} (p={p_ng:.3g})")

# ---------------------------------------------------------------------------
# 2. BeatAML2 Venetoclax Partial-Correlation Stress Test (adjusting for Monocytic state!)
#    + Full 11 FDR<0.05 drugs for HOXA10-AS in CBFB-MYH11
# ---------------------------------------------------------------------------
print("\n=== 2. BeatAML2 Venetoclax Stress Test: Does GAS5 / NPM1 / NEAT1 Survive Monocytic Adjustment? ===")
bm_expr = pd.read_parquet(PROC / "beataml2_expr_log2cpm.parquet")
bm_meta = pd.read_parquet(PROC / "beataml2_meta.parquet").drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
bm_sig = pd.read_parquet(PROC / "beataml2_signaling.parquet")
dr = pd.read_csv(BASE / "BeatAML2" / "非测序数据" / "EZH2项目归档_20261030" / "data" / "BeatAML2" / "beataml_probit_curve_fits_v4_dbgap.txt", sep="\t")
ven = dr[(dr["inhibitor"] == "Venetoclax") & dr["auc"].notna()].groupby("dbgap_rnaseq_sample")["auc"].median()

npm1_ven_ids = [s for s in bm_meta.index[bm_meta["NPM1_mut"] == 1] if s in ven.index]
y_ven = ven.loc[npm1_ven_ids].to_numpy(dtype=np.float64)
cov_mono = bm_sig.loc[npm1_ven_ids, ["SIG_Myeloid_Mature", "SIG_LSC_Primitive", "SIG_T_NK_Immune"]].to_numpy(dtype=np.float64)
Z = np.column_stack([np.ones(len(y_ven)), cov_mono])
Q, _ = np.linalg.qr(Z)
y_ven_res = y_ven - Q @ (Q.T @ y_ven)

ven_rows = []
for g in ["NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "NEAT1", "MALAT1", "BCL2", "MCL1", "HOXA9"]:
    if g not in bm_expr.index:
        continue
    x = bm_expr.loc[g, npm1_ven_ids].to_numpy(dtype=np.float64)
    r_raw, p_raw = stats.spearmanr(x, y_ven)
    x_res = x - Q @ (Q.T @ x)
    r_adj, p_adj = stats.spearmanr(x_res, y_ven_res)
    ven_rows.append({"gene": g, "n": len(npm1_ven_ids), "rho_ven_raw": r_raw, "p_raw": p_raw, "rho_ven_adj_state": r_adj, "p_adj_state": p_adj})
# Also test SIG_Myeloid_Mature itself
xm = bm_sig.loc[npm1_ven_ids, "SIG_Myeloid_Mature"].to_numpy(dtype=np.float64)
rm, pm = stats.spearmanr(xm, y_ven)
ven_rows.append({"gene": "SIG_Myeloid_Mature", "n": len(npm1_ven_ids), "rho_ven_raw": rm, "p_raw": pm, "rho_ven_adj_state": np.nan, "p_adj_state": np.nan})

df_vs = pd.DataFrame(ven_rows).sort_values("rho_ven_raw")
df_vs.to_csv(RES / "11e_npm1_venetoclax_state_confounding.csv", index=False)
print(df_vs.round(4).to_string(index=False))

# Print all 11 FDR < 0.05 drugs for HOXA10-AS in CBFB-MYH11
df_dr = pd.read_csv(RES / "11b_beataml2_exvivo_drug_associations.csv")
print("\n=== 3. All FDR < 0.05 Drugs for HOXA10-AS inside CBFB-MYH11 (BeatAML2) ===")
h10 = df_dr[(df_dr["subtype"] == "CBFB_MYH11") & (df_dr["feature"] == "HOXA10-AS") & (df_dr["fdr"] < 0.05)].sort_values("p_value")
print(h10[["inhibitor", "drug_family", "n", "rho_auc", "p_value", "fdr"]].round(4).to_string(index=False))
