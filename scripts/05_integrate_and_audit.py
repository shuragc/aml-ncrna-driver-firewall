from pathlib import Path
import numpy as np
import pandas as pd

RES = Path("results/tables")

bulk_short = pd.read_csv(RES / "05_bulk_shortlisted_candidates.csv")
sc_mvn = pd.read_csv(RES / "06a_sc_malig_vs_normal_source.csv")
sc_pb = pd.read_csv(RES / "06b_sc_malignant_pseudobulk_cor.csv")
sc_ws = pd.read_csv(RES / "06d_sc_within_state_summary.csv")
surv_nc = pd.read_csv(RES / "07d_ncrna_os_meta.csv")
surv_drv = pd.read_csv(RES / "07b_driver_and_signaling_os_meta.csv")

# Merge all layers on (subtype, driver_gene, ncRNA)
m = bulk_short.merge(
    sc_mvn.rename(columns={"gene": "ncRNA"}),
    on=["subtype", "ncRNA"],
    how="left",
).merge(
    sc_pb.rename(columns={"gene": "ncRNA"}),
    on=["subtype", "driver_gene", "ncRNA"],
    how="left",
).merge(
    sc_ws.rename(columns={"gene": "ncRNA"}),
    on=["subtype", "driver_gene", "ncRNA"],
    how="left",
).merge(
    surv_nc,
    on=["subtype", "driver_gene", "ncRNA"],
    how="left",
    suffixes=("", "_os"),
)

# Classify validation status objectively across Bulk + SC!
def classify_status(r):
    b_r = r["meta_rho_adj"]
    b_fdr = r["meta_fdr_adj"]
    det = r["pct_det_malig"]
    pb_r = r["sc_pb_rho_raw"]
    ws_r = r["median_rho_metacell"]
    ws_p = r["wilcox_p_metacell"]

    bulk_sig = pd.notna(b_fdr) and b_fdr < 0.05 and pd.notna(b_r) and abs(b_r) >= 0.25 and r["n_cohorts"] >= 3
    if not bulk_sig:
        return "Not_Bulk_Robust"

    # Check if undetectable / too sparse in 10x scRNA-seq (<1% of malignant cells)
    if pd.isna(det) or det < 1.0:
        return "Bulk_Sig__SC_Dropout_LowExpr"

    same_dir_ws = pd.notna(ws_r) and (np.sign(ws_r) == np.sign(b_r))
    same_dir_pb = pd.notna(pb_r) and (np.sign(pb_r) == np.sign(b_r))

    if same_dir_ws and pd.notna(ws_p) and ws_p < 0.05 and abs(ws_r) >= 0.12:
        return "TierA_Validated_Bulk_AND_SC_WithinState"
    elif same_dir_pb and abs(pb_r) >= 0.30 and (not same_dir_ws or abs(ws_r) < 0.12):
        return "TierB_Bulk_AND_SC_Pseudobulk_Only_(InterPatient_Not_WithinState)"
    else:
        return "TierC_Bulk_Sig_BUT_Collapsed_In_SC"

m["validation_tier"] = m.apply(classify_status, axis=1)
m.to_csv(RES / "08_master_integrated_bulk_sc_survival.csv", index=False)

print("=== MASTER VALIDATION TIER COUNTS (Among Top Bulk-Robust Named Candidates) ===")
m_robust = m[m["validation_tier"] != "Not_Bulk_Robust"].copy()
print(pd.crosstab([m_robust["subtype"], m_robust["driver_gene"]], m_robust["validation_tier"]).to_string())

print("\n=== DETAILED REPORT BY SUBTYPE x DRIVER (Top Bulk Hits + Validation Outcomes) ===")
cols = [
    "ncRNA", "location", "meta_rho_raw", "meta_rho_adj", "meta_fdr_adj",
    "cpm_malig", "pct_det_malig", "log2fc_malig_vs_norm",
    "sc_pb_rho_raw", "median_rho_metacell", "median_r_sc_libadj", "wilcox_p_metacell",
    "meta_hr", "meta_p", "validation_tier"
]
for (st, drv), grp in m.groupby(["subtype", "driver_gene"]):
    print(f"\n==================== {st} -> {drv} ====================")
    # Show Tier A first, then Tier B, then top Tier C / Dropout, plus any OS p<0.05
    sub = grp[(grp["validation_tier"] != "Not_Bulk_Robust") | (grp["meta_p"] < 0.05)].copy()
    tier_ord = {
        "TierA_Validated_Bulk_AND_SC_WithinState": 1,
        "TierB_Bulk_AND_SC_Pseudobulk_Only_(InterPatient_Not_WithinState)": 2,
        "TierC_Bulk_Sig_BUT_Collapsed_In_SC": 3,
        "Bulk_Sig__SC_Dropout_LowExpr": 4,
        "Not_Bulk_Robust": 5,
    }
    sub["_ord"] = sub["validation_tier"].map(tier_ord)
    sub = sub.sort_values(["_ord", "meta_p_adj"]).head(18)
    disp = sub[cols].copy()
    for c in ["meta_rho_raw", "meta_rho_adj", "log2fc_malig_vs_norm", "sc_pb_rho_raw", "median_rho_metacell", "median_r_sc_libadj", "meta_hr"]:
        disp[c] = disp[c].round(3)
    for c in ["cpm_malig", "pct_det_malig"]:
        disp[c] = disp[c].round(1)
    for c in ["meta_fdr_adj", "wilcox_p_metacell", "meta_p"]:
        disp[c] = disp[c].apply(lambda v: f"{v:.2e}" if pd.notna(v) else "NA")
    print(disp.to_string(index=False))

# Also check single-cell Malignant vs Normal for MYH11 and RUNX1T1 in their own subtypes!
print("\n=== Single-Cell Driver Gene Expression (Malignant vs Normal) across all 4 subtypes ===")
drv_sc = sc_mvn[sc_mvn["gene"].isin(["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "HOXA9", "MEIS1", "LINC00649"])].sort_values(["subtype", "gene"])
print(drv_sc[["subtype", "gene", "n_malig_cells", "n_norm_cells", "cpm_malig", "cpm_norm", "pct_det_malig", "pct_det_norm", "log2fc_malig_vs_norm"]].round(2).to_string(index=False))
