import os
import glob
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")
PROC = os.path.join(BASE, "data", "processed")
FINLAND_XLSX = r"D:\onedrive\03-仓储\09_大件\Finland_VENHMA\非测序数据\File1_Cohort_annotation_113pts.xlsx"

print("=== 1. COMPUTING PAN-GENE PROMISCUITY INDEX (PGPI) FOR ALL CANDIDATES ===")
beat_expr = pd.read_parquet(os.path.join(PROC, "beataml2_expr_log2cpm.parquet"))
biotype = pd.read_parquet(os.path.join(PROC, "gene_biotype_catalog.parquet"))
# Identify coding genes in BeatAML2
print("biotype cols:", list(biotype.columns), "index:", biotype.index.name)
sym_col = next((c for c in ["symbol", "gene_symbol", "gene", "gene_name", "hgnc_symbol"] if c in biotype.columns), None)
cls_col = next((c for c in ["biotype_class", "broad_class", "biotype", "class"] if c in biotype.columns), biotype.columns[-1])
if sym_col is not None:
    bt_map = dict(zip(biotype[sym_col], biotype[cls_col]))
else:
    bt_map = dict(zip(biotype.index, biotype[cls_col]))
coding_genes = [g for g in beat_expr.index if bt_map.get(g) == "protein_coding"]
print(f"BeatAML2 samples: {beat_expr.shape[1]}, protein-coding genes: {len(coding_genes)}")

# Rank-transform expression across samples once for fast exact Spearman via Pearson
X_cod = beat_expr.loc[coding_genes].rank(axis=1).values
X_cod = X_cod - X_cod.mean(axis=1, keepdims=True)
X_cod_norm = np.linalg.norm(X_cod, axis=1, keepdims=True)
X_cod_norm[X_cod_norm == 0] = 1.0
X_cod_unit = X_cod / X_cod_norm

# Load shortlists & SC tables
sc_orig = pd.read_csv(os.path.join(TAB, "06d_sc_within_state_summary.csv"))
sc_exp = pd.read_csv(os.path.join(TAB, "10c_sc_expanded_within_state_summary.csv"))
sc_src_orig = pd.read_csv(os.path.join(TAB, "06a_sc_malig_vs_normal_source.csv"))
sc_src_exp = pd.read_csv(os.path.join(TAB, "10a_sc_expanded_malig_vs_norm.csv"))
sc_pb_orig = pd.read_csv(os.path.join(TAB, "06b_sc_malignant_pseudobulk_cor.csv"))
sc_pb_exp = pd.read_csv(os.path.join(TAB, "10b_sc_expanded_pseudobulk_cor.csv"))

# Standardize SC within-state columns across 06d and 10c
print("06d cols:", list(sc_orig.columns))
print("10c cols:", list(sc_exp.columns))
print("06a cols:", list(sc_src_orig.columns))
print("10a cols:", list(sc_src_exp.columns))
print("06b cols:", list(sc_pb_orig.columns))
print("10b cols:", list(sc_pb_exp.columns))

# Rename 06d to match 10c
sc_orig_std = sc_orig.rename(columns={
    "median_rho_meta": "median_rho_metacell",
    "mean_rho_meta": "mean_rho_metacell",
    "median_r_sc_lib": "median_r_sc_libadj",
    "p_wilcox_meta": "wilcox_p_metacell",
    "n_patient_state_units": "n_units",
    "ncrna": "gene",
    "ncRNA": "gene",
})
# Keep common columns
common_ws = ["subtype", "driver_gene", "gene", "n_units", "n_patients", "total_cells",
             "mean_det_frac", "median_rho_metacell", "mean_rho_metacell",
             "median_r_sc_libadj", "wilcox_p_metacell"]
# Ensure columns exist
for df_name, df in [("06d", sc_orig_std), ("10c", sc_exp)]:
    missing = [c for c in common_ws if c not in df.columns]
    if missing:
        print(f"WARNING {df_name} missing: {missing}")

sc_ws_all = pd.concat([
    sc_exp[[c for c in common_ws if c in sc_exp.columns]],
    sc_orig_std[[c for c in common_ws if c in sc_orig_std.columns]]
], ignore_index=True)
# Prefer 10c if duplicate (subtype, driver_gene, gene) because 10c used all 9 cohorts
sc_ws_all = sc_ws_all.drop_duplicates(subset=["subtype", "driver_gene", "gene"], keep="first")

# Standardize SC malig vs norm
sc_src_orig_std = sc_src_orig.rename(columns={"ncrna": "gene", "ncRNA": "gene"})
common_src = ["subtype", "gene", "n_studies", "n_malig_cells", "n_norm_cells",
              "cpm_malig", "cpm_norm", "pct_det_malig", "pct_det_norm", "log2fc_malig_vs_norm"]
sc_src_all = pd.concat([
    sc_src_exp[[c for c in common_src if c in sc_src_exp.columns]],
    sc_src_orig_std[[c for c in common_src if c in sc_src_orig_std.columns]]
], ignore_index=True).drop_duplicates(subset=["subtype", "gene"], keep="first")

# Standardize SC pseudobulk
sc_pb_orig_std = sc_pb_orig.rename(columns={"ncrna": "gene", "ncRNA": "gene", "rho_pb": "pb_rho", "p_pb": "pb_p"})
sc_pb_exp_std = sc_pb_exp.rename(columns={"rho_pb": "pb_rho", "p_pb": "pb_p", "rho_pseudobulk": "pb_rho", "p_pseudobulk": "pb_p"})
print("sc_pb_orig_std cols:", list(sc_pb_orig_std.columns))
print("sc_pb_exp_std cols:", list(sc_pb_exp_std.columns))
sc_pb_all = pd.concat([sc_pb_exp_std, sc_pb_orig_std], ignore_index=True).drop_duplicates(subset=["subtype", "driver_gene", "gene"], keep="first")

# Load all 12 bulk 6-layer files
fw_sum = pd.read_csv(os.path.join(TAB, "09_all12_drivers_firewall_summary.csv"))
shortlist_12 = pd.read_csv(os.path.join(TAB, "09b_all12_drivers_shortlist.csv"))
print("09b shortlist shape:", shortlist_12.shape, "cols:", list(shortlist_12.columns))

# Also load all 12 full bulk_6layer tables to get exact bulk stats for every gene tested in SC!
bulk_dfs = []
for _, row in fw_sum.iterrows():
    st, dg = row["subtype"], row["driver_gene"]
    fp = os.path.join(TAB, f"09_bulk_6layer_{st}_{dg}.csv")
    bdf = pd.read_csv(fp)
    bdf["subtype"] = st
    bdf["driver_gene"] = dg
    bulk_dfs.append(bdf)
bulk_all = pd.concat(bulk_dfs, ignore_index=True)
print("bulk_all shape:", bulk_all.shape, "cols:", list(bulk_all.columns))

# Merge SC within-state onto bulk_all for all genes present in SC
gene_col = "gene" if "gene" in bulk_all.columns else ("ncRNA" if "ncRNA" in bulk_all.columns else "symbol")
bulk_all = bulk_all.rename(columns={gene_col: "gene"})

merged = bulk_all.merge(sc_ws_all, on=["subtype", "driver_gene", "gene"], how="inner")
merged = merged.merge(sc_src_all, on=["subtype", "gene"], how="left")
# Merge pseudobulk cleanly
pb_sub = sc_pb_all[["subtype", "driver_gene", "gene", "n_patients", "sc_pb_rho_raw", "sc_pb_p_raw"]].rename(
    columns={"n_patients": "pb_n_patients"}
)
merged = merged.merge(pb_sub, on=["subtype", "driver_gene", "gene"], how="left")

# Compute PGPI for every unique gene in merged (and shortlist)
uniq_genes = sorted(set(merged["gene"].unique()) & set(beat_expr.index))
print(f"Computing PGPI for {len(uniq_genes)} SC-tested ncRNAs in BeatAML2...")
Y = beat_expr.loc[uniq_genes].rank(axis=1).values
Y = Y - Y.mean(axis=1, keepdims=True)
Y_norm = np.linalg.norm(Y, axis=1, keepdims=True)
Y_norm[Y_norm == 0] = 1.0
Y_unit = Y / Y_norm
R = np.abs(Y_unit @ X_cod_unit.T)  # (n_cand, n_coding)
pgpi_df = pd.DataFrame({
    "gene": uniq_genes,
    "pgpi_pct_r04": (R >= 0.4).mean(axis=1) * 100.0,
    "pgpi_n_r04": (R >= 0.4).sum(axis=1),
    "pgpi_pct_r03": (R >= 0.3).mean(axis=1) * 100.0,
    "pgpi_median_abs_r": np.median(R, axis=1),
})
merged = merged.merge(pgpi_df, on="gene", how="left")

raw_r_col = "meta_rho_raw"
f3_r_col = "meta_rho_adj3"
f4_r_col = "meta_rho_adj4_master"

# Filter to true ncRNAs (exclude positive coding controls when counting ncRNA survivors!)
merged["biotype_class"] = merged["gene"].map(lambda g: bt_map.get(g, "unknown"))
merged["is_ncrna"] = ~merged["biotype_class"].isin(["protein_coding"])

# Sign-consistent SC within-state survival criterion:
# 1) Bulk F4 pass (or Bulk raw significant & same sign), 2) SC same sign as bulk raw,
# 3) |median_rho_metacell| >= 0.05, 4) wilcox_p_metacell < 0.05, 5) n_units >= 5 & n_patients >= 3
# 6) Malignant enrichment check: not >2-fold normal-immune-biased (log2fc_malig_vs_norm > -1.0)
def classify_row(r):
    b_raw = r[raw_r_col]
    b_f4 = r[f4_r_col]
    sc_r = r["median_rho_metacell"]
    sc_p = r["wilcox_p_metacell"]
    n_u = r["n_units"]
    n_p = r["n_patients"]
    lfc = r["log2fc_malig_vs_norm"] if pd.notna(r["log2fc_malig_vs_norm"]) else 0.0
    pgpi = r["pgpi_pct_r04"] if pd.notna(r["pgpi_pct_r04"]) else 0.0
    same_sign_sc = pd.notna(b_raw) and pd.notna(sc_r) and (np.sign(b_raw) == np.sign(sc_r))
    sc_pass = same_sign_sc and (abs(sc_r) >= 0.05) and pd.notna(sc_p) and (sc_p < 0.05) and (n_u >= 5) and (n_p >= 3)
    f4_pass = pd.notna(b_f4) and (abs(b_f4) >= 0.15) and (np.sign(b_f4) == np.sign(b_raw))
    if not r["is_ncrna"]:
        return "Positive_Coding_Control"
    if sc_pass and lfc > -1.0:
        if r.get("same_band", False) or r.get("is_same_band", False):
            return "Tier_A1_SC_Validated_Cis_Band"
        elif r.get("same_chr", False) or r.get("is_same_chr", False):
            return "Tier_A2_SC_Validated_Same_Chr"
        elif pgpi >= 15.0:
            return "Tier_A3_SC_Validated_Broad_Module"
        else:
            return "Tier_A2_SC_Validated_Trans_or_State"
    elif sc_pass and lfc <= -1.0:
        return "Tier_B_Normal_Immune_Enriched_SC"
    elif pgpi >= 15.0:
        return "Tier_D_Promiscuous_Bulk_Hitchhiker"
    elif not f4_pass and pd.notna(b_raw) and abs(b_raw) >= 0.25:
        return "Tier_B_Master_Program_Confounded"
    else:
        return "Tier_C_Collapsed_in_SC"

merged["audit_tier"] = merged.apply(classify_row, axis=1)
merged.to_csv(os.path.join(TAB, "13b_all12_drivers_candidate_master.csv"), index=False)

# Build the 12-target Firewall Attrition Summary Table
# Also pull Driver mRNA Adult OS Meta-HR from 07b and 12b
os_07b = pd.read_csv(os.path.join(TAB, "07b_driver_and_signaling_os_meta.csv"))
os_12b = pd.read_csv(os.path.join(TAB, "12b_adult_6cohort_meta_os_summary.csv"))

rows = []
for _, r in fw_sum.iterrows():
    st, dg = r["subtype"], r["driver_gene"]
    sub = merged[(merged["subtype"] == st) & (merged["driver_gene"] == dg) & (merged["is_ncrna"])]
    n_sc_tested = len(sub)
    # Count F5 SC within-state survivors (all true ncRNAs tested in SC that pass SC sign-consistent metacell criterion)
    sc_surv = sub[sub["audit_tier"].str.startswith("Tier_A")]
    sc_surv_cis = sc_surv[sc_surv["audit_tier"] == "Tier_A1_SC_Validated_Cis_Band"]
    # Also compute median PGPI of F4 bulk survivors vs SC survivors
    med_pgpi_tested = sub["pgpi_pct_r04"].median() if len(sub) else np.nan
    top_sc_list = ", ".join(
        f"{x.gene}({x.median_rho_metacell:+.2f})"
        for x in sc_surv.sort_values("median_rho_metacell", key=lambda s: s.abs(), ascending=False).head(5).itertuples()
    )
    # Get driver OS
    os_match = os_12b[(os_12b["subtype"] == st) & (os_12b["feature"] == dg)]
    if len(os_match) == 0:
        os_match = os_07b[(os_07b["subtype"] == st) & (os_07b["feature"] == dg)]
    if len(os_match) > 0:
        d_hr = float(os_match.iloc[0]["meta_hr"])
        d_p = float(os_match.iloc[0]["meta_p"])
        d_n = int(os_match.iloc[0].get("total_n", os_match.iloc[0].get("n_total", 0)))
    else:
        d_hr, d_p, d_n = np.nan, np.nan, 0

    rows.append({
        "subtype": st,
        "driver_gene": dg,
        "driver_band": r["driver_band"],
        "n_bulk_cohorts": int(r["n_cohorts_avail"]),
        "bulk_total_n": int(r["total_n_max"]),
        "F1_pseudogenes_r04": int(r["F1_pseudogenes_r04_BeatAML"]),
        "F2_true_ncRNA_tested": int(r["F2_true_ncRNA_tested_ge2c"]),
        "F2_bulk_raw_FDR05_r25": int(r["F2_raw_meta_FDR05_r25"]),
        "F3_cellstate_genomic_adj": int(r["F3_cellstate_genomic_adj_consistent"]),
        "F4_master_program_adj": int(r["F4_master_program_adj_consistent"]),
        "F4_same_band_cis": int(r["F4_same_band_cis"]),
        "F5_sc_patients": int(sub["n_patients"].max()) if len(sub) else 0,
        "F5_sc_tested_ncRNAs": n_sc_tested,
        "F5_sc_within_state_survivors": len(sc_surv),
        "F5_sc_cis_band_survivors": len(sc_surv_cis),
        "F5_sc_survival_rate_pct": round(100.0 * len(sc_surv) / max(n_sc_tested, 1), 1),
        "median_PGPI_tested_pct": round(med_pgpi_tested, 2) if pd.notna(med_pgpi_tested) else np.nan,
        "F6_driver_OS_n": d_n,
        "F6_driver_OS_HR": round(d_hr, 3) if pd.notna(d_hr) else np.nan,
        "F6_driver_OS_p": round(d_p, 4) if pd.notna(d_p) else np.nan,
        "top_F5_survivors": top_sc_list,
    })

master_fw = pd.DataFrame(rows)
master_fw.to_csv(os.path.join(TAB, "13a_all12_drivers_6layer_attrition_master.csv"), index=False)
print("\n=== MASTER 12-TARGET SIX-LAYER FIREWALL ATTRITION TABLE ===")
print(master_fw[["subtype", "driver_gene", "F1_pseudogenes_r04", "F2_bulk_raw_FDR05_r25",
                 "F3_cellstate_genomic_adj", "F4_master_program_adj",
                 "F5_sc_tested_ncRNAs", "F5_sc_within_state_survivors", "top_F5_survivors"]].to_string(index=False))

print("\n=== 2. FINLAND VEN-HMA FULL CLINICAL & TECHNICAL CONFOUNDER AUDIT ===")
xl = pd.ExcelFile(FINLAND_XLSX)
print("Finland Excel sheets:", xl.sheet_names)
fin_clin = pd.read_excel(FINLAND_XLSX, sheet_name=0)
print("File1 shape:", fin_clin.shape)
print("File1 columns:", list(fin_clin.columns))
fin_raw = pd.read_csv(os.path.join(PROC, "finland_venhma_raw_lncrna_merged.csv"))

# Find ID column in fin_clin
id_col = None
for c in fin_clin.columns:
    vals = set(fin_clin[c].dropna().astype(str).str.replace(".0", "", regex=False))
    if len(vals & set(fin_raw["sid"].astype(str))) >= 50:
        id_col = c
        break
print("Matched ID column in File1:", id_col)
fin_clin["_sid_str"] = fin_clin[id_col].astype(str).str.replace(".0", "", regex=False)
fin_raw["_sid_str"] = fin_raw["sid"].astype(str)

# Merge extra columns not already in fin_raw
extra_cols = [c for c in fin_clin.columns if c not in fin_raw.columns and c != "_sid_str"]
fin_full = fin_raw.merge(fin_clin[["_sid_str"] + extra_cols], on="_sid_str", how="left").drop(columns=["_sid_str"])
fin_full.to_csv(os.path.join(PROC, "finland_venhma_full_clinical_merged.csv"), index=False)
print(f"Saved finland_venhma_full_clinical_merged.csv: {fin_full.shape}")

# Quick diagnostic of NEAT1 against every categorical & continuous covariate in Finland_VENHMA!
print("\n--- NEAT1 vs Technical & Clinical Covariates in Finland_VENHMA (n=74) ---")
for col in fin_full.columns:
    if col in ["sid", "NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "FTX", "HOXA10-AS",
               "HOXA9", "MEIS1", "MIR181A1HG", "LINC00649", "TP53", "BCL2", "MCL1", "CD14", "LYZ", "S100A8", "S100A9",
               "NEAT1_minus_NPM1", "Monocytic_Score", "MCL1_minus_BCL2"]:
        continue
    s = fin_full[col]
    n_nonnull = s.notna().sum()
    n_uniq = s.nunique(dropna=True)
    if n_nonnull < 30 or n_uniq < 2:
        continue
    if pd.api.types.is_numeric_dtype(s) and n_uniq > 5:
        ok = s.notna() & fin_full["NEAT1"].notna()
        r, p = stats.spearmanr(s[ok], fin_full.loc[ok, "NEAT1"])
        if p < 0.25 or any(k in col.lower() for k in ["age", "blast", "wbc", "batch", "os", "time", "mono"]):
            print(f"  [NUM] {col:35s} (n={ok.sum():2d}): rho={r:+.3f}, p={p:.4g}")
    elif n_uniq <= 8:
        groups = [g["NEAT1"].dropna().values for _, g in fin_full.groupby(col) if len(g["NEAT1"].dropna()) >= 3]
        if len(groups) >= 2:
            if len(groups) == 2:
                _, p = stats.mannwhitneyu(groups[0], groups[1])
            else:
                _, p = stats.kruskal(*groups)
            if p < 0.25 or any(k in col.lower() for k in ["batch", "enrich", "tp53", "npm1", "del", "sex", "disease", "eln", "fab", "type", "resp", "status", "source", "tissue"]):
                means = fin_full.groupby(col)["NEAT1"].agg(["count", "mean"]).to_dict("index")
                mstr = "; ".join(f"{k}(n={v['count']}):{v['mean']:.2f}" for k, v in means.items())
                print(f"  [CAT] {col:35s}: p={p:.4g} | {mstr}")

print("\n=== 3. CBFB-MYH11 HOXA10-AS CLINICAL & CO-MUTATION CHECK IN BEATAML2 ===")
bm_meta = pd.read_parquet(os.path.join(PROC, "beataml2_meta.parquet"))
bm_sig = pd.read_parquet(os.path.join(PROC, "beataml2_signaling.parquet"))
cbf = bm_meta[bm_meta["CBFB_MYH11"] == True].copy()
common_cbf = cbf.index.intersection(beat_expr.columns)
cbf = cbf.loc[common_cbf].copy()
for g in ["HOXA10-AS", "HOXA9", "HOXA10", "MEIS1", "MYH11", "CBFB", "FGD5-AS1", "SNHG12", "KIT", "NRAS", "KRAS", "FLT3"]:
    if g in beat_expr.index:
        cbf[g] = beat_expr.loc[g, common_cbf].values
for s_col in ["HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "PROGENy_MAPK", "SIG_LSC_Primitive", "SIG_Myeloid_Mature"]:
    if s_col in bm_sig.columns:
        cbf[s_col] = bm_sig.loc[common_cbf, s_col].values

print(f"BeatAML2 CBFB-MYH11 n={len(cbf)}; meta cols: {[c for c in cbf.columns if c not in ['HOXA10-AS','HOXA9']]}")
for col in ["HOXA9", "HOXA10", "MEIS1", "MYH11", "CBFB", "FGD5-AS1", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "SIG_LSC_Primitive", "SIG_Myeloid_Mature", "age", "BM_blast", "LSC17", "NPM1_mut", "FLT3_ITD", "KIT_mut", "NRAS_mut", "KRAS_mut"]:
    if col in cbf.columns:
        ok = cbf[col].notna() & cbf["HOXA10-AS"].notna()
        if ok.sum() >= 10:
            if pd.api.types.is_bool_dtype(cbf[col]) or cbf[col].nunique() == 2:
                vals = cbf.loc[ok, col].astype(int)
                if vals.nunique() == 2:
                    r, p = stats.pointbiserialr(vals, cbf.loc[ok, "HOXA10-AS"])
                    print(f"  HOXA10-AS vs {col:34s} (n={ok.sum():2d}, pos={vals.sum():2d}): r={r:+.3f}, p={p:.4g}")
            else:
                r, p = stats.spearmanr(cbf.loc[ok, col], cbf.loc[ok, "HOXA10-AS"])
                print(f"  HOXA10-AS vs {col:34s} (n={ok.sum():2d}): rho={r:+.3f}, p={p:.4g}")

print("\n=== 4. RUNX1-RUNX1T1 SC STATE TRAJECTORY SUMMARY ===")
cbf_sc = pd.read_csv(os.path.join(TAB, "10e_sc_cbf_state_dissection.csv"))
r1 = cbf_sc[(cbf_sc["subtype"] == "RUNX1_RUNX1T1") & (cbf_sc["n_cells"] >= 20) & (cbf_sc["diff_state"].notna())]
state_order = ["HSC_MPP", "LMPP", "MEP_MkP", "EoBasoMast", "GMP", "ProMono", "Monocyte", "Late_Erythroid"]
r1_sum = r1[r1["diff_state"].isin(state_order)].groupby("diff_state")[["n_cells", "mean_pt", "RUNX1", "RUNX1T1", "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "PROSER2-AS1"]].mean()
r1_sum = r1_sum.reindex([s for s in state_order if s in r1_sum.index])
print(r1_sum.round(3).to_string())
