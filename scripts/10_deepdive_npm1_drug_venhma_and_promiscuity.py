import warnings
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")
RES = Path("results/tables")
RES.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# PART A: Pan-Gene Promiscuity Audit (Why DHRS4-AS1/NNT-AS1/CKMT2-AS1 hit ALL drivers!)
# ---------------------------------------------------------------------------
def run_promiscuity_audit():
    print("=== PART A: Pan-Gene Promiscuity Audit in BeatAML2 (Specificity vs Global Hitchhikers) ===")
    bm_expr = pd.read_parquet(PROC / "beataml2_expr_log2cpm.parquet")
    biotype = pd.read_parquet(PROC / "gene_biotype_catalog.parquet").set_index("gene_symbol")
    coding_genes = [g for g in bm_expr.index if g in biotype.index and biotype.at[g, "broad_class"] == "protein_coding"]
    mat_cod = bm_expr.loc[coding_genes].to_numpy(dtype=np.float64)
    # Pre-rank all coding genes once (fast vectorized Spearman across 602 patients!)
    X_r = np.apply_along_axis(stats.rankdata, 1, mat_cod)
    X_rc = X_r - X_r.mean(axis=1, keepdims=True)
    X_norm = np.sqrt(np.sum(X_rc ** 2, axis=1))
    valid_c = X_norm > 1e-8

    test_ncrnas = [
        # Suspected global bulk hitchhikers (collapsed in SC)
        ("DHRS4-AS1", "Bulk_Trans_Collapsed_SC"),
        ("NNT-AS1", "Bulk_Trans_Collapsed_SC"),
        ("CKMT2-AS1", "Bulk_Trans_Collapsed_SC"),
        ("MCM3AP-AS1", "Bulk_Trans_Collapsed_SC"),
        ("OIP5-AS1", "Bulk_Trans_Collapsed_SC"),
        ("HCG18", "Bulk_Trans_Collapsed_SC"),
        ("FGD5-AS1", "Bulk_Trans_Collapsed_SC"),
        ("PROSER2-AS1", "Bulk_Trans_Collapsed_SC"),
        ("MAST4-AS1", "Bulk_Trans_Collapsed_SC"),
        # MYC/Ribosome 5'-TOP co-regulated (NPM1 Tier A)
        ("GAS5", "MYC_Ribosome_5TOP"),
        ("ZFAS1", "MYC_Ribosome_5TOP"),
        ("SNHG6", "MYC_Ribosome_5TOP"),
        ("SNHG8", "MYC_Ribosome_5TOP"),
        ("DANCR", "MYC_Ribosome_5TOP"),
        # State/Stress or RUNX1-RUNX1T1 SC-validated
        ("NEAT1", "SC_Validated_State_Axis"),
        ("MALAT1", "SC_Validated_State_Axis"),
        ("FTX", "SC_Validated_RUNX1"),
        ("MIR181A1HG", "SC_Validated_RUNX1"),
        ("ENTPD1-AS1", "SC_Validated_RUNX1"),
        ("KCNQ1OT1", "SC_Validated_RUNX1"),
        # True cis-locus benchmarks
        ("HOXA-AS3", "Cis_Locus_Benchmark"),
        ("HOXA-AS2", "Cis_Locus_Benchmark"),
        ("HOXA10-AS", "Cis_Locus_Benchmark"),
        ("HOTAIRM1", "Cis_Locus_Benchmark"),
        ("HOTTIP", "Cis_Locus_Benchmark"),
        ("MEIS1-AS3", "Cis_Locus_Benchmark"),
        ("PAN3-AS1", "Cis_Locus_Benchmark"),
        ("LINC00649", "Cis_Locus_21q22_RUNX1"),
    ]

    rows = []
    for g, grp_lbl in test_ncrnas:
        if g not in bm_expr.index:
            continue
        y = stats.rankdata(bm_expr.loc[g].to_numpy(dtype=np.float64))
        yc = y - y.mean()
        yn = np.sqrt(np.sum(yc ** 2))
        r = np.zeros(len(coding_genes))
        r[valid_c] = (X_rc[valid_c] @ yc) / (X_norm[valid_c] * yn)
        abs_r = np.abs(r)
        rows.append({
            "ncRNA": g,
            "category": grp_lbl,
            "n_coding_tested": len(coding_genes),
            "pct_coding_r_ge_03": 100.0 * np.mean(abs_r >= 0.3),
            "pct_coding_r_ge_04": 100.0 * np.mean(abs_r >= 0.4),
            "pct_coding_r_ge_05": 100.0 * np.mean(abs_r >= 0.5),
            "n_coding_r_ge_04": int(np.sum(abs_r >= 0.4)),
            "median_abs_rho": float(np.median(abs_r)),
            "q95_abs_rho": float(np.percentile(abs_r, 95)),
        })
    df_p = pd.DataFrame(rows).sort_values("pct_coding_r_ge_04", ascending=False)
    df_p.to_csv(RES / "11a_ncrna_pangene_promiscuity_audit.csv", index=False)
    print(df_p[["ncRNA", "category", "pct_coding_r_ge_03", "pct_coding_r_ge_04", "n_coding_r_ge_04", "median_abs_rho"]].round(2).to_string(index=False))


# ---------------------------------------------------------------------------
# PART B: BeatAML 2.0 Ex Vivo Drug Sensitivity (NPM1-mut, CBFB-MYH11, TP53-mut)
# ---------------------------------------------------------------------------
def run_beataml_drug_screen():
    print("\n=== PART B: BeatAML 2.0 Ex Vivo Drug Sensitivity Screen (120+ Drugs) ===")
    bm_expr = pd.read_parquet(PROC / "beataml2_expr_log2cpm.parquet")
    bm_meta = pd.read_parquet(PROC / "beataml2_meta.parquet").drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
    bm_sig = pd.read_parquet(PROC / "beataml2_signaling.parquet")

    drug_path = BASE / "BeatAML2" / "非测序数据" / "EZH2项目归档_20261030" / "data" / "BeatAML2" / "beataml_probit_curve_fits_v4_dbgap.txt"
    dr = pd.read_csv(drug_path, sep="\t")
    dr = dr[dr["dbgap_rnaseq_sample"].isin(bm_meta.index) & dr["auc"].notna()].copy()
    # Pivot sample x inhibitor (median AUC if duplicate)
    auc_mat = dr.pivot_table(index="dbgap_rnaseq_sample", columns="inhibitor", values="auc", aggfunc="median")
    print(f"BeatAML2 paired RNA-seq x Drug AUC matrix: {auc_mat.shape}")

    # Load drug family mapping
    fam_df = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "EZH2项目归档_20261030" / "data" / "BeatAML2" / "beataml_drug_families.xlsx")
    # Build inhibitor -> family map
    fam_map = {}
    if "synonym" in fam_df.columns and "family" in fam_df.columns:
        for _, row in fam_df.dropna().iterrows():
            fam_map[str(row["synonym"]).strip()] = str(row["family"]).strip()

    # Construct composite features per sample
    def zscore(s): return (s - s.mean()) / (s.std() + 1e-8)
    feat_df = pd.DataFrame(index=bm_meta.index)
    for g in ["NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "HOXA10-AS", "HOXA9", "MEIS1", "MYH11", "CBFB", "TP53", "RUNX1", "RUNX1T1", "FTX", "MIR181A1HG", "LINC00649", "BCL2", "MCL1", "MAST4-AS1", "DHRS4-AS1"]:
        if g in bm_expr.index:
            feat_df[g] = bm_expr.loc[g, bm_meta.index].values
    feat_df["NEAT1_minus_NPM1"] = zscore(feat_df["NEAT1"]) - zscore(feat_df["NPM1"])
    feat_df["NEAT1_minus_Ribosome"] = zscore(feat_df["NEAT1"]) - zscore(bm_sig.loc[bm_meta.index, "SIG_Ribosome_Nucleolar"])
    for sc in ["HALLMARK_MYC_TARGETS_V1", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "PROGENy_TGFb", "PROGENy_MAPK", "PROGENy_PI3K", "SIG_HOXA_MEIS1", "SIG_LSC_Primitive", "SIG_Myeloid_Mature"]:
        if sc in bm_sig.columns:
            feat_df[sc] = bm_sig.loc[bm_meta.index, sc].values

    screen_specs = [
        ("NPM1_mut", ["NEAT1", "NPM1", "NEAT1_minus_NPM1", "GAS5", "ZFAS1", "SNHG6", "MALAT1", "SIG_Myeloid_Mature", "SIG_LSC_Primitive"], 25),
        ("CBFB_MYH11", ["HOXA10-AS", "SIG_HOXA_MEIS1", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "MYH11", "CBFB", "NEAT1"], 12),
        ("TP53_mut", ["TP53", "SIG_Myeloid_Mature", "PROGENy_PI3K", "NEAT1", "MAST4-AS1"], 15),
    ]

    all_rows = []
    for st, feats, min_n in screen_specs:
        sub_s = [s for s in bm_meta.index[bm_meta[st] == 1] if s in auc_mat.index]
        print(f"\n--- BeatAML2 Drug Screen inside {st} (n_paired={len(sub_s)}) ---")
        for ft in feats:
            if ft not in feat_df.columns:
                continue
            x_all = feat_df.loc[sub_s, ft]
            ft_rows = []
            for drug in auc_mat.columns:
                y_all = auc_mat.loc[sub_s, drug]
                ok = x_all.notna() & y_all.notna()
                if ok.sum() < min_n:
                    continue
                rho, p = stats.spearmanr(x_all[ok], y_all[ok])
                ft_rows.append({
                    "subtype": st, "feature": ft, "inhibitor": drug,
                    "drug_family": fam_map.get(drug, ""),
                    "n": int(ok.sum()), "rho_auc": float(rho), "p_value": float(p),
                    # Note: positive rho_auc = higher AUC = MORE RESISTANT; negative rho_auc = MORE SENSITIVE!
                    "direction": "Resistant (Higher AUC)" if rho > 0 else "Sensitive (Lower AUC)",
                })
            if not ft_rows:
                continue
            df_ft = pd.DataFrame(ft_rows)
            df_ft["fdr"] = multipletests(df_ft["p_value"], method="fdr_bh")[1]
            all_rows.append(df_ft)

            # Print highlight drugs (Venetoclax + top resistant/sensitive)
            if ft in ["NEAT1", "NPM1", "NEAT1_minus_NPM1", "GAS5", "HOXA10-AS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "MYH11", "SIG_Myeloid_Mature"]:
                ven = df_ft[df_ft["inhibitor"].str.contains("Venetoclax|Azacitidine|Cytarabine", case=False)]
                top5 = df_ft.sort_values("p_value").head(6)
                print(f"  [{ft}] n_fdr05={(df_ft['fdr']<0.05).sum()}, n_p05={(df_ft['p_value']<0.05).sum()}")
                if len(ven) > 0:
                    print("    Key AML drugs:", ven[["inhibitor", "n", "rho_auc", "p_value", "fdr"]].round(4).to_dict(orient="records"))
                print("    Top 6 drugs:", top5[["inhibitor", "n", "rho_auc", "p_value", "fdr"]].round(4).to_dict(orient="records"))

    df_all = pd.concat(all_rows, ignore_index=True)
    df_all.to_csv(RES / "11b_beataml2_exvivo_drug_associations.csv", index=False)


# ---------------------------------------------------------------------------
# PART C: Real-World Clinical Venetoclax + HMA Validation (Finland_VENHMA, n=74 RNA-seq!)
# ---------------------------------------------------------------------------
def run_finland_venhma_validation():
    print("\n=== PART C: Real-World Clinical Venetoclax + HMA Validation (Finland_VENHMA, n=74 RNA-seq) ===")
    fv_clin = pd.read_excel(BASE / "Finland_VENHMA" / "非测序数据" / "File1_Cohort_annotation_113pts.xlsx")
    fv_exp = pd.read_excel(BASE / "Finland_VENHMA" / "测序数据" / "File2_Log2CPM_filteredgenes_74pts.xlsx")
    gene_col = fv_exp.columns[0]
    fv_exp = fv_exp.dropna(subset=[gene_col]).drop_duplicates(gene_col).set_index(gene_col)
    fv_exp.columns = [str(c).strip() for c in fv_exp.columns]
    fv_clin["sid"] = fv_clin["Study_subject"].astype(str).str.strip()
    fv_m = fv_clin[fv_clin["sid"].isin(fv_exp.columns)].copy().set_index("sid")
    fv_exp = fv_exp[fv_m.index]
    print(f"Finland_VENHMA matched RNA-seq patients: n={len(fv_m)} | Response_group: {fv_m['Response_group'].value_counts().to_dict()} | NPM1 Yes={(fv_m['NPM1']=='Yes').sum()}, TP53 Yes={(fv_m['TP53']=='Yes').sum()}")

    # Check whether index is Ensembl IDs or Gene Symbols!
    idx_sample = str(fv_exp.index[0])
    print("  VENHMA gene ID sample:", fv_exp.index[:5].tolist())
    if idx_sample.startswith("ENSG"):
        hgnc = pd.read_parquet(PROC / "hgnc_reference.parquet")
        tcga_gm = pd.read_parquet(PROC / "tcga_laml_gene_meta.parquet")
        e2s = {}
        for df_s, kc, vc in [(tcga_gm, "ensembl_clean", "gene_name"), (hgnc, "ensembl_gene_id", "symbol")]:
            sub = df_s[[kc, vc]].dropna()
            for k, v in zip(sub[kc].astype(str), sub[vc].astype(str)):
                e2s[k] = v
        syms = pd.Series(fv_exp.index.astype(str)).str.replace(r"\.\d+$", "", regex=True).map(e2s)
        valid = syms.notna()
        fv_exp = fv_exp.loc[valid.values].copy()
        fv_exp.index = syms[valid].values
        fv_exp = fv_exp[~fv_exp.index.duplicated(keep="first")]
        print("  Mapped Ensembl -> Symbols:", fv_exp.shape)

    key_g = ["NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "BCL2", "MCL1", "HOXA9", "HOXA10-AS", "MEIS1", "CD14", "LYZ", "S100A8", "S100A9", "CD34", "TP53"]
    avail = [g for g in key_g if g in fv_exp.index]
    print("  Available key genes in VENHMA:", avail)

    # Compute features
    feat = fv_exp.loc[avail].T.copy()
    if "NEAT1" in feat.columns and "NPM1" in feat.columns:
        feat["NEAT1_minus_NPM1"] = (feat["NEAT1"] - feat["NEAT1"].mean()) / feat["NEAT1"].std() - (feat["NPM1"] - feat["NPM1"].mean()) / feat["NPM1"].std()
    if all(g in feat.columns for g in ["CD14", "LYZ", "S100A8", "S100A9"]):
        feat["Monocytic_Score"] = feat[["CD14", "LYZ", "S100A8", "S100A9"]].apply(lambda s: (s - s.mean()) / s.std()).mean(axis=1)
    if "BCL2" in feat.columns and "MCL1" in feat.columns:
        feat["MCL1_minus_BCL2"] = (feat["MCL1"] - feat["MCL1"].mean()) / feat["MCL1"].std() - (feat["BCL2"] - feat["BCL2"].mean()) / feat["BCL2"].std()

    # Export clean table for R Cox/KM as well!
    out_vh = fv_m[["Best_response_VEN/HMA", "Response_group", "status", "OS_time_months", "NPM1", "TP53", "FLT3_itd", "DNMT3A", "IDH1", "IDH2", "del_17p", "blasts_bm_scr"]].rename(columns={"NPM1": "NPM1_mut_flag", "TP53": "TP53_mut_flag"}).join(feat)
    out_vh.reset_index().to_csv(PROC / "finland_venhma_analysis.csv", index=False)

    # Compare Responder vs Refractory (and Ex_vivo_VEN_res!)
    res_rows = []
    for subset_name, mask in [
        ("All_VENHMA_Treated", fv_m["Response_group"].isin(["responder", "refractory"])),
        ("All_Incl_ExVivoRes", fv_m["Response_group"].isin(["responder", "refractory", "Ex_vivo_VEN_res"])),
        ("NPM1_mut_VENHMA", (fv_m["NPM1"] == "Yes") & fv_m["Response_group"].isin(["responder", "refractory", "Ex_vivo_VEN_res"])),
    ]:
        sub_m = fv_m.loc[mask]
        is_res = (~(sub_m["Response_group"] == "responder")).astype(int)  # 1 = Refractory/Resistant, 0 = Responder
        if is_res.sum() < 2 or (is_res == 0).sum() < 2:
            continue
        for ft in feat.columns:
            v_res = feat.loc[sub_m.index[is_res == 1], ft].dropna()
            v_rsp = feat.loc[sub_m.index[is_res == 0], ft].dropna()
            if len(v_res) < 2 or len(v_rsp) < 2:
                continue
            u, p = stats.mannwhitneyu(v_res, v_rsp, alternative="two-sided")
            auc = u / (len(v_res) * len(v_rsp))  # >0.5 means higher in Resistant/Refractory
            res_rows.append({
                "subset": subset_name, "feature": ft,
                "n_resistant": len(v_res), "n_responder": len(v_rsp),
                "med_resistant": float(v_res.median()), "med_responder": float(v_rsp.median()),
                "delta": float(v_res.median() - v_rsp.median()),
                "auc_resistance": float(auc), "mw_p": float(p),
            })
    df_vh = pd.DataFrame(res_rows)
    df_vh.to_csv(RES / "11c_finland_venhma_clinical_response.csv", index=False)
    print("\nFinland VEN+HMA Resistance vs Response (All Treated & NPM1-mut):")
    print(df_vh[df_vh["feature"].isin(["NEAT1", "NPM1", "NEAT1_minus_NPM1", "GAS5", "ZFAS1", "SNHG6", "MALAT1", "Monocytic_Score", "MCL1_minus_BCL2", "BCL2", "MCL1"])].sort_values(["subset", "mw_p"]).round(4).to_string(index=False))


# ---------------------------------------------------------------------------
# PART D: FIMM AML Independent Ex Vivo Drug Validation (515 drugs sDSS!)
# ---------------------------------------------------------------------------
def run_fimm_drug_validation():
    print("\n=== PART D: FIMM AML Independent Ex Vivo Drug Validation (Malani 2022, sDSS) ===")
    zpath = BASE / "FIMM_AML_Malani2022" / "测序数据" / "FIMM_AML_Zenodo7274740_RNAseq.zip"
    with zipfile.ZipFile(zpath) as zf:
        names = zf.namelist()
        print("  FIMM RNAseq zip contents:", names[:10])
        # Find CPM / counts file
        target_f = [n for n in names if ("cpm" in n.lower() or "count" in n.lower()) and n.endswith((".txt", ".tsv", ".csv")) and not n.startswith("__MACOSX")]
        if not target_f:
            print("  No tabular CPM/count file found in FIMM zip; skipping.")
            return
        # Prefer CPM
        cpm_f = [n for n in target_f if "cpm" in n.lower()]
        use_f = cpm_f[0] if cpm_f else target_f[0]
        print("  Reading FIMM RNA-seq:", use_f)
        with zf.open(use_f) as fh:
            sep = "," if use_f.endswith(".csv") else "\t"
            fimm_exp = pd.read_csv(fh, sep=sep)
    print("  FIMM exp shape:", fimm_exp.shape, "cols[:6]:", list(fimm_exp.columns[:6]))

    # Identify gene symbol column
    sym_col = None
    for c in fimm_exp.columns[:4]:
        if any(k in str(c).lower() for k in ["symbol", "name", "gene", "hgnc"]):
            sym_col = c
            if "symbol" in str(c).lower() or "name" in str(c).lower():
                break
    if sym_col is None:
        sym_col = fimm_exp.columns[0]
    sample_cols = [c for c in fimm_exp.columns if c not in fimm_exp.columns[:2] or str(c).startswith(("FHRB", "AML", "Sample"))]
    # Keep numeric sample columns
    num_cols = [c for c in fimm_exp.columns if c != sym_col and pd.api.types.is_numeric_dtype(fimm_exp[c])]
    fimm_exp = fimm_exp.dropna(subset=[sym_col]).drop_duplicates(sym_col).set_index(sym_col)[num_cols]
    # Check if raw counts or CPM or log2CPM
    mx = float(np.nanmax(fimm_exp.iloc[:50, :10].values))
    if mx > 50:
        fimm_exp = np.log2(fimm_exp.clip(lower=0) + 1.0)

    # Load sDSS drug response (higher sDSS = MORE SENSITIVE!)
    sdss = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx")
    print("  FIMM sDSS shape:", sdss.shape, "cols[:8]:", list(sdss.columns[:8]))
    drug_col = [c for c in sdss.columns if "drug" in str(c).lower() or "name" in str(c).lower() or "chemical" in str(c).lower()][0]
    sdss = sdss.dropna(subset=[drug_col]).drop_duplicates(drug_col).set_index(drug_col)
    common_s = [s for s in fimm_exp.columns if s in sdss.columns]
    print(f"  FIMM paired RNA-seq x sDSS samples: {len(common_s)}")
    if len(common_s) < 20:
        return

    # Load clinical for NPM1 status if present
    f_ann = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_0_Common_sample_annotation_252S.xlsx")
    f_clin = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_1.1_Clinical_summary_186_Patients.xlsx")
    # Correlate NEAT1, NPM1, NEAT1_minus_NPM1, GAS5, HOXA10-AS with Venetoclax & key drugs across ALL FIMM AML samples
    feats = {}
    for g in ["NEAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "MALAT1", "HOXA10-AS", "HOXA9"]:
        if g in fimm_exp.index:
            feats[g] = fimm_exp.loc[g, common_s].astype(float)
    if "NEAT1" in feats and "NPM1" in feats:
        feats["NEAT1_minus_NPM1"] = (feats["NEAT1"] - feats["NEAT1"].mean()) / feats["NEAT1"].std() - (feats["NPM1"] - feats["NPM1"].mean()) / feats["NPM1"].std()

    rows = []
    for fname, x in feats.items():
        for drug in sdss.index:
            y = pd.to_numeric(sdss.loc[drug, common_s], errors="coerce")
            ok = x.notna() & y.notna()
            if ok.sum() < 25:
                continue
            rho, p = stats.spearmanr(x[ok], y[ok])
            # Note: in FIMM sDSS, NEGATIVE rho_sDSS = MORE RESISTANT (matches POSITIVE rho_AUC in BeatAML2!)
            rows.append({
                "feature": fname, "drug": str(drug), "n": int(ok.sum()),
                "rho_sDSS": float(rho), "p_value": float(p),
                "direction": "Sensitive (Higher sDSS)" if rho > 0 else "Resistant (Lower sDSS)",
            })
    df_fimm = pd.DataFrame(rows)
    for fn, idx in df_fimm.groupby("feature").groups.items():
        df_fimm.loc[idx, "fdr"] = multipletests(df_fimm.loc[idx, "p_value"], method="fdr_bh")[1]
    df_fimm.to_csv(RES / "11d_fimm_aml_exvivo_drug_validation.csv", index=False)

    print("\nFIMM AML Replication for Venetoclax / Azacitidine / Cytarabine / Trametinib / Selumetinib:")
    key_drugs = df_fimm[df_fimm["drug"].str.contains("Venetoclax|Navitoclax|Azacitidine|Cytarabine|Trametinib|Selumetinib|Idarubicin|Daunorubicin", case=False)]
    print(key_drugs[key_drugs["feature"].isin(["NEAT1", "NPM1", "NEAT1_minus_NPM1", "GAS5", "HOXA10-AS"])].sort_values(["feature", "p_value"]).head(25).round(4).to_string(index=False))


if __name__ == "__main__":
    if not (RES / "11a_ncrna_pangene_promiscuity_audit.csv").exists():
        run_promiscuity_audit()
    if not (RES / "11b_beataml2_exvivo_drug_associations.csv").exists():
        run_beataml_drug_screen()
    run_finland_venhma_validation()
    run_fimm_drug_validation()
    print("\n=== MODULE 2 (PROMISCUITY + BEATAML2 DRUG + VENHMA + FIMM) COMPLETE ===")
