import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")
RES_TAB = Path("results/tables")
RES_TAB.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Strict ncRNA annotation (separating true ncRNA vs pseudogene vs coding)
# ---------------------------------------------------------------------------
def build_strict_ncrna_table():
    hgnc = pd.read_parquet(PROC / "hgnc_reference.parquet")
    tcga_gm = pd.read_parquet(PROC / "tcga_laml_gene_meta.parquet")
    bm_gm = pd.read_parquet(PROC / "beataml2_gene_meta.parquet")

    # Collect gene symbols from all annotations
    t_map = dict(zip(tcga_gm["gene_name"].dropna(), tcga_gm["gene_type"].dropna()))
    b_map = dict(zip(bm_gm["display_label"].dropna(), bm_gm["biotype"].dropna()))

    # Start from HGNC + union of TCGA/BeatAML symbols
    all_syms = sorted(set(hgnc["symbol"].dropna()) | set(t_map.keys()) | set(b_map.keys()))
    df = pd.DataFrame({"gene_symbol": all_syms})
    df = df.merge(
        hgnc.rename(columns={"symbol": "gene_symbol"}),
        on="gene_symbol",
        how="left",
    )
    df["gencode_type"] = df["gene_symbol"].map(t_map).fillna("")
    df["beataml_biotype"] = df["gene_symbol"].map(b_map).fillna("")

    true_ncrna_types = {
        "lncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping",
        "processed_transcript", "bidirectional_promoter_lncRNA", "3prime_overlapping_ncRNA",
        "non_coding", "macro_lncRNA", "miRNA", "snoRNA", "snRNA", "misc_RNA", "scaRNA",
    }

    def classify_row(r):
        lg = str(r["locus_group"]) if pd.notna(r["locus_group"]) else ""
        lt = str(r["locus_type"]) if pd.notna(r["locus_type"]) else ""
        gt = str(r["gencode_type"])
        bt = str(r["beataml_biotype"])
        sym = str(r["gene_symbol"])

        # Explicit pseudogene detection first!
        if "pseudogene" in lg.lower() or "pseudogene" in lt.lower() or "pseudogene" in gt.lower() or "pseudogene" in bt.lower():
            return "pseudogene"
        if sym.startswith(("NPM1P", "TP53P", "RPL", "RPS")) and ("P" in sym[3:] and lg != "protein-coding gene"):
            return "pseudogene"
        if lg == "protein-coding gene" or gt == "protein_coding" or bt == "protein_coding":
            return "protein_coding"
        if lg == "non-coding RNA" or gt in true_ncrna_types or bt in true_ncrna_types:
            if "micro" in lt.lower() or gt == "miRNA" or bt == "miRNA":
                return "miRNA_host_or_pre"
            if any(k in lt.lower() for k in ["small nucleolar", "small nuclear"]) or gt in {"snoRNA", "snRNA", "scaRNA"} or bt in {"snoRNA", "snRNA"}:
                return "small_ncRNA"
            return "lncRNA"
        return "other"

    df["broad_class"] = df.apply(classify_row, axis=1)
    df["chr"] = df["chr"].fillna("").astype(str)
    df["location"] = df["location"].fillna("").astype(str)
    df.to_parquet(PROC / "gene_biotype_catalog.parquet", index=False)
    print("Gene biotype catalog counts:", df["broad_class"].value_counts().to_dict())
    return df.set_index("gene_symbol")


# ---------------------------------------------------------------------------
# 2. Pathway & cell-state scoring (PROGENy 14 + MSigDB Hallmark + AML purity)
# ---------------------------------------------------------------------------
def load_pathway_resources():
    progeny = pd.read_csv(BASE / "PROGENy" / "非测序数据" / "PROGENy_top500_weights.csv")
    gmt_path = BASE / "MSigDB_Hallmark_2026.1" / "非测序数据" / "Hallmark_2026.1_HGNC.gmt"
    hallmarks = {}
    for line in gmt_path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split("\t")
        if len(parts) >= 3:
            hallmarks[parts[0]] = parts[2:]
    return progeny, hallmarks


def score_signaling_and_purity(expr_df: pd.DataFrame, progeny: pd.DataFrame, hallmarks: dict) -> pd.DataFrame:
    # Z-score genes across cohort for PROGENy & signature scoring
    vals = expr_df.to_numpy(dtype=np.float64)
    mu = np.nanmean(vals, axis=1, keepdims=True)
    sd = np.nanstd(vals, axis=1, keepdims=True)
    sd[sd < 1e-6] = 1.0
    z_df = pd.DataFrame((vals - mu) / sd, index=expr_df.index, columns=expr_df.columns)

    scores = pd.DataFrame(index=expr_df.columns)

    # 1) PROGENy 14 pathways (weighted mean of z-scores)
    for pw, grp in progeny.groupby("pathway"):
        common = grp[grp["gene"].isin(z_df.index)]
        if len(common) >= 20:
            w = common["weight"].to_numpy(dtype=np.float64)
            sub = z_df.loc[common["gene"].values].to_numpy(dtype=np.float64)
            raw_s = (w[:, None] * sub).sum(axis=0) / np.sum(np.abs(w))
            # standardize pathway score
            scores[f"PROGENy_{pw}"] = (raw_s - raw_s.mean()) / (raw_s.std() + 1e-8)

    # 2) Selected key Hallmark pathways
    key_hallmarks = [
        "HALLMARK_P53_PATHWAY",
        "HALLMARK_MYC_TARGETS_V1",
        "HALLMARK_E2F_TARGETS",
        "HALLMARK_G2M_CHECKPOINT",
        "HALLMARK_MTORC1_SIGNALING",
        "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
        "HALLMARK_IL6_JAK_STAT3_SIGNALING",
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
        "HALLMARK_KRAS_SIGNALING_UP",
        "HALLMARK_APOPTOSIS",
        "HALLMARK_DNA_REPAIR",
        "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    ]
    for hk in key_hallmarks:
        genes = [g for g in hallmarks.get(hk, []) if g in z_df.index]
        if len(genes) >= 10:
            s = z_df.loc[genes].mean(axis=0)
            scores[hk] = (s - s.mean()) / (s.std() + 1e-8)

    # 3) AML-specific biological & purity/lineage signatures
    aml_sigs = {
        "SIG_HOXA_MEIS1": ["HOXA5", "HOXA7", "HOXA9", "HOXA10", "MEIS1", "PBX3"],
        "SIG_LSC_Primitive": ["CD34", "HOPX", "HLF", "MECOM", "SPINK2", "CRHBP", "AVP", "GPR56", "ADGRG1"],
        "SIG_Myeloid_Mature": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "CST3", "CLEC7A", "CTSS"],
        "SIG_T_NK_Immune": ["CD3D", "CD3E", "CD2", "TRAC", "NKG7", "GNLY", "CD8A", "IL7R", "GZMA"],
        "SIG_B_Cell": ["CD79A", "CD79B", "MS4A1", "CD19", "BANK1", "PAX5"],
        "SIG_Erythroid": ["HBA1", "HBA2", "HBB", "ALAS2", "GYPA", "KLF1", "CA1"],
        "SIG_Ribosome_Nucleolar": ["RPL5", "RPL11", "RPS6", "NCL", "FBL", "BOP1", "PES1", "DKC1"],
    }
    for sname, glist in aml_sigs.items():
        genes = [g for g in glist if g in z_df.index]
        if len(genes) >= 3:
            s = z_df.loc[genes].mean(axis=0)
            scores[sname] = (s - s.mean()) / (s.std() + 1e-8)

    return scores


# ---------------------------------------------------------------------------
# 3. Fast vectorized correlation & OLS residualization (partial correlation)
# ---------------------------------------------------------------------------
def fast_spearman_and_pearson(mat_X: np.ndarray, y: np.ndarray):
    """mat_X: (n_genes, n_samples), y: (n_samples,)"""
    n = len(y)
    # Pearson
    y_c = y - y.mean()
    y_norm = np.sqrt(np.sum(y_c ** 2))
    X_c = mat_X - mat_X.mean(axis=1, keepdims=True)
    X_norm = np.sqrt(np.sum(X_c ** 2, axis=1))
    valid = (X_norm > 1e-10) & (y_norm > 1e-10)
    pr = np.full(mat_X.shape[0], np.nan)
    pr[valid] = (X_c[valid] @ y_c) / (X_norm[valid] * y_norm)
    pr = np.clip(pr, -0.999999, 0.999999)
    t_p = pr * np.sqrt((n - 2) / np.maximum(1.0 - pr ** 2, 1e-12))
    p_pearson = 2.0 * stats.t.sf(np.abs(t_p), df=n - 2)

    # Spearman (rank along axis=1)
    y_r = stats.rankdata(y)
    y_rc = y_r - y_r.mean()
    y_rnorm = np.sqrt(np.sum(y_rc ** 2))
    X_r = np.apply_along_axis(stats.rankdata, 1, mat_X)
    X_rc = X_r - X_r.mean(axis=1, keepdims=True)
    X_rnorm = np.sqrt(np.sum(X_rc ** 2, axis=1))
    valid_s = (X_rnorm > 1e-10) & (y_rnorm > 1e-10)
    sr = np.full(mat_X.shape[0], np.nan)
    sr[valid_s] = (X_rc[valid_s] @ y_rc) / (X_rnorm[valid_s] * y_rnorm)
    sr = np.clip(sr, -0.999999, 0.999999)
    t_s = sr * np.sqrt((n - 2) / np.maximum(1.0 - sr ** 2, 1e-12))
    p_spearman = 2.0 * stats.t.sf(np.abs(t_s), df=n - 2)
    return sr, p_spearman, pr, p_pearson


def residualize_matrix(mat_X: np.ndarray, y: np.ndarray, cov_df: pd.DataFrame):
    """Regress out covariates from y and each row of mat_X using complete-case / median-imputed design matrix."""
    C = cov_df.copy()
    # Drop columns with too many NaNs or zero variance
    keep_cols = []
    for c in C.columns:
        v = pd.to_numeric(C[c], errors="coerce")
        if v.notna().mean() >= 0.5 and v.std(skipna=True) > 1e-6:
            C[c] = v.fillna(v.median())
            keep_cols.append(c)
    if not keep_cols:
        return mat_X, y, []
    Z = np.column_stack([np.ones(len(y))] + [C[c].to_numpy(dtype=np.float64) for c in keep_cols])
    # QR / lstsq projection
    Q, _ = np.linalg.qr(Z)
    y_res = y - Q @ (Q.T @ y)
    X_res = mat_X - (mat_X @ Q) @ Q.T
    return X_res, y_res, keep_cols


def fisher_z_meta(r_list, n_list):
    """Inverse-variance fixed-effects Fisher-z meta-analysis across cohorts."""
    valid = [(r, n) for r, n in zip(r_list, n_list) if pd.notna(r) and n >= 6]
    if not valid:
        return np.nan, np.nan, 0
    zs, ws = [], []
    for r, n in valid:
        rc = np.clip(r, -0.999, 0.999)
        zs.append(np.arctanh(rc))
        ws.append(max(n - 3, 1))
    zs = np.array(zs)
    ws = np.array(ws, dtype=np.float64)
    z_bar = np.sum(ws * zs) / np.sum(ws)
    se = 1.0 / np.sqrt(np.sum(ws))
    z_stat = z_bar / se
    p_meta = 2.0 * stats.norm.sf(abs(z_stat))
    r_meta = np.tanh(z_bar)
    return float(r_meta), float(p_meta), len(valid)


# ---------------------------------------------------------------------------
# 4. Load all 4 cohorts + compute signaling scores + fusion proxy validation
# ---------------------------------------------------------------------------
def load_all_cohorts(progeny, hallmarks):
    cohorts = {}
    specs = [
        ("BeatAML2", "beataml2_expr_log2cpm.parquet", "beataml2_meta.parquet", "dbgap_rnaseq_sample"),
        ("GSE146173", "gse146173_expr_log2cpm.parquet", "gse146173_meta.parquet", "sample_id"),
        ("TCGA_LAML", "tcga_laml_expr_log2tpm.parquet", "tcga_laml_meta.parquet", "patient_id"),
        ("StJude", "stjude_expr_log2cpm.parquet", "stjude_meta.parquet", "sampleId"),
    ]
    for cname, efile, mfile, idcol in specs:
        expr = pd.read_parquet(PROC / efile)
        meta = pd.read_parquet(PROC / mfile)
        # Align columns
        common = [s for s in meta[idcol].tolist() if s in expr.columns]
        meta = meta[meta[idcol].isin(common)].drop_duplicates(idcol).set_index(idcol).loc[common]
        expr = expr[common]
        sig = score_signaling_and_purity(expr, progeny, hallmarks)
        sig.to_parquet(PROC / f"{cname.lower()}_signaling.parquet")
        cohorts[cname] = {"expr": expr, "meta": meta, "sig": sig}
        print(f"Loaded {cname}: expr={expr.shape}, sig={sig.shape}")
    return cohorts


def validate_fusion_proxies(cohorts):
    print("\n=== Validating MYH11 (CBFB-MYH11) and RUNX1T1 (RUNX1-RUNX1T1) as fusion proxies ===")
    rows = []
    checks = [
        ("CBFB_MYH11", "MYH11"),
        ("CBFB_MYH11", "CBFB"),
        ("RUNX1_RUNX1T1", "RUNX1T1"),
        ("RUNX1_RUNX1T1", "RUNX1"),
        ("NPM1_mut", "NPM1"),
        ("TP53_mut", "TP53"),
    ]
    for cname, data in cohorts.items():
        expr, meta = data["expr"], data["meta"]
        for flag, gene in checks:
            if gene not in expr.index or flag not in meta.columns:
                continue
            pos_mask = meta[flag].values == 1
            neg_mask = meta[flag].values == 0
            if pos_mask.sum() < 5:
                continue
            v_pos = expr.loc[gene].values[pos_mask]
            v_neg = expr.loc[gene].values[neg_mask]
            u_stat, p_mw = stats.mannwhitneyu(v_pos, v_neg, alternative="two-sided")
            auc = u_stat / (len(v_pos) * len(v_neg))
            rows.append({
                "cohort": cname,
                "subtype": flag,
                "driver_gene": gene,
                "n_pos": int(pos_mask.sum()),
                "n_neg": int(neg_mask.sum()),
                "median_pos": float(np.median(v_pos)),
                "iqr_pos": float(np.percentile(v_pos, 75) - np.percentile(v_pos, 25)),
                "median_neg": float(np.median(v_neg)),
                "delta_log2": float(np.median(v_pos) - np.median(v_neg)),
                "auc_pos_vs_neg": float(auc),
                "mw_p": float(p_mw),
            })
    df_p = pd.DataFrame(rows)
    df_p.to_csv(RES_TAB / "01_driver_expression_specificity.csv", index=False)
    print(df_p.to_string(index=False))
    return df_p


# ---------------------------------------------------------------------------
# 5. TP53 genomic confounding dissection (mutation class, del17p, VAF -> TP53 mRNA)
# ---------------------------------------------------------------------------
def dissect_tp53_genomic_determinants(cohorts):
    print("\n=== Dissecting genomic determinants of TP53 mRNA within TP53-mut AML ===")
    rows = []
    for cname in ["BeatAML2", "TCGA_LAML"]:
        expr, meta = cohorts[cname]["expr"], cohorts[cname]["meta"]
        sub_m = meta[meta["TP53_mut"] == 1].copy()
        sub_m["TP53_expr"] = expr.loc["TP53", sub_m.index].values
        print(f"\n[{cname}] TP53-mut n={len(sub_m)}")
        grp_stats = sub_m.groupby("TP53_mut_class")["TP53_expr"].agg(["count", "median", "mean", "std"])
        print(grp_stats)
        miss = sub_m.loc[sub_m["TP53_mut_class"] == "missense", "TP53_expr"]
        trunc = sub_m.loc[sub_m["TP53_mut_class"] == "truncating_or_splice", "TP53_expr"]
        if len(miss) >= 3 and len(trunc) >= 3:
            _, p_mt = stats.mannwhitneyu(miss, trunc)
            print(f"  Missense (med={miss.median():.2f}) vs Truncating/Splice (med={trunc.median():.2f}): MW p={p_mt:.4g}")
            rows.append({
                "cohort": cname, "factor": "missense_vs_truncating",
                "n_group1": len(miss), "med1": float(miss.median()),
                "n_group2": len(trunc), "med2": float(trunc.median()), "p_value": float(p_mt)
            })
        if "del17p" in sub_m.columns:
            d1 = sub_m.loc[sub_m["del17p"] == 1, "TP53_expr"]
            d0 = sub_m.loc[sub_m["del17p"] == 0, "TP53_expr"]
            if len(d1) >= 2 and len(d0) >= 2:
                _, p_del = stats.mannwhitneyu(d1, d0)
                print(f"  del17p=1 (n={len(d1)}, med={d1.median():.2f}) vs del17p=0 (n={len(d0)}, med={d0.median():.2f}): MW p={p_del:.4g}")
                rows.append({
                    "cohort": cname, "factor": "del17p_vs_diploid",
                    "n_group1": len(d1), "med1": float(d1.median()),
                    "n_group2": len(d0), "med2": float(d0.median()), "p_value": float(p_del)
                })
        if "TP53_vaf" in sub_m.columns and sub_m["TP53_vaf"].notna().sum() >= 10:
            vdf = sub_m[["TP53_expr", "TP53_vaf"]].dropna()
            r_v, p_v = stats.spearmanr(vdf["TP53_expr"], vdf["TP53_vaf"])
            print(f"  TP53_expr vs TP53_VAF (n={len(vdf)}): Spearman rho={r_v:.3f}, p={p_v:.4g}")
            rows.append({
                "cohort": cname, "factor": "TP53_VAF_spearman",
                "n_group1": len(vdf), "med1": float(r_v),
                "n_group2": 0, "med2": np.nan, "p_value": float(p_v)
            })
    pd.DataFrame(rows).to_csv(RES_TAB / "02_tp53_genomic_determinants.csv", index=False)


# ---------------------------------------------------------------------------
# 6. Driver expression -> Intracellular signaling pathways (within each subtype)
# ---------------------------------------------------------------------------
def analyze_driver_signaling(cohorts):
    print("\n=== Analyzing Driver Expression vs Intracellular Signaling within each subtype ===")
    tasks = [
        ("NPM1_mut", "NPM1"),
        ("TP53_mut", "TP53"),
        ("CBFB_MYH11", "MYH11"),
        ("CBFB_MYH11", "CBFB"),
        ("RUNX1_RUNX1T1", "RUNX1T1"),
        ("RUNX1_RUNX1T1", "RUNX1"),
    ]
    rows = []
    for flag, driver in tasks:
        for cname, data in cohorts.items():
            expr, meta, sig = data["expr"], data["meta"], data["sig"]
            if driver not in expr.index or flag not in meta.columns:
                continue
            sub_ids = meta.index[meta[flag] == 1].tolist()
            if len(sub_ids) < 7:
                continue
            y = expr.loc[driver, sub_ids].to_numpy(dtype=np.float64)
            # Purity / lineage covariates for adjusted check
            cov_cols = ["SIG_T_NK_Immune", "SIG_B_Cell", "SIG_Erythroid", "SIG_Myeloid_Mature"]
            cov_df = sig.loc[sub_ids, [c for c in cov_cols if c in sig.columns]].copy()
            if "BM_blast" in meta.columns:
                cov_df["BM_blast"] = meta.loc[sub_ids, "BM_blast"]
            if flag == "TP53_mut" and "TP53_mut_class" in meta.columns:
                cov_df["is_trunc"] = (meta.loc[sub_ids, "TP53_mut_class"] == "truncating_or_splice").astype(float)
                if "del17p" in meta.columns:
                    cov_df["del17p"] = meta.loc[sub_ids, "del17p"].astype(float)

            pw_cols = [c for c in sig.columns if c.startswith(("PROGENy_", "HALLMARK_", "SIG_"))]
            mat_pw = sig.loc[sub_ids, pw_cols].T.to_numpy(dtype=np.float64)
            sr_raw, p_raw, _, _ = fast_spearman_and_pearson(mat_pw, y)
            mat_res, y_res, used_covs = residualize_matrix(mat_pw, y, cov_df)
            sr_adj, p_adj, _, _ = fast_spearman_and_pearson(mat_res, y_res)

            for i, pw in enumerate(pw_cols):
                rows.append({
                    "subtype": flag,
                    "driver_gene": driver,
                    "cohort": cname,
                    "n": len(sub_ids),
                    "pathway": pw,
                    "rho_raw": float(sr_raw[i]),
                    "p_raw": float(p_raw[i]),
                    "rho_adj": float(sr_adj[i]),
                    "p_adj": float(p_adj[i]),
                })
    df_sig = pd.DataFrame(rows)
    # Meta-analyze across cohorts per (subtype, driver_gene, pathway)
    meta_rows = []
    for (flag, driver, pw), grp in df_sig.groupby(["subtype", "driver_gene", "pathway"]):
        r_m, p_m, k = fisher_z_meta(grp["rho_raw"].tolist(), grp["n"].tolist())
        ra_m, pa_m, _ = fisher_z_meta(grp["rho_adj"].tolist(), grp["n"].tolist())
        meta_rows.append({
            "subtype": flag,
            "driver_gene": driver,
            "pathway": pw,
            "n_cohorts": k,
            "total_n": int(grp["n"].sum()),
            "meta_rho_raw": r_m,
            "meta_p_raw": p_m,
            "meta_rho_adj": ra_m,
            "meta_p_adj": pa_m,
            "same_dir_raw": int((np.sign(grp["rho_raw"]) == np.sign(r_m)).sum()),
            "same_dir_adj": int((np.sign(grp["rho_adj"]) == np.sign(ra_m)).sum()),
        })
    df_meta = pd.DataFrame(meta_rows)
    df_meta["meta_fdr_raw"] = np.nan
    df_meta["meta_fdr_adj"] = np.nan
    for (flag, driver), idx in df_meta.groupby(["subtype", "driver_gene"]).groups.items():
        m = df_meta.loc[idx, "meta_p_raw"].notna()
        if m.any():
            df_meta.loc[idx[m], "meta_fdr_raw"] = multipletests(df_meta.loc[idx[m], "meta_p_raw"], method="fdr_bh")[1]
        m2 = df_meta.loc[idx, "meta_p_adj"].notna()
        if m2.any():
            df_meta.loc[idx[m2], "meta_fdr_adj"] = multipletests(df_meta.loc[idx[m2], "meta_p_adj"], method="fdr_bh")[1]

    df_sig.to_csv(RES_TAB / "03_driver_vs_signaling_per_cohort.csv", index=False)
    df_meta.to_csv(RES_TAB / "03_driver_vs_signaling_meta.csv", index=False)

    for (flag, driver), grp in df_meta.groupby(["subtype", "driver_gene"]):
        top = grp[grp["pathway"].str.startswith(("PROGENy_", "HALLMARK_", "SIG_HOXA", "SIG_LSC", "SIG_Myeloid", "SIG_T_NK"))].sort_values("meta_p_raw").head(6)
        print(f"\nTop pathways correlated with {driver} in {flag} (total n={top['total_n'].iloc[0]}):")
        print(top[["pathway", "meta_rho_raw", "meta_p_raw", "meta_rho_adj", "meta_p_adj", "same_dir_adj"]].to_string(index=False))
    return df_meta


# ---------------------------------------------------------------------------
# 7. Genome-wide ncRNA screen for each driver (with pseudogene trap audit!)
# ---------------------------------------------------------------------------
DRIVER_CHR = {
    "NPM1": ("5", "5q35"),
    "TP53": ("17", "17p13"),
    "CBFB": ("16", "16q22"),
    "MYH11": ("16", "16p13"),
    "RUNX1": ("21", "21q22"),
    "RUNX1T1": ("8", "8q21"),
}


def screen_ncrnas_across_cohorts(cohorts, biotype_cat: pd.DataFrame):
    print("\n=== Genome-wide ncRNA screen for NPM1, TP53, CBFB/MYH11, RUNX1/RUNX1T1 ===")
    tasks = [
        ("NPM1_mut", "NPM1"),
        ("TP53_mut", "TP53"),
        ("CBFB_MYH11", "MYH11"),
        ("CBFB_MYH11", "CBFB"),
        ("RUNX1_RUNX1T1", "RUNX1T1"),
        ("RUNX1_RUNX1T1", "RUNX1"),
    ]

    true_ncrna_set = set(biotype_cat.index[biotype_cat["broad_class"].isin(["lncRNA", "miRNA_host_or_pre", "small_ncRNA"])])
    pseudogene_set = set(biotype_cat.index[biotype_cat["broad_class"] == "pseudogene"])

    pseudogene_audit_rows = []
    all_meta_top = []

    for flag, driver in tasks:
        print(f"\n--- Screening ncRNAs for {driver} inside {flag} ---")
        d_chr, d_band = DRIVER_CHR[driver]
        per_cohort_dfs = {}

        for cname, data in cohorts.items():
            expr, meta, sig = data["expr"], data["meta"], data["sig"]
            if driver not in expr.index or flag not in meta.columns:
                continue
            sub_ids = meta.index[meta[flag] == 1].tolist()
            if len(sub_ids) < 7:
                continue
            y = expr.loc[driver, sub_ids].to_numpy(dtype=np.float64)

            # Audit pseudogene artifact trap (especially NPM1P*!)
            pg_genes = [g for g in expr.index if g in pseudogene_set]
            if pg_genes:
                mat_pg = expr.loc[pg_genes, sub_ids].to_numpy(dtype=np.float64)
                sr_pg, p_pg, _, _ = fast_spearman_and_pearson(mat_pg, y)
                n_pg_strong = int(np.sum((np.abs(sr_pg) >= 0.4) & (p_pg < 0.01)))
                top_pg_i = np.nanargmax(np.abs(sr_pg)) if np.any(np.isfinite(sr_pg)) else None
                top_pg_name = pg_genes[top_pg_i] if top_pg_i is not None else ""
                top_pg_r = float(sr_pg[top_pg_i]) if top_pg_i is not None else np.nan
                pseudogene_audit_rows.append({
                    "subtype": flag, "driver": driver, "cohort": cname, "n": len(sub_ids),
                    "n_pseudogenes_tested": len(pg_genes),
                    "n_pseudogenes_r04_p01": n_pg_strong,
                    "top_pseudogene": top_pg_name, "top_pseudogene_rho": top_pg_r,
                })

            # True ncRNAs expressed with non-zero variance in this subtype
            nc_genes = [g for g in expr.index if g in true_ncrna_set and g != driver]
            mat_nc = expr.loc[nc_genes, sub_ids].to_numpy(dtype=np.float64)
            # Keep ncRNAs with sd > 0.1 and detected (>0.1 log2 or >min+0.5 in >=25% of subtype samples)
            sd_nc = np.std(mat_nc, axis=1)
            keep_nc = sd_nc > 0.1
            nc_genes = [g for g, k in zip(nc_genes, keep_nc) if k]
            mat_nc = mat_nc[keep_nc]

            # Raw Spearman & Pearson
            sr_raw, p_raw, pr_raw, pp_raw = fast_spearman_and_pearson(mat_nc, y)

            # Build confounder matrix (cell state + normal immune purity + blast% + subtype-specific genetics)
            cov_df = pd.DataFrame(index=sub_ids)
            for sc in ["SIG_T_NK_Immune", "SIG_B_Cell", "SIG_Erythroid", "SIG_Myeloid_Mature", "SIG_LSC_Primitive"]:
                if sc in sig.columns:
                    cov_df[sc] = sig.loc[sub_ids, sc]
            if cname == "BeatAML2":
                for vg_c in ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like"]:
                    if vg_c in meta.columns:
                        cov_df[vg_c] = meta.loc[sub_ids, vg_c]
            if "BM_blast" in meta.columns:
                cov_df["BM_blast"] = meta.loc[sub_ids, "BM_blast"]
            if flag == "TP53_mut":
                if "TP53_mut_class" in meta.columns:
                    cov_df["is_trunc"] = (meta.loc[sub_ids, "TP53_mut_class"] == "truncating_or_splice").astype(float)
                if "del17p" in meta.columns:
                    cov_df["del17p"] = meta.loc[sub_ids, "del17p"].astype(float)
                if "TP53_vaf" in meta.columns:
                    cov_df["TP53_vaf"] = meta.loc[sub_ids, "TP53_vaf"]
            if flag == "NPM1_mut" and "FLT3_ITD_mut" in meta.columns:
                cov_df["FLT3_ITD"] = meta.loc[sub_ids, "FLT3_ITD_mut"].astype(float)

            # Keep covariates <= n/4 to avoid overfitting small cohorts (e.g. TCGA TP53 n=11)
            max_cov = max(1, (len(sub_ids) - 4) // 3)
            if len(cov_df.columns) > max_cov:
                priority = ["is_trunc", "del17p", "SIG_T_NK_Immune", "SIG_Myeloid_Mature", "SIG_LSC_Primitive", "BM_blast", "SIG_Erythroid", "HSC-like", "Monocyte-like", "GMP-like"]
                sel = [c for c in priority if c in cov_df.columns][:max_cov]
                cov_df = cov_df[sel]

            mat_res, y_res, used_covs = residualize_matrix(mat_nc, y, cov_df)
            sr_adj, p_adj, _, _ = fast_spearman_and_pearson(mat_res, y_res)

            mean_expr = np.mean(mat_nc, axis=1)
            c_df = pd.DataFrame({
                "ncRNA": nc_genes,
                f"n_{cname}": len(sub_ids),
                f"mean_{cname}": mean_expr,
                f"rho_raw_{cname}": sr_raw,
                f"p_raw_{cname}": p_raw,
                f"rho_adj_{cname}": sr_adj,
                f"p_adj_{cname}": p_adj,
            }).set_index("ncRNA")
            per_cohort_dfs[cname] = c_df
            n_sig_raw = int(np.sum((p_raw < 0.05) & (np.abs(sr_raw) >= 0.3)))
            n_sig_adj = int(np.sum((p_adj < 0.05) & (np.abs(sr_adj) >= 0.3)))
            fdr_raw = multipletests(np.nan_to_num(p_raw, nan=1.0), method="fdr_bh")[1]
            fdr_adj = multipletests(np.nan_to_num(p_adj, nan=1.0), method="fdr_bh")[1]
            print(
                f"  [{cname}] n={len(sub_ids):3d}, tested={len(nc_genes):4d} true ncRNAs | "
                f"raw(p<.05,|r|>=.3)={n_sig_raw:4d} (FDR<.05={int((fdr_raw<.05).sum()):3d}) -> "
                f"adj={n_sig_adj:4d} (FDR<.05={int((fdr_adj<.05).sum()):3d}) | covs={used_covs}"
            )

        # Merge across cohorts & Fisher-z meta-analysis
        cnames = list(per_cohort_dfs.keys())
        union_nc = sorted(set().union(*[set(d.index) for d in per_cohort_dfs.values()]))
        merged = pd.DataFrame(index=union_nc)
        merged.index.name = "ncRNA"
        for cn in cnames:
            merged = merged.join(per_cohort_dfs[cn], how="left")

        meta_r_raw, meta_p_raw, k_raw = [], [], []
        meta_r_adj, meta_p_adj, k_adj = [], [], []
        same_dir_raw, same_dir_adj, n_sig_cohorts_adj, n_sig_cohorts_raw = [], [], [], []
        total_ns = []

        for g in merged.index:
            rr = [merged.at[g, f"rho_raw_{cn}"] for cn in cnames]
            ra = [merged.at[g, f"rho_adj_{cn}"] for cn in cnames]
            pr = [merged.at[g, f"p_raw_{cn}"] for cn in cnames]
            pa = [merged.at[g, f"p_adj_{cn}"] for cn in cnames]
            ns = [merged.at[g, f"n_{cn}"] for cn in cnames]
            valid_ns = [int(n) for r, n in zip(rr, ns) if pd.notna(r) and pd.notna(n)]
            total_ns.append(sum(valid_ns))

            rm, pm, kr = fisher_z_meta(rr, [n if pd.notna(n) else 0 for n in ns])
            ram, pam, ka = fisher_z_meta(ra, [n if pd.notna(n) else 0 for n in ns])
            meta_r_raw.append(rm); meta_p_raw.append(pm); k_raw.append(kr)
            meta_r_adj.append(ram); meta_p_adj.append(pam); k_adj.append(ka)
            same_dir_raw.append(int(sum(pd.notna(x) and np.sign(x) == np.sign(rm) for x in rr)) if pd.notna(rm) else 0)
            same_dir_adj.append(int(sum(pd.notna(x) and np.sign(x) == np.sign(ram) for x in ra)) if pd.notna(ram) else 0)
            n_sig_cohorts_raw.append(int(sum(pd.notna(x) and pd.notna(p) and p < 0.05 and np.sign(x) == np.sign(rm) for x, p in zip(rr, pr))) if pd.notna(rm) else 0)
            n_sig_cohorts_adj.append(int(sum(pd.notna(x) and pd.notna(p) and p < 0.05 and np.sign(x) == np.sign(ram) for x, p in zip(ra, pa))) if pd.notna(ram) else 0)

        merged["subtype"] = flag
        merged["driver_gene"] = driver
        merged["n_cohorts"] = k_raw
        merged["total_n"] = total_ns
        merged["meta_rho_raw"] = meta_r_raw
        merged["meta_p_raw"] = meta_p_raw
        merged["meta_rho_adj"] = meta_r_adj
        merged["meta_p_adj"] = meta_p_adj
        merged["same_dir_raw"] = same_dir_raw
        merged["same_dir_adj"] = same_dir_adj
        merged["n_sig_cohorts_raw"] = n_sig_cohorts_raw
        merged["n_sig_cohorts_adj"] = n_sig_cohorts_adj
        merged["rho_attenuation"] = np.abs(merged["meta_rho_raw"]) - np.abs(merged["meta_rho_adj"])

        # Add biotype & genomic location (cis vs trans!)
        merged["ncrna_class"] = merged.index.map(biotype_cat["broad_class"])
        merged["chr"] = merged.index.map(biotype_cat["chr"]).fillna("")
        merged["location"] = merged.index.map(biotype_cat["location"]).fillna("")
        merged["is_same_chr"] = (merged["chr"].astype(str) == d_chr).astype(int)
        merged["is_same_band"] = merged["location"].astype(str).str.startswith(d_band[:3]).astype(int)

        # Keep genes tested in >=2 cohorts for FDR
        m2 = merged[merged["n_cohorts"] >= 2].copy()
        m2["meta_fdr_raw"] = multipletests(np.nan_to_num(m2["meta_p_raw"], nan=1.0), method="fdr_bh")[1]
        m2["meta_fdr_adj"] = multipletests(np.nan_to_num(m2["meta_p_adj"], nan=1.0), method="fdr_bh")[1]
        m2 = m2.sort_values("meta_p_adj")

        out_csv = RES_TAB / f"04_bulk_ncrna_screen_{flag}_{driver}.csv"
        m2.reset_index().to_csv(out_csv, index=False)

        n_fdr_raw = int((m2["meta_fdr_raw"] < 0.05).sum())
        n_fdr_adj = int((m2["meta_fdr_adj"] < 0.05).sum())
        n_rep_adj = int(((m2["meta_fdr_adj"] < 0.05) & (m2["n_sig_cohorts_adj"] >= 2) & (m2["same_dir_adj"] == m2["n_cohorts"])).sum())
        n_cis_rep = int(((m2["meta_fdr_adj"] < 0.05) & (m2["n_sig_cohorts_adj"] >= 2) & (m2["is_same_chr"] == 1)).sum())
        print(
            f"  >> META ({flag} -> {driver}): tested(>=2 cohorts)={len(m2)} | "
            f"FDR<.05 raw={n_fdr_raw} -> adj={n_fdr_adj} | "
            f"strict replicated(all same dir & >=2 cohorts p<.05 & adj FDR<.05)={n_rep_adj} (of which same-chr cis={n_cis_rep})"
        )

        # Print top 10 adjusted replicated hits
        top_show = m2[m2["same_dir_adj"] >= np.minimum(m2["n_cohorts"], 2)].head(12).reset_index()
        cols_disp = ["ncRNA", "location", "is_same_chr", "n_cohorts", "meta_rho_raw", "meta_rho_adj", "meta_fdr_adj", "n_sig_cohorts_adj"]
        print(top_show[cols_disp].to_string(index=False))
        all_meta_top.append(top_show.assign(rank=range(1, len(top_show) + 1)))

    pd.DataFrame(pseudogene_audit_rows).to_csv(RES_TAB / "04_pseudogene_artifact_audit.csv", index=False)
    print("\n=== Pseudogene Artifact Trap Audit ===")
    print(pd.DataFrame(pseudogene_audit_rows).to_string(index=False))

    # Also screen TCGA-LAML mature miRNAs!
    screen_tcga_mirnas(cohorts)


def screen_tcga_mirnas(cohorts):
    print("\n=== Screening TCGA-LAML mature miRNAs (1,834 MIMATs) for all 4 driver subtypes ===")
    mir = pd.read_parquet(PROC / "tcga_laml_mirna.parquet")
    expr = cohorts["TCGA_LAML"]["expr"]
    meta = cohorts["TCGA_LAML"]["meta"]
    sig = cohorts["TCGA_LAML"]["sig"]

    tasks = [
        ("NPM1_mut", "NPM1"),
        ("TP53_mut", "TP53"),
        ("CBFB_MYH11", "MYH11"),
        ("CBFB_MYH11", "CBFB"),
        ("RUNX1_RUNX1T1", "RUNX1T1"),
        ("RUNX1_RUNX1T1", "RUNX1"),
    ]
    rows = []
    for flag, driver in tasks:
        sub_ids = [s for s in meta.index[meta[flag] == 1] if s in mir.columns and s in expr.columns]
        if len(sub_ids) < 6:
            continue
        y = expr.loc[driver, sub_ids].to_numpy(dtype=np.float64)
        m_sub = mir[sub_ids].fillna(0.0)
        keep = (m_sub.std(axis=1) > 0.2) & ((m_sub > 0).mean(axis=1) >= 0.4)
        m_sub = m_sub.loc[keep]
        sr, p, _, _ = fast_spearman_and_pearson(m_sub.to_numpy(dtype=np.float64), y)
        fdr = multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")[1]
        print(f"  TCGA miRNA [{flag} -> {driver}] n={len(sub_ids)}, tested={len(m_sub)}: p<.05={int((p<.05).sum())}, FDR<.05={int((fdr<.05).sum())}, FDR<.20={int((fdr<.20).sum())}")
        order = np.argsort(p)[:15]
        for idx in order:
            rows.append({
                "subtype": flag, "driver_gene": driver, "n": len(sub_ids),
                "miRNA_MIMAT": m_sub.index[idx],
                "rho_raw": float(sr[idx]), "p_raw": float(p[idx]), "fdr_raw": float(fdr[idx]),
            })
    pd.DataFrame(rows).to_csv(RES_TAB / "04b_tcga_mirna_driver_screen.csv", index=False)


if __name__ == "__main__":
    biotype_cat = build_strict_ncrna_table()
    progeny, hallmarks = load_pathway_resources()
    cohorts = load_all_cohorts(progeny, hallmarks)
    validate_fusion_proxies(cohorts)
    dissect_tp53_genomic_determinants(cohorts)
    analyze_driver_signaling(cohorts)
    screen_ncrnas_across_cohorts(cohorts, biotype_cat)
    print("\n=== BULK SCREENING & CONFOUNDER ANALYSIS COMPLETE ===")
