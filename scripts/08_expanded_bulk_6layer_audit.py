import warnings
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


def fast_spearman(mat_X: np.ndarray, y: np.ndarray):
    n = len(y)
    y_r = stats.rankdata(y)
    y_rc = y_r - y_r.mean()
    y_norm = np.sqrt(np.sum(y_rc ** 2))
    X_r = np.apply_along_axis(stats.rankdata, 1, mat_X)
    X_rc = X_r - X_r.mean(axis=1, keepdims=True)
    X_norm = np.sqrt(np.sum(X_rc ** 2, axis=1))
    valid = (X_norm > 1e-10) & (y_norm > 1e-10)
    sr = np.full(mat_X.shape[0], np.nan)
    sr[valid] = (X_rc[valid] @ y_rc) / (X_norm[valid] * y_norm)
    sr = np.clip(sr, -0.999999, 0.999999)
    t_s = sr * np.sqrt((n - 2) / np.maximum(1.0 - sr ** 2, 1e-12))
    p = 2.0 * stats.t.sf(np.abs(t_s), df=n - 2)
    return sr, p


def residualize(mat_X: np.ndarray, y: np.ndarray, cov_df: pd.DataFrame):
    C = cov_df.copy()
    keep = []
    for c in C.columns:
        v = pd.to_numeric(C[c], errors="coerce")
        if v.notna().mean() >= 0.5 and v.std(skipna=True) > 1e-6:
            C[c] = v.fillna(v.median())
            keep.append(c)
    if not keep:
        return mat_X, y
    Z = np.column_stack([np.ones(len(y))] + [C[c].to_numpy(dtype=np.float64) for c in keep])
    Q, _ = np.linalg.qr(Z)
    return mat_X - (mat_X @ Q) @ Q.T, y - Q @ (Q.T @ y)


def fisher_z_meta(r_list, n_list):
    valid = [(r, n) for r, n in zip(r_list, n_list) if pd.notna(r) and n >= 6]
    if not valid:
        return np.nan, np.nan, 0
    zs = np.array([np.arctanh(np.clip(r, -0.999, 0.999)) for r, _ in valid])
    ws = np.array([max(n - 3, 1) for _, n in valid], dtype=np.float64)
    z_bar = np.sum(ws * zs) / np.sum(ws)
    se = 1.0 / np.sqrt(np.sum(ws))
    return float(np.tanh(z_bar)), float(2.0 * stats.norm.sf(abs(z_bar / se))), len(valid)


def augment_bulk_metadata():
    """Add unified FLT3_ITD, DNMT3A_mut, IDH1_mut, IDH2_mut, KMT2A_r flags to all 4 bulk meta parquets."""
    # 1. BeatAML2
    bm = pd.read_parquet(PROC / "beataml2_meta.parquet")
    fus = bm["consensusAMLFusions"].fillna("").astype(str)
    dx = bm["specificDxAtAcquisition"].fillna("").astype(str)
    bm["FLT3_ITD"] = bm["FLT3_ITD_mut"].astype(int)
    bm["DNMT3A_mut"] = bm["DNMT3A_wes_mut"].astype(int)
    bm["IDH1_mut"] = bm["IDH1_wes_mut"].astype(int)
    bm["IDH2_mut"] = bm["IDH2_wes_mut"].astype(int)
    bm["KMT2A_r"] = (fus.str.contains("KMT2A|MLL", case=False) | dx.str.contains("KMT2A|MLL|11q23", case=False)).astype(int)
    bm.to_parquet(PROC / "beataml2_meta.parquet", index=False)

    # 2. GSE146173
    gse = pd.read_parquet(PROC / "gse146173_meta.parquet")
    def yflag(col): return (gse[col].fillna("").astype(str).str.upper() == "YES").astype(int)
    gse["FLT3_ITD"] = yflag("char_flt3-itd")
    gse["DNMT3A_mut"] = yflag("char_dnmt3a")
    gse["IDH1_mut"] = yflag("char_idh1")
    gse["IDH2_mut"] = yflag("char_idh2")
    gse["KMT2A_r"] = gse["char_cytogenetics"].fillna("").astype(str).str.contains(r"11q23|t\(9;11\)|t\(v;11\)|MLL|KMT2A", case=False, regex=True).astype(int)
    gse.to_parquet(PROC / "gse146173_meta.parquet", index=False)

    # 3. TCGA_LAML
    tcga = pd.read_parquet(PROC / "tcga_laml_meta.parquet")
    s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
    s1["patient_id"] = "TCGA-AB-" + s1["TCGA Patient ID"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    def tpos(s):
        v = s.fillna("").astype(str).str.strip()
        return ((v != "") & (~v.isin(["None", "none", "WT", "NA", "nan", "-"]))).astype(int)
    s1_add = pd.DataFrame({
        "patient_id": s1["patient_id"],
        "IDH1_mut": tpos(s1["IDH1"]),
        "IDH2_mut": tpos(s1["IDH2"]),
        "KMT2A_r": ((tpos(s1["MLL-partner"]) == 1) | (tpos(s1["MLLT10-partner"]) == 1)).astype(int),
        "FLT3_ITD": s1["FLT3"].fillna("").astype(str).str.contains("ins|itd|59|60", case=False, regex=True).astype(int),
    }).drop_duplicates("patient_id")
    for c in ["IDH1_mut", "IDH2_mut", "KMT2A_r", "FLT3_ITD"]:
        if c in tcga.columns:
            tcga = tcga.drop(columns=[c])
    tcga = tcga.merge(s1_add, on="patient_id", how="left")
    for c in ["IDH1_mut", "IDH2_mut", "KMT2A_r", "FLT3_ITD"]:
        tcga[c] = tcga[c].fillna(0).astype(int)
    tcga.to_parquet(PROC / "tcga_laml_meta.parquet", index=False)

    # 4. StJude
    sj = pd.read_parquet(PROC / "stjude_meta.parquet")
    sj["FLT3_ITD"] = sj["FLT3_st7_mut"].astype(int)
    sj["DNMT3A_mut"] = 0  # rare in pediatric AML
    sj["IDH1_mut"] = 0
    sj["IDH2_mut"] = 0
    sj["KMT2A_r"] = (sj["MOLECULAR_CATEGORY"].astype(str) == "KMT2Ar").astype(int)
    sj.to_parquet(PROC / "stjude_meta.parquet", index=False)

    print("Augmented all 4 bulk metadata files with FLT3_ITD, DNMT3A_mut, IDH1_mut, IDH2_mut, KMT2A_r.")


NEW_TASKS = [
    ("FLT3_ITD", "FLT3", "13", "13q12"),
    ("DNMT3A_mut", "DNMT3A", "2", "2p23"),
    ("IDH1_mut", "IDH1", "2", "2q34"),
    ("IDH2_mut", "IDH2", "15", "15q26"),
    ("KMT2A_r", "HOXA9", "7", "7p15"),
    ("KMT2A_r", "MEIS1", "2", "2p14"),
]

ALL_TASKS_CHR = {
    ("NPM1_mut", "NPM1"): ("5", "5q35"),
    ("TP53_mut", "TP53"): ("17", "17p13"),
    ("CBFB_MYH11", "MYH11"): ("16", "16p13"),
    ("CBFB_MYH11", "CBFB"): ("16", "16q22"),
    ("RUNX1_RUNX1T1", "RUNX1T1"): ("8", "8q21"),
    ("RUNX1_RUNX1T1", "RUNX1"): ("21", "21q22"),
    ("FLT3_ITD", "FLT3"): ("13", "13q12"),
    ("DNMT3A_mut", "DNMT3A"): ("2", "2p23"),
    ("IDH1_mut", "IDH1"): ("2", "2q34"),
    ("IDH2_mut", "IDH2"): ("15", "15q26"),
    ("KMT2A_r", "HOXA9"): ("7", "7p15"),
    ("KMT2A_r", "MEIS1"): ("2", "2p14"),
}


def run_expanded_bulk_screen():
    biotype_cat = pd.read_parquet(PROC / "gene_biotype_catalog.parquet").set_index("gene_symbol")
    true_ncrna_set = set(biotype_cat.index[biotype_cat["broad_class"].isin(["lncRNA", "miRNA_host_or_pre", "small_ncRNA"])])
    pseudogene_set = set(biotype_cat.index[biotype_cat["broad_class"] == "pseudogene"])

    specs = [
        ("BeatAML2", "beataml2_expr_log2cpm.parquet", "beataml2_meta.parquet", "beataml2_signaling.parquet", "dbgap_rnaseq_sample"),
        ("GSE146173", "gse146173_expr_log2cpm.parquet", "gse146173_meta.parquet", "gse146173_signaling.parquet", "sample_id"),
        ("TCGA_LAML", "tcga_laml_expr_log2tpm.parquet", "tcga_laml_meta.parquet", "tcga_laml_signaling.parquet", "patient_id"),
        ("StJude", "stjude_expr_log2cpm.parquet", "stjude_meta.parquet", "stjude_signaling.parquet", "sampleId"),
    ]
    cohorts = {}
    for cname, ef, mf, sf, idcol in specs:
        expr = pd.read_parquet(PROC / ef)
        meta = pd.read_parquet(PROC / mf).drop_duplicates(idcol).set_index(idcol)
        sig = pd.read_parquet(PROC / sf)
        common = [s for s in meta.index if s in expr.columns]
        cohorts[cname] = {"expr": expr[common], "meta": meta.loc[common], "sig": sig.loc[common]}

    firewall_rows = []
    new_shortlist = []

    # Run FULL 6-firewall bulk audit across ALL 12 driver×subtype pairs (including Layer 4: Master Program Adjustment!)
    for (flag, driver), (d_chr, d_band) in ALL_TASKS_CHR.items():
        per_c = {}
        pg_max_n = 0
        pg_top_gene = ""
        pg_top_rho = np.nan

        for cname, data in cohorts.items():
            expr, meta, sig = data["expr"], data["meta"], data["sig"]
            if driver not in expr.index or flag not in meta.columns:
                continue
            sub_ids = meta.index[meta[flag] == 1].tolist()
            if len(sub_ids) < 7:
                continue
            y = expr.loc[driver, sub_ids].to_numpy(dtype=np.float64)

            # Firewall 1: Pseudogene trap count
            pg_genes = [g for g in expr.index if g in pseudogene_set]
            if pg_genes and cname == "BeatAML2":
                sr_pg, p_pg = fast_spearman(expr.loc[pg_genes, sub_ids].to_numpy(dtype=np.float64), y)
                pg_max_n = int(np.sum((np.abs(sr_pg) >= 0.4) & (p_pg < 0.01)))
                if np.any(np.isfinite(sr_pg)):
                    ix = int(np.nanargmax(np.abs(sr_pg)))
                    pg_top_gene = pg_genes[ix]
                    pg_top_rho = float(sr_pg[ix])

            # True ncRNAs
            nc_genes = [g for g in expr.index if g in true_ncrna_set and g != driver]
            mat_nc = expr.loc[nc_genes, sub_ids].to_numpy(dtype=np.float64)
            keep = np.std(mat_nc, axis=1) > 0.1
            nc_genes = [g for g, k in zip(nc_genes, keep) if k]
            mat_nc = mat_nc[keep]

            # Layer 2 (Raw)
            sr_raw, p_raw = fast_spearman(mat_nc, y)

            # Layer 3 (Cell-State + Purity + Genomic Confounders)
            cov3 = pd.DataFrame(index=sub_ids)
            for sc in ["SIG_T_NK_Immune", "SIG_B_Cell", "SIG_Erythroid", "SIG_Myeloid_Mature", "SIG_LSC_Primitive"]:
                if sc in sig.columns:
                    cov3[sc] = sig.loc[sub_ids, sc]
            if cname == "BeatAML2":
                for vgc in ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like"]:
                    if vgc in meta.columns:
                        cov3[vgc] = meta.loc[sub_ids, vgc]
            if "BM_blast" in meta.columns:
                cov3["BM_blast"] = meta.loc[sub_ids, "BM_blast"]
            if flag == "TP53_mut":
                if "TP53_mut_class" in meta.columns:
                    cov3["is_trunc"] = (meta.loc[sub_ids, "TP53_mut_class"] == "truncating_or_splice").astype(float)
                if "del17p" in meta.columns:
                    cov3["del17p"] = meta.loc[sub_ids, "del17p"].astype(float)
            max_cov = max(1, (len(sub_ids) - 4) // 3)
            if len(cov3.columns) > max_cov:
                prio = ["is_trunc", "del17p", "SIG_T_NK_Immune", "SIG_Myeloid_Mature", "SIG_LSC_Primitive", "BM_blast", "SIG_Erythroid", "HSC-like", "Monocyte-like"]
                cov3 = cov3[[c for c in prio if c in cov3.columns][:max_cov]]
            mat_r3, y_r3 = residualize(mat_nc, y, cov3)
            sr_adj3, p_adj3 = fast_spearman(mat_r3, y_r3)

            # Layer 4 (+ Global Master Transcriptional Programs: MYC + E2F/CellCycle + Ribosome!)
            cov4 = cov3.copy()
            for mp in ["HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "SIG_Ribosome_Nucleolar"]:
                if mp in sig.columns and len(cov4.columns) < max(2, (len(sub_ids) - 4) // 2):
                    cov4[mp] = sig.loc[sub_ids, mp]
            mat_r4, y_r4 = residualize(mat_nc, y, cov4)
            sr_adj4, p_adj4 = fast_spearman(mat_r4, y_r4)

            per_c[cname] = pd.DataFrame({
                "ncRNA": nc_genes,
                f"n_{cname}": len(sub_ids),
                f"rho_raw_{cname}": sr_raw, f"p_raw_{cname}": p_raw,
                f"rho_adj3_{cname}": sr_adj3, f"p_adj3_{cname}": p_adj3,
                f"rho_adj4_{cname}": sr_adj4, f"p_adj4_{cname}": p_adj4,
            }).set_index("ncRNA")

        cnames = list(per_c.keys())
        union_nc = sorted(set().union(*[set(d.index) for d in per_c.values()]))
        m = pd.DataFrame(index=union_nc)
        m.index.name = "ncRNA"
        for cn in cnames:
            m = m.join(per_c[cn], how="left")

        rows_m = []
        for g in m.index:
            ns = [m.at[g, f"n_{cn}"] if pd.notna(m.at[g, f"n_{cn}"]) else 0 for cn in cnames]
            rr = [m.at[g, f"rho_raw_{cn}"] for cn in cnames]
            r3 = [m.at[g, f"rho_adj3_{cn}"] for cn in cnames]
            r4 = [m.at[g, f"rho_adj4_{cn}"] for cn in cnames]
            p3 = [m.at[g, f"p_adj3_{cn}"] for cn in cnames]
            p4 = [m.at[g, f"p_adj4_{cn}"] for cn in cnames]
            rm, pm, k = fisher_z_meta(rr, ns)
            rm3, pm3, _ = fisher_z_meta(r3, ns)
            rm4, pm4, _ = fisher_z_meta(r4, ns)
            tot_n = int(sum(n for r, n in zip(rr, ns) if pd.notna(r)))
            sd3 = int(sum(pd.notna(x) and np.sign(x) == np.sign(rm3) for x in r3)) if pd.notna(rm3) else 0
            sd4 = int(sum(pd.notna(x) and np.sign(x) == np.sign(rm4) for x in r4)) if pd.notna(rm4) else 0
            nsig3 = int(sum(pd.notna(x) and pd.notna(p) and p < 0.05 and np.sign(x) == np.sign(rm3) for x, p in zip(r3, p3))) if pd.notna(rm3) else 0
            nsig4 = int(sum(pd.notna(x) and pd.notna(p) and p < 0.05 and np.sign(x) == np.sign(rm4) for x, p in zip(r4, p4))) if pd.notna(rm4) else 0
            rows_m.append((g, k, tot_n, rm, pm, rm3, pm3, rm4, pm4, sd3, sd4, nsig3, nsig4))

        res = pd.DataFrame(rows_m, columns=[
            "ncRNA", "n_cohorts", "total_n",
            "meta_rho_raw", "meta_p_raw",
            "meta_rho_adj3", "meta_p_adj3",
            "meta_rho_adj4_master", "meta_p_adj4_master",
            "same_dir_adj3", "same_dir_adj4", "n_sig_adj3", "n_sig_adj4"
        ])
        res["subtype"] = flag
        res["driver_gene"] = driver
        res["chr"] = res["ncRNA"].map(biotype_cat["chr"]).fillna("")
        res["location"] = res["ncRNA"].map(biotype_cat["location"]).fillna("")
        res["is_same_chr"] = (res["chr"].astype(str) == d_chr).astype(int)
        res["is_same_band"] = res["location"].astype(str).str.startswith(d_band[:3]).astype(int)
        res["is_named"] = (~res["ncRNA"].astype(str).str.match(r"^(RP\d+|AC\d+|AL\d+|AP\d+|CTD-|CTC-|KB-|LA16c-|XXbac-|GS1-)")).astype(int)

        res2 = res[res["n_cohorts"] >= 2].copy()
        res2["fdr_raw"] = multipletests(np.nan_to_num(res2["meta_p_raw"], nan=1.0), method="fdr_bh")[1]
        res2["fdr_adj3"] = multipletests(np.nan_to_num(res2["meta_p_adj3"], nan=1.0), method="fdr_bh")[1]
        res2["fdr_adj4"] = multipletests(np.nan_to_num(res2["meta_p_adj4_master"], nan=1.0), method="fdr_bh")[1]
        res2 = res2.sort_values("meta_p_adj4_master")
        res2.to_csv(RES / f"09_bulk_6layer_{flag}_{driver}.csv", index=False)

        # Firewall counts among tested >=2 cohorts
        n_test = len(res2)
        n_raw_sig = int(((res2["fdr_raw"] < 0.05) & (res2["meta_rho_raw"].abs() >= 0.25)).sum())
        n_adj3_sig = int(((res2["fdr_adj3"] < 0.05) & (res2["meta_rho_adj3"].abs() >= 0.25) & (res2["same_dir_adj3"] == res2["n_cohorts"])).sum())
        n_adj4_sig = int(((res2["fdr_adj4"] < 0.05) & (res2["meta_rho_adj4_master"].abs() >= 0.25) & (res2["same_dir_adj4"] == res2["n_cohorts"])).sum())
        n_adj4_cis = int(((res2["fdr_adj4"] < 0.05) & (res2["meta_rho_adj4_master"].abs() >= 0.25) & (res2["same_dir_adj4"] == res2["n_cohorts"]) & (res2["is_same_chr"] == 1)).sum())
        n_adj4_band = int(((res2["fdr_adj4"] < 0.05) & (res2["meta_rho_adj4_master"].abs() >= 0.25) & (res2["same_dir_adj4"] == res2["n_cohorts"]) & (res2["is_same_band"] == 1)).sum())

        firewall_rows.append({
            "subtype": flag, "driver_gene": driver, "driver_band": d_band,
            "n_cohorts_avail": len(cnames),
            "total_n_max": int(res2["total_n"].max()) if len(res2) else 0,
            "F1_pseudogenes_r04_BeatAML": pg_max_n, "F1_top_pseudogene": pg_top_gene, "F1_top_pg_rho": pg_top_rho,
            "F2_true_ncRNA_tested_ge2c": n_test,
            "F2_raw_meta_FDR05_r25": n_raw_sig,
            "F3_cellstate_genomic_adj_consistent": n_adj3_sig,
            "F4_master_program_adj_consistent": n_adj4_sig,
            "F4_same_chr_cis": n_adj4_cis,
            "F4_same_band_cis": n_adj4_band,
        })
        print(
            f"[{flag:13s} -> {driver:7s}] N={int(res2['total_n'].max()):3d} ({len(cnames)}c) | "
            f"PG_trap={pg_max_n:4d} ({pg_top_gene}) | "
            f"Raw={n_raw_sig:4d} -> F3_Cell/Gen={n_adj3_sig:3d} -> F4_+MYC/E2F/Ribo={n_adj4_sig:3d} (cis-band={n_adj4_band})"
        )

        # Pick top named candidates for expanded single-cell validation
        top_c = res2[(res2["is_named"] == 1) & (res2["n_cohorts"] >= min(len(cnames), 2)) & (res2["total_n"] >= 45)]
        top_a3 = top_c[top_c["same_dir_adj3"] == top_c["n_cohorts"]].sort_values("meta_p_adj3").head(12)
        top_a4 = top_c[top_c["same_dir_adj4"] == top_c["n_cohorts"]].sort_values("meta_p_adj4_master").head(12)
        top_band = top_c[(top_c["is_same_band"] == 1) & (top_c["fdr_adj3"] < 0.05)].sort_values("meta_p_adj3").head(6)
        pick = pd.concat([top_a3, top_a4, top_band]).drop_duplicates("ncRNA")
        new_shortlist.append(pick)
        if flag in {"FLT3_ITD", "DNMT3A_mut", "IDH1_mut", "IDH2_mut", "KMT2A_r"}:
            print("   Top named F4 hits:", pick[["ncRNA", "location", "is_same_band", "meta_rho_raw", "meta_rho_adj3", "meta_rho_adj4_master", "fdr_adj4"]].head(6).to_string(index=False))

    fw_df = pd.DataFrame(firewall_rows)
    fw_df.to_csv(RES / "09_all12_drivers_firewall_summary.csv", index=False)

    all_sl = pd.concat(new_shortlist, ignore_index=True)
    all_sl.to_csv(RES / "09b_all12_drivers_shortlist.csv", index=False)

    # Save expanded target genes for single-cell validation of the 6 new targets
    old_genes = set(Path("data/processed/sc_target_genes.txt").read_text(encoding="utf-8").splitlines())
    extra_genes = set(all_sl["ncRNA"].dropna().astype(str)) | {
        "FLT3", "DNMT3A", "IDH1", "IDH2", "HOXA9", "HOXA10", "HOXA7", "HOXA5", "MEIS1", "PBX3",
        "HOTTIP", "HOTAIRM1", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "HOXA11-AS", "HOXB-AS3", "HOTAIR",
        "MEIS1-AS2", "MEIS1-AS3", "LINC00649", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "FTX", "MIR181A1HG"
    }
    Path("data/processed/sc_target_genes_expanded.txt").write_text("\n".join(sorted(old_genes | extra_genes)), encoding="utf-8")
    print(f"\nSaved expanded SC gene list: {len(old_genes | extra_genes)} genes -> data/processed/sc_target_genes_expanded.txt")


if __name__ == "__main__":
    augment_bulk_metadata()
    run_expanded_bulk_screen()
