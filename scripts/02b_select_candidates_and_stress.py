import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

PROC = Path("data/processed")
RES_TAB = Path("results/tables")


def select_high_confidence_candidates():
    """Select clean, high-N (>=50, >=3 cohorts or large cohort supported), well-annotated ncRNAs per subtype."""
    tasks = [
        ("NPM1_mut", "NPM1"),
        ("TP53_mut", "TP53"),
        ("CBFB_MYH11", "MYH11"),
        ("CBFB_MYH11", "CBFB"),
        ("RUNX1_RUNX1T1", "RUNX1T1"),
        ("RUNX1_RUNX1T1", "RUNX1"),
    ]
    # Also always include canonical literature ncRNAs for benchmarking
    lit_ncrnas = [
        "GAS5", "ZFAS1", "SNHG1", "SNHG3", "SNHG6", "SNHG8", "SNHG16", "SNHG12", "SNHG15",
        "DANCR", "MALAT1", "NEAT1", "MEG3", "PVT1", "HOTAIRM1", "HOTTIP", "HOTAIR",
        "HOXA10-AS", "HOXA-AS2", "HOXB-AS3", "LINC00649", "LINC-PINT", "RUNX1-IT1",
        "MCM3AP-AS1", "PROSER2-AS1", "FGD5-AS1", "DHRS4-AS1", "NNT-AS1", "NIFK-AS1",
        "CASC15", "UCA1", "KCNQ1OT1", "XIST", "MIR181A1HG", "LINC00839", "KTN1-AS1",
        "WRAP53", "TP53TG1", "DINO", "PURPL", "MIR22HG", "LINC00324",
    ]

    shortlist_rows = []
    print("=== High-Confidence Reproducible Bulk ncRNA Candidates (n_cohorts >= 3, total_n >= 50) ===")
    for flag, driver in tasks:
        df = pd.read_csv(RES_TAB / f"04_bulk_ncrna_screen_{flag}_{driver}.csv")
        # Require >=3 cohorts and total_n >= 50, consistent direction in >=3 cohorts (or all cohorts)
        sub = df[(df["n_cohorts"] >= 3) & (df["total_n"] >= 50)].copy()
        # Exclude uninformative clone IDs when prioritizing named HGNC candidates, but keep top overall too
        sub["is_named"] = (~sub["ncRNA"].astype(str).str.match(r"^(RP\d+|AC\d+|AL\d+|AP\d+|CTD-|CTC-|KB-|LA16c-|XXbac-|GS1-)")).astype(int)
        sub_cons = sub[sub["same_dir_adj"] >= np.minimum(sub["n_cohorts"], 3)].copy()
        # Rank by meta_p_adj among named first, plus top raw/adj overall
        top_named_adj = sub_cons[sub_cons["is_named"] == 1].sort_values("meta_p_adj").head(15)
        top_named_raw = sub[sub["is_named"] == 1].sort_values("meta_p_raw").head(10)
        # Specifically also pick top NEGATIVE and top POSITIVE candidates so both directions are represented!
        top_pos = sub_cons[(sub_cons["is_named"] == 1) & (sub_cons["meta_rho_adj"] > 0)].sort_values("meta_p_adj").head(8)
        top_neg = sub_cons[(sub_cons["is_named"] == 1) & (sub_cons["meta_rho_adj"] < 0)].sort_values("meta_p_adj").head(8)
        # Also pick any same-chr cis candidates with p_adj < 0.05
        top_cis = sub[(sub["is_same_chr"] == 1) & (sub["is_named"] == 1) & (sub["meta_p_adj"] < 0.05)].sort_values("meta_p_adj").head(5)

        chosen_genes = list(dict.fromkeys(
            top_named_adj["ncRNA"].tolist()
            + top_pos["ncRNA"].tolist()
            + top_neg["ncRNA"].tolist()
            + top_named_raw["ncRNA"].tolist()
            + top_cis["ncRNA"].tolist()
            + [g for g in lit_ncrnas if g in set(df["ncRNA"])]
        ))
        chosen = df[df["ncRNA"].isin(chosen_genes)].copy()
        chosen["is_top_bulk_hit"] = chosen["ncRNA"].isin(set(top_named_adj["ncRNA"]) | set(top_pos["ncRNA"]) | set(top_neg["ncRNA"])).astype(int)
        chosen["is_lit_bench"] = chosen["ncRNA"].isin(lit_ncrnas).astype(int)

        print(f"\n[{flag} -> {driver}] Top Named Bulk Hits (n_cohorts>=3, consistent adj dir):")
        show_cols = ["ncRNA", "location", "is_same_chr", "n_cohorts", "total_n", "meta_rho_raw", "meta_rho_adj", "meta_fdr_adj", "n_sig_cohorts_adj"]
        print(top_named_adj[show_cols].head(10).to_string(index=False))
        if len(top_neg) > 0:
            print(f"  Top NEGATIVE named hits:")
            print(top_neg[show_cols].head(5).to_string(index=False))
        if len(top_cis) > 0:
            print(f"  Top SAME-CHR (cis) named hits:")
            print(top_cis[show_cols].head(5).to_string(index=False))

        shortlist_rows.append(chosen)

    all_short = pd.concat(shortlist_rows, ignore_index=True)
    all_short.to_csv(RES_TAB / "05_bulk_shortlisted_candidates.csv", index=False)
    # Save unique candidate gene list for R single-cell extraction script
    uniq_genes = sorted(set(all_short["ncRNA"].dropna().astype(str)) | {
        "NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1",
        "HOXA9", "HOXA10", "MEIS1", "PBX3", "NCL", "RPL5", "RPL11", "MYC",
        "MDM2", "CDKN1A", "BAX", "BBC3", "GADD45A", "KIT", "FLT3", "CD34", "MPO", "LYZ", "CD14", "CD3D"
    })
    Path("data/processed/sc_target_genes.txt").write_text("\n".join(uniq_genes), encoding="utf-8")
    print(f"\nSaved {len(uniq_genes)} target genes (candidates + drivers + positive controls) -> data/processed/sc_target_genes.txt")
    return all_short


def test_npm1_myc_ribosome_confounding():
    """Explicitly test whether GAS5/SNHG6/SNHG8/ZFAS1/SNHG16 -> NPM1 correlation is confounded by MYC/Ribosome co-transcription!"""
    print("\n=== NPM1 Special Stress Test: Adjusting for MYC_TARGETS_V1 + Ribosome_Nucleolar Program ===")
    candidates = ["GAS5", "SNHG6", "SNHG8", "ZFAS1", "SNHG16", "SNHG1", "SNHG3", "DANCR", "KTN1-AS1", "MALAT1", "NEAT1", "HOTAIRM1"]
    specs = [
        ("BeatAML2", "beataml2_expr_log2cpm.parquet", "beataml2_meta.parquet", "beataml2_signaling.parquet", "dbgap_rnaseq_sample"),
        ("GSE146173", "gse146173_expr_log2cpm.parquet", "gse146173_meta.parquet", "gse146173_signaling.parquet", "sample_id"),
        ("TCGA_LAML", "tcga_laml_expr_log2tpm.parquet", "tcga_laml_meta.parquet", "tcga_laml_signaling.parquet", "patient_id"),
        ("StJude", "stjude_expr_log2cpm.parquet", "stjude_meta.parquet", "stjude_signaling.parquet", "sampleId"),
    ]
    rows = []
    for cname, ef, mf, sf, idcol in specs:
        expr = pd.read_parquet(PROC / ef)
        meta = pd.read_parquet(PROC / mf).drop_duplicates(idcol).set_index(idcol)
        sig = pd.read_parquet(PROC / sf)
        sub_ids = [s for s in meta.index[meta["NPM1_mut"] == 1] if s in expr.columns]
        y = expr.loc["NPM1", sub_ids].to_numpy(dtype=np.float64)

        # Covariates: cell state/purity ONLY vs cell state + MYC_TARGETS_V1 + SIG_Ribosome_Nucleolar
        cov_base = sig.loc[sub_ids, ["SIG_T_NK_Immune", "SIG_B_Cell", "SIG_Erythroid", "SIG_Myeloid_Mature", "SIG_LSC_Primitive"]].to_numpy(dtype=np.float64)
        cov_full = sig.loc[sub_ids, ["SIG_T_NK_Immune", "SIG_B_Cell", "SIG_Erythroid", "SIG_Myeloid_Mature", "SIG_LSC_Primitive", "HALLMARK_MYC_TARGETS_V1", "SIG_Ribosome_Nucleolar"]].to_numpy(dtype=np.float64)

        def resid(v, C):
            Z = np.column_stack([np.ones(len(v)), C])
            Q, _ = np.linalg.qr(Z)
            return v - Q @ (Q.T @ v)

        y_base = resid(y, cov_base)
        y_full = resid(y, cov_full)
        for g in candidates:
            if g not in expr.index:
                continue
            x = expr.loc[g, sub_ids].to_numpy(dtype=np.float64)
            r0, p0 = stats.spearmanr(x, y)
            r1, p1 = stats.spearmanr(resid(x, cov_base), y_base)
            r2, p2 = stats.spearmanr(resid(x, cov_full), y_full)
            rows.append({
                "cohort": cname, "n": len(sub_ids), "ncRNA": g,
                "rho_raw": r0, "p_raw": p0,
                "rho_adj_cellstate": r1, "p_adj_cellstate": p1,
                "rho_adj_cellstate_MYC_Ribo": r2, "p_adj_cellstate_MYC_Ribo": p2,
            })
    df = pd.DataFrame(rows)
    df.to_csv(RES_TAB / "05b_npm1_myc_ribo_stress_test.csv", index=False)
    summ = df.groupby("ncRNA")[["rho_raw", "rho_adj_cellstate", "rho_adj_cellstate_MYC_Ribo"]].mean().sort_values("rho_raw", ascending=False)
    print(summ.round(3).to_string())


if __name__ == "__main__":
    select_high_confidence_candidates()
    test_npm1_myc_ribosome_confounding()
