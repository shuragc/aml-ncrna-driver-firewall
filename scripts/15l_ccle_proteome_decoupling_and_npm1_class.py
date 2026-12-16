import os, urllib.request, gzip
import numpy as np
import pandas as pd
from scipy import stats

OUT_REPO = r"C:\omics_data_repos\CCLE_Gygi_Proteomics_2020"
BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
PROC = os.path.join(BASE, "data", "processed")
TAB = os.path.join(BASE, "results", "tables")

def download(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        print(f"  [EXISTS] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
        return dest
    print(f"  [GET] {url} -> {dest}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=240) as r, open(dest, "wb") as f:
        while True:
            b = r.read(1024 * 512)
            if not b: break
            f.write(b)
    print(f"  [DONE] {os.path.getsize(dest)/1e6:.2f} MB")
    return dest

# 1. Download paired CCLE 2019 full GENCODE RNA-seq TPM (incl. all lncRNAs) + sample annotations into C:\omics_data_repos
rna_gz = download(
    "https://data.broadinstitute.org/ccle/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz",
    os.path.join(OUT_REPO, "测序数据", "CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz")
)
anno_txt = download(
    "https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt",
    os.path.join(OUT_REPO, "非测序数据", "Cell_lines_annotations_20181226.txt")
)
prot_gz = os.path.join(OUT_REPO, "测序数据", "protein_quant_current_normalized.csv.gz")

# 2. Build Ensembl -> Symbol lookup from our local biotype catalog
bio = pd.read_parquet(os.path.join(PROC, "gene_biotype_catalog.parquet"))
ens2sym = dict(zip(bio["ensembl_gene_id"].astype(str).str.split(".").str[0], bio["gene_symbol"].astype(str)))

DRIVERS = ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "FLT3", "DNMT3A", "IDH1", "IDH2", "HOXA9", "HOXA10", "MEIS1", "BCL2", "MCL1", "MYC", "RPL5", "RPS6"]
NCRNAS = ["NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "SNHG5", "SNHG1", "DANCR",
          "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "PROSER2-AS1", "CASC15",
          "HOTTIP", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "HOTAIRM1", "FGD5-AS1",
          "CKMT2-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "NNT-AS1", "DHRS4-AS1", "LINC-PINT", "MEG3"]
WANT = set(DRIVERS + NCRNAS)

print("\n=== 1. Loading CCLE Paired Proteomics + Full-ncRNA RNA-seq ===")
prot = pd.read_csv(prot_gz, low_memory=False)
tenpx_cols = [c for c in prot.columns if "_TenPx" in c]
# Map TenPx col -> clean CCLE_ID (strip _TenPxXX)
col2ccle = {c: c.rsplit("_TenPx", 1)[0] for c in tenpx_cols}
# Average duplicate TenPx replicates per CCLE_ID if any
prot_sub = prot[prot["Gene_Symbol"].isin(DRIVERS)].copy()
# Pick best quantified row per Gene_Symbol (fewest NaNs across tenpx_cols)
prot_sub["_nn"] = prot_sub[tenpx_cols].notna().sum(axis=1)
prot_sub = prot_sub.sort_values("_nn", ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")[tenpx_cols]
# Rename columns to CCLE_ID and average duplicates
prot_sub.columns = [col2ccle[c] for c in prot_sub.columns]
prot_mat = prot_sub.T.groupby(level=0).mean().T  # genes x CCLE_ID
print(f"Proteomics drivers found ({len(prot_mat)}): {list(prot_mat.index)}")
print(f"Unique cell lines in proteomics: {prot_mat.shape[1]}")

# Stream CCLE RNA-seq TPM keeping ONLY target genes (fast & low memory!)
rna_rows = {}
with gzip.open(rna_gz, "rt", encoding="utf-8", errors="replace") as f:
    header = f.readline().strip().split("\t")
    sample_cols = header[2:]
    for line in f:
        parts = line.split("\t", 2)
        eid = parts[0].split(".")[0]
        sym = ens2sym.get(eid, None)
        if sym in WANT:
            vals = np.fromstring(parts[2], sep="\t")
            if sym in rna_rows:
                rna_rows[sym] = rna_rows[sym] + vals
            else:
                rna_rows[sym] = vals
rna_mat = pd.DataFrame(rna_rows, index=sample_cols).T
rna_mat = np.log2(rna_mat + 1.0)
print(f"RNA-seq target genes extracted: {len(rna_mat)} / {len(WANT)} across {rna_mat.shape[1]} lines")

# Align paired cell lines
common_lines = sorted(set(prot_mat.columns) & set(rna_mat.columns))
anno = pd.read_csv(anno_txt, sep="\t", low_memory=False).set_index("CCLE_ID")
heme_lines = [c for c in common_lines if "HAEMATOPOIETIC" in c.upper()]
myeloid_lines = [c for c in heme_lines if c in anno.index and any(k in str(anno.loc[c, "Hist_Subtype1"]).lower() + " " + str(anno.loc[c, "Histology"]).lower() for k in ["myeloid", "aml", "monocyt", "erythroleuk", "megakaryo", "cml", "promyel"])]
print(f"Paired RNA+Proteome cell lines: Pan-cancer={len(common_lines)}, Hematopoietic={len(heme_lines)}, Myeloid/AML={len(myeloid_lines)}")
print("Myeloid/AML paired lines:", [x.split("_")[0] for x in myeloid_lines])

# 3. Compute Layer F7 Decoupling: (A) Driver mRNA vs Driver Protein; (B) ncRNA -> Driver mRNA vs ncRNA -> Driver Protein
drv_prot_rows = []
for scope_name, lines in [("Myeloid_AML", myeloid_lines), ("Hematopoietic_All", heme_lines), ("PanCancer_CCLE", common_lines)]:
    for d in DRIVERS:
        if d in prot_mat.index and d in rna_mat.index:
            xm = rna_mat.loc[d, lines].values
            xp = prot_mat.loc[d, lines].values
            ok = np.isfinite(xm) & np.isfinite(xp)
            if ok.sum() >= 10:
                r, p = stats.spearmanr(xm[ok], xp[ok])
                drv_prot_rows.append({"scope": scope_name, "driver": d, "n_paired": int(ok.sum()), "rho_mrna_vs_protein": r, "p_mrna_vs_protein": p})
drv_prot_df = pd.DataFrame(drv_prot_rows)
drv_prot_df.to_csv(os.path.join(TAB, "16a_ccle_driver_mrna_vs_protein_coupling.csv"), index=False)
print("\n=== 16a: Driver mRNA vs Quantitative TMT Protein Coupling (Layer F7) ===")
print(drv_prot_df[drv_prot_df["scope"].isin(["Hematopoietic_All", "PanCancer_CCLE"])].pivot(index="driver", columns="scope", values=["n_paired", "rho_mrna_vs_protein"]).round(3).to_string())

# Test key ncRNA -> Driver mRNA vs ncRNA -> Driver Protein pairs!
key_pairs = [
    # NPM1 axis
    ("NPM1", "GAS5", "5'-TOP/Ribo"), ("NPM1", "ZFAS1", "5'-TOP/Ribo"), ("NPM1", "SNHG6", "5'-TOP/Ribo"),
    ("NPM1", "SNHG8", "5'-TOP/Ribo"), ("NPM1", "DANCR", "5'-TOP/Ribo"), ("NPM1", "NEAT1", "SC_State_Axis"),
    ("NPM1", "MALAT1", "SC_State_Axis"), ("NPM1", "CKMT2-AS1", "Global_Promiscuous"), ("NPM1", "HCG18", "Global_Promiscuous"),
    # TP53 axis
    ("TP53", "CKMT2-AS1", "Global_Promiscuous"), ("TP53", "HCG18", "Global_Promiscuous"), ("TP53", "LINC-PINT", "CellSource_Confounded"),
    ("TP53", "ENTPD1-AS1", "Global_Promiscuous"), ("TP53", "MCM3AP-AS1", "Global_Promiscuous"),
    # CBF / RUNX1 axis
    ("RUNX1", "FTX", "t821_SC_TierA"), ("RUNX1", "MIR181A1HG", "t821_SC_TierA"), ("RUNX1", "LINC00649", "Cis_21q22"),
    ("RUNX1", "ENTPD1-AS1", "Global_Promiscuous"), ("RUNX1", "KCNQ1OT1", "t821_SC_TierA"),
    ("CBFB", "HCG18", "Global_Promiscuous"), ("CBFB", "CKMT2-AS1", "Global_Promiscuous"), ("CBFB", "FGD5-AS1", "CBF_Risk"),
    # Other AML drivers & BCL2/MCL1
    ("FLT3", "HCG18", "Global_Promiscuous"), ("DNMT3A", "KCNQ1OT1", "Broad_Module"),
    ("IDH1", "CKMT2-AS1", "Global_Promiscuous"), ("IDH2", "NEAT1", "SC_State_Axis"),
    ("BCL2", "NEAT1", "Therapy_Axis"), ("MCL1", "NEAT1", "Therapy_Axis"), ("BCL2", "GAS5", "5'-TOP/Ribo"),
    ("MYC", "GAS5", "5'-TOP/Ribo"), ("MYC", "NEAT1", "SC_State_Axis"), ("RPL5", "GAS5", "5'-TOP/Ribo"), ("RPL5", "ZFAS1", "5'-TOP/Ribo")
]
pair_rows = []
for scope_name, lines in [("Myeloid_AML", myeloid_lines), ("Hematopoietic_All", heme_lines), ("PanCancer_CCLE", common_lines)]:
    for drv, nc, cls in key_pairs:
        if drv in prot_mat.index and drv in rna_mat.index and nc in rna_mat.index:
            x_nc = rna_mat.loc[nc, lines].values
            y_m  = rna_mat.loc[drv, lines].values
            y_p  = prot_mat.loc[drv, lines].values
            ok = np.isfinite(x_nc) & np.isfinite(y_m) & np.isfinite(y_p)
            if ok.sum() >= 10:
                rm, pm = stats.spearmanr(x_nc[ok], y_m[ok])
                rp, pp = stats.spearmanr(x_nc[ok], y_p[ok])
                pair_rows.append({
                    "scope": scope_name, "driver": drv, "ncRNA": nc, "ncRNA_class": cls,
                    "n_paired": int(ok.sum()),
                    "rho_nc_to_mRNA": rm, "p_nc_to_mRNA": pm,
                    "rho_nc_to_Protein": rp, "p_nc_to_Protein": pp,
                    "attenuation_delta": abs(rm) - abs(rp)
                })
pair_df = pd.DataFrame(pair_rows)
pair_df.to_csv(os.path.join(TAB, "16b_ccle_ncrna_to_mrna_vs_protein_decoupling.csv"), index=False)
print("\n=== 16b: ncRNA -> Driver mRNA vs ncRNA -> Driver PROTEIN Decoupling (Hematopoietic & Pan-Cancer) ===")
for sc in ["Hematopoietic_All", "PanCancer_CCLE"]:
    print(f"\n--- {sc} ---")
    s = pair_df[(pair_df["scope"] == sc) & (pair_df["driver"].isin(["NPM1", "TP53", "RUNX1", "CBFB", "BCL2", "MCL1", "RPL5"]))]
    print(s[["driver", "ncRNA", "ncRNA_class", "n_paired", "rho_nc_to_mRNA", "p_nc_to_mRNA", "rho_nc_to_Protein", "p_nc_to_Protein"]].round(3).to_string(index=False))

# ==============================================================================
# 4. AML_StateSpace_2025 NPM1 Class I vs Class II Molecular Subtype Validation (BeatAML2 n=158 & TCGA n=48)
# ==============================================================================
print("\n=== 2. AML_StateSpace_2025 NPM1 Class I vs Class II Validation (BeatAML2 & TCGA) ===")
ss_dir = r"C:\omics_data_repos\AML_StateSpace_2025\非测序数据\原文及配套资料\repository\R\data"
bm_expr = pd.read_parquet(os.path.join(PROC, "beataml2_expr_log2cpm.parquet"))
bm_meta = pd.read_parquet(os.path.join(PROC, "beataml2_meta.parquet"))
tc_expr = pd.read_parquet(os.path.join(PROC, "tcga_laml_expr_log2tpm.parquet"))

ss_bm = pd.read_csv(os.path.join(ss_dir, "NPM1_survival_data_Beat-AML2.csv"))
ss_tc = pd.read_csv(os.path.join(ss_dir, "NPM1_survival_data_TCGA.csv"))

# Match BeatAML2 SAMPLE_ID to beataml2_expr_log2cpm columns
bm_ov = set(ss_bm["SAMPLE_ID"]) & set(bm_expr.columns)
tc_ov = set(ss_tc["PATIENT_ID"]) & set(tc_expr.columns)
if len(tc_ov) < 10:
    tc_ov = set(ss_tc["SAMPLE_ID"].astype(str).str.slice(0, 12)) & set(tc_expr.columns)
print(f"StateSpace BeatAML2 matched: {len(bm_ov)}/{len(ss_bm)}; TCGA matched: {len(tc_ov)}/{len(ss_tc)}")

cls_rows = []
for cname, sdf, emat, id_mode in [
    ("BeatAML2", ss_bm, bm_expr, "SAMPLE_ID"),
    ("TCGA_LAML", ss_tc, tc_expr, "PATIENT_ID"),
]:
    sdf = sdf.copy()
    sdf["_id"] = sdf[id_mode].astype(str)
    if len(set(sdf["_id"]) & set(emat.columns)) < 10:
        sdf["_id"] = sdf["SAMPLE_ID"].astype(str).str.slice(0, 12)
    sdf = sdf[sdf["_id"].isin(emat.columns) & sdf["NPM1group"].isin(["NPM1 class I", "NPM1 class II"])].drop_duplicates("_id")
    c1 = sdf[sdf["NPM1group"] == "NPM1 class I"]["_id"].tolist()
    c2 = sdf[sdf["NPM1group"] == "NPM1 class II"]["_id"].tolist()
    for g in ["NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "HOXA10-AS", "HOXA9", "MEIS1", "BCL2", "MCL1", "CD14", "LYZ", "LINC00649"]:
        if g not in emat.index: continue
        v1 = emat.loc[g, c1].values.astype(float)
        v2 = emat.loc[g, c2].values.astype(float)
        _, p = stats.mannwhitneyu(v1, v2)
        cls_rows.append({
            "cohort": cname, "gene": g,
            "n_class1_prim": len(v1), "n_class2_mono": len(v2),
            "mean_class1": v1.mean(), "mean_class2": v2.mean(),
            "diff_c2_minus_c1": v2.mean() - v1.mean(), "p_mw": p
        })
cls_df = pd.DataFrame(cls_rows)
cls_df.to_csv(os.path.join(TAB, "15e_statespace_npm1_class1_vs_class2_bulk.csv"), index=False)
print(cls_df.round(4).to_string(index=False))
