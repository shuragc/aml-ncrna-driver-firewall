import os
import gzip
import glob
import numpy as np
import pandas as pd
from scipy import stats

WH = r"D:\onedrive\03-仓储\09_大件"
BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
PROC = os.path.join(BASE, "data", "processed")
TAB = os.path.join(BASE, "results", "tables")

# Build Ensembl -> Symbol lookup from gene_biotype_catalog + GENCODE
bio = pd.read_parquet(os.path.join(PROC, "gene_biotype_catalog.parquet"))
ens2sym = {}
for _, r in bio.dropna(subset=["ensembl_gene_id", "gene_symbol"]).iterrows():
    eid = str(r["ensembl_gene_id"]).split(".")[0]
    ens2sym[eid] = str(r["gene_symbol"])

# Also load BeatAML2 raw symbol/ensembl mapping if needed
TARGETS = [
    # Drivers & pathway markers
    "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FLT3", "DNMT3A", "IDH1", "IDH2",
    "HOXA9", "HOXA10", "HOXA7", "HOXA11", "HOXA13", "MEIS1", "MYC", "BCL2", "MCL1", "CDKN1A", "CD14", "LYZ",
    # Key ncRNAs (cis, SC-validated, MYC/Ribo, state axis, promiscuous)
    "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "SNHG5", "DANCR",
    "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "PROSER2-AS1", "CASC15",
    "HOTTIP", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "HOTAIRM1", "MEIS1-AS3",
    "FGD5-AS1", "CKMT2-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "NNT-AS1", "LINC-PINT", "MEG3",
    "LOC100507463", "LINC00665", "FBXL19-AS1"
]
TARGET_SET = set(TARGETS)

def map_gene(x):
    s = str(x).strip()
    if s in TARGET_SET:
        return s
    # Handle ENSG..._SYMBOL or ENSG...
    if s.startswith("ENSG"):
        base = s.split(".")[0].split("_")[0]
        if base in ens2sym:
            return ens2sym[base]
        if "_" in s:
            return s.split("_", 1)[1]
    return s

def inspect_head(path, n=3):
    print(f"  [HEAD {os.path.basename(path)}]")
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace") as f:
        for i in range(n):
            line = f.readline()
            if not line: break
            print("    ", line.strip()[:150])

all_rows = []

def add_row(study, direction, model_sys, perturbation, contrast, gene, log2fc, pval, padj, ctrl_mean, pert_mean, unit, note=""):
    all_rows.append({
        "study": study, "direction": direction, "model_system": model_sys,
        "perturbation": perturbation, "contrast": contrast, "gene": gene,
        "log2FC": float(log2fc) if pd.notna(log2fc) else np.nan,
        "pvalue": float(pval) if pd.notna(pval) else np.nan,
        "padj": float(padj) if pd.notna(padj) else np.nan,
        "ctrl_expr": float(ctrl_mean) if pd.notna(ctrl_mean) else np.nan,
        "pert_expr": float(pert_mean) if pd.notna(pert_mean) else np.nan,
        "expr_unit": unit, "note": note
    })

# ==============================================================================
# 1. GSE153264: Stengel Mol Cell 2021 — RUNX1-RUNX1T1 dTAG (Kasumi-1 2h/4h/8h/24h + CD34 4h)
# ==============================================================================
print("\n=== 1. GSE153264 (RUNX1-RUNX1T1 dTAG RNA-seq) ===")
d1 = os.path.join(WH, "GSE153264", "测序数据")
for fn, label in [
    ("GSE153264_0hr_v_2hr_gene_exp.diff.gz", "Kasumi1_dTAG_2h_vs_0h"),
    ("GSE153264_0hr_v_4hr_gene_exp.diff.gz", "Kasumi1_dTAG_4h_vs_0h"),
    ("GSE153264_0hr_v_8hr_gene_exp.diff.gz", "Kasumi1_dTAG_8h_vs_0h"),
    ("GSE153264_0hr_v_24hr_gene_exp.diff.gz", "Kasumi1_dTAG_24h_vs_0h"),
    ("GSE153264_CD34_DMSO_v_dTAG-4hr_gene_exp.diff.gz", "CD34_AE_dTAG_4h_vs_DMSO"),
]:
    fp = os.path.join(d1, fn)
    if label == "Kasumi1_dTAG_2h_vs_0h":
        inspect_head(fp, 3)
    df = pd.read_csv(fp, sep="\t")
    # Cuffdiff columns: test_id, gene_id, gene, locus, sample_1, sample_2, status, value_1, value_2, log2(fold_change), test_stat, p_value, q_value, significant
    gcol = "gene" if "gene" in df.columns else df.columns[2]
    df["_g"] = df[gcol].astype(str).str.split(",").str[0].map(map_gene)
    sub = df[df["_g"].isin(TARGET_SET)].copy()
    # Deduplicate by keeping highest max(value_1, value_2)
    sub["_maxv"] = np.maximum(sub["value_1"].astype(float), sub["value_2"].astype(float))
    sub = sub.sort_values("_maxv", ascending=False).drop_duplicates("_g")
    for _, r in sub.iterrows():
        v1, v2 = float(r["value_1"]), float(r["value_2"])
        lfc = float(r["log2(fold_change)"])
        if not np.isfinite(lfc):
            lfc = np.log2((v2 + 0.1) / (v1 + 0.1))
        add_row("GSE153264", "Reverse_Driver_to_ncRNA", "Kasumi-1 / CD34+ t(8;21)",
                "RUNX1-RUNX1T1_dTAG", label, r["_g"], lfc, r["p_value"], r["q_value"],
                v1, v2, "FPKM", f"status={r['status']}")
print("  Extracted GSE153264 rows:", sum(1 for x in all_rows if x["study"] == "GSE153264"))

# ==============================================================================
# 2. GSE196477: Uckelmann Cancer Discov 2023 — OCI-AML3 NPM1c dTAG 6h/24h & Selinexor 6h
# ==============================================================================
print("\n=== 2. GSE196477 (NPM1c dTAG 6h/24h & Selinexor 6h) ===")
d2 = os.path.join(WH, "GSE196477", "测序数据")
f_24h = os.path.join(d2, "GSE196477_OCIAML3_RNAseq_dTAG_24h_differentially_expressed_genes.xlsx")
f_6h = os.path.join(d2, "GSE196477_RNAseq-diffexp_OCIAML3-NPM1c-FKBP12_dTag13_OCIAML3_Selinexor_6h_Supp_S5.xlsx")
for fp, tag in [(f_24h, "24h"), (f_6h, "6h")]:
    xl = pd.ExcelFile(fp)
    print(f"  {tag} sheets:", xl.sheet_names)
    for sh in xl.sheet_names:
        df = pd.read_excel(fp, sheet_name=sh)
        print(f"    sheet '{sh}': shape={df.shape}, cols={list(df.columns)[:10]}")
        # Find symbol / gene / lfc / padj columns
        cols_l = {c: str(c).lower() for c in df.columns}
        g_candidates = [c for c, cl in cols_l.items() if any(k in cl for k in ["symbol", "gene_name", "hgnc", "gene"])]
        lfc_col = next((c for c, cl in cols_l.items() if "log2" in cl or "logfc" in cl or "lfc" in cl), None)
        p_col = next((c for c, cl in cols_l.items() if cl in ["pvalue", "pval", "p.value", "p_value"]), None)
        padj_col = next((c for c, cl in cols_l.items() if "padj" in cl or "fdr" in cl or "adj" in cl or "qval" in cl), None)
        bm_col = next((c for c, cl in cols_l.items() if "basemean" in cl or "aveexpr" in cl), None)
        if not g_candidates or not lfc_col:
            continue
        # Pick best gene column containing TARGET_SET
        best_gc, best_hits = g_candidates[0], -1
        for gc in g_candidates:
            hits = df[gc].astype(str).map(map_gene).isin(TARGET_SET).sum()
            if hits > best_hits:
                best_hits, best_gc = hits, gc
        print(f"      -> using gene={best_gc} (hits={best_hits}), lfc={lfc_col}, padj={padj_col}")
        if best_hits == 0:
            continue
        df["_g"] = df[best_gc].astype(str).map(map_gene)
        sub = df[df["_g"].isin(TARGET_SET)].copy()
        if bm_col:
            sub = sub.sort_values(bm_col, ascending=False).drop_duplicates("_g")
        else:
            sub = sub.drop_duplicates("_g")
        for _, r in sub.iterrows():
            add_row("GSE196477", "Reverse_Driver_to_ncRNA", "OCI-AML3 (NPM1c)",
                    "NPM1c_dTAG_or_Selinexor", f"{tag}_{sh}", r["_g"],
                    r[lfc_col], r[p_col] if p_col else np.nan, r[padj_col] if padj_col else np.nan,
                    r[bm_col] if bm_col else np.nan, np.nan, "DESeq2_baseMean")

# ==============================================================================
# 3. GSE197377: Wang Cancer Discov 2023 — OCI-AML3 NPM1c dTAG & KPT/Selinexor (RSEM TPM/counts)
# ==============================================================================
print("\n=== 3. GSE197377 (Wang 2023 NPM1c dTAG + KPT RSEM) ===")
d3 = os.path.join(WH, "GSE197377", "测序数据", "extracted")
rsem_files = sorted(glob.glob(os.path.join(d3, "*.genes.results.gz")))
if rsem_files:
    inspect_head(rsem_files[0], 3)
    # Load TPM & expected_count for FKBP_DMSO vs FKBP_dTag and O3_DMSO vs O3_KPT
    dfs = {}
    for fp in rsem_files:
        bn = os.path.basename(fp)
        s = pd.read_csv(fp, sep="\t")
        s["_g"] = s["gene_id"].astype(str).map(map_gene)
        s = s.groupby("_g", as_index=True)["TPM"].sum()
        dfs[bn] = s
    mat = pd.DataFrame(dfs).fillna(0.0)
    print(f"  GSE197377 RSEM matrix: {mat.shape}, cols={list(mat.columns)}")
    for cname, c_pat, t_pat in [
        ("OCIAML3_NPM1c_dTAG_vs_DMSO", "FKBP_DMSO", "FKBP_dTag"),
        ("OCIAML3_Selinexor_KPT_vs_DMSO", "O3_DMSO", "O3_KPT"),
    ]:
        cc = [c for c in mat.columns if c_pat in c]
        tc = [c for c in mat.columns if t_pat in c]
        for g in TARGETS:
            if g not in mat.index: continue
            v_c = mat.loc[g, cc].values.astype(float)
            v_t = mat.loc[g, tc].values.astype(float)
            lfc = np.log2((v_t.mean() + 0.1) / (v_c.mean() + 0.1))
            _, p = stats.ttest_ind(np.log2(v_t + 0.1), np.log2(v_c + 0.1), equal_var=False)
            add_row("GSE197377", "Reverse_Driver_to_ncRNA", "OCI-AML3 (NPM1c)",
                    "NPM1c_dTAG_Wang2023", cname, g, lfc, p, np.nan, v_c.mean(), v_t.mean(), "TPM")

# ==============================================================================
# 4. GSE127506: Krivtsov Cancer Cell 2019 — MOLM13 & RS4;11 Menin inhibitor VTP50469 & DOT1L EPZ5676
# ==============================================================================
print("\n=== 4. GSE127506 (Krivtsov 2019 KMT2A-r Menin-i VTP50469) ===")
f4 = os.path.join(WH, "GSE127506", "测序数据", "GSE127506_MOLM13_RS411_EPZ5676_VTP50469_d2_d7_180927_htseq_counts_rmdup.txt.gz")
inspect_head(f4, 3)
df4 = pd.read_csv(f4, sep="\t")
print("  GSE127506 shape:", df4.shape, "cols:", list(df4.columns))
gcol4 = df4.columns[0]
# Check if first column is Ensembl or Symbol
df4["_g"] = df4[gcol4].astype(str).map(map_gene)
# Keep numeric sample columns
num_cols4 = [c for c in df4.columns[1:] if c != "_g" and pd.api.types.is_numeric_dtype(df4[c])]
# Compute CPM across all genes before filtering
lib4 = df4[num_cols4].sum(axis=0)
cpm4 = df4[num_cols4].div(lib4, axis=1) * 1e6
cpm4["_g"] = df4["_g"]
cpm4 = cpm4.groupby("_g")[num_cols4].sum()

# Identify MOLM13 DMSO vs VTP day2 / day7 columns
m_dmso = [c for c in num_cols4 if "MOLM" in c.upper() and ("DMSO" in c.upper() or "CTRL" in c.upper() or "CON" in c.upper())]
m_vtp_d2 = [c for c in num_cols4 if "MOLM" in c.upper() and "VTP" in c.upper() and ("D2" in c.upper() or "DAY2" in c.upper() or "_2_" in c.upper() or "2D" in c.upper())]
m_vtp_d7 = [c for c in num_cols4 if "MOLM" in c.upper() and "VTP" in c.upper() and ("D7" in c.upper() or "DAY7" in c.upper() or "_7_" in c.upper() or "7D" in c.upper())]
m_epz = [c for c in num_cols4 if "MOLM" in c.upper() and "EPZ" in c.upper()]
print(f"  MOLM13 DMSO={m_dmso}, VTP_d2={m_vtp_d2}, VTP_d7={m_vtp_d7}, EPZ={m_epz}")
for cname, cc, tc in [
    ("MOLM13_Menin_VTP50469_d2_vs_DMSO", [c for c in m_dmso if "2" in c] or m_dmso, m_vtp_d2),
    ("MOLM13_Menin_VTP50469_d7_vs_DMSO", [c for c in m_dmso if "7" in c] or m_dmso, m_vtp_d7),
]:
    if cc and tc:
        for g in TARGETS:
            if g not in cpm4.index: continue
            vc = cpm4.loc[g, cc].values.astype(float)
            vt = cpm4.loc[g, tc].values.astype(float)
            lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
            _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False) if len(vc) >= 2 and len(vt) >= 2 else (np.nan, np.nan)
            add_row("GSE127506", "Reverse_Driver_to_ncRNA", "MOLM13 (KMT2A-AF9)",
                    "Menin_inhibitor_VTP50469", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "CPM")

# ==============================================================================
# 5. GSE114981: Luo Cancer Cell 2019 — MOLM13 HOTTIP CRISPR KO & VP160 Activation
# ==============================================================================
print("\n=== 5. GSE114981 (Luo 2019 MOLM13 HOTTIP KO & VP160) ===")
d5 = os.path.join(WH, "GSE114981", "测序数据", "extracted")
f5_list = [
    ("WT1", "GSM3161912_WT-RNA-seq-1_FPKM.txt.gz"),
    ("WT2", "GSM3161913_WT-RNA-seq-2_FPKM.txt.gz"),
    ("KO1", "GSM3161914_HOTTIP-KO-RNA-seq-1_FPKM.txt.gz"),
    ("KO2", "GSM3161915_HOTTIP-KO-RNA-seq-2_FPKM.txt.gz"),
    ("VP1", "GSM3161916_HOTTIP-VP160-RNA-seq-1_FPKM.txt.gz"),
    ("VP2", "GSM3161917_HOTTIP-VP160-RNA-seq-2_FPKM.txt.gz"),
]
inspect_head(os.path.join(d5, f5_list[0][1]), 3)
dfs5 = {}
for tag, fn in f5_list:
    fp = os.path.join(d5, fn)
    s = pd.read_csv(fp, sep="\t")
    # Identify gene & FPKM column
    gc = next((c for c in s.columns if "gene" in c.lower() or "symbol" in c.lower() or "short" in c.lower()), s.columns[0])
    fc = next((c for c in s.columns if "fpkm" in c.lower() or "tpm" in c.lower()), s.columns[-1])
    s["_g"] = s[gc].astype(str).map(map_gene)
    dfs5[tag] = s.groupby("_g")[fc].sum()
mat5 = pd.DataFrame(dfs5).fillna(0.0)
print(f"  GSE114981 matrix: {mat5.shape}, targets found: {len(set(mat5.index) & TARGET_SET)}")
for cname, cc, tc in [
    ("MOLM13_HOTTIP_KO_vs_WT", ["WT1", "WT2"], ["KO1", "KO2"]),
    ("MOLM13_HOTTIP_VP160_vs_WT", ["WT1", "WT2"], ["VP1", "VP2"]),
]:
    for g in TARGETS:
        if g not in mat5.index: continue
        vc = mat5.loc[g, cc].values.astype(float)
        vt = mat5.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.05) / (vc.mean() + 0.05))
        _, p = stats.ttest_ind(np.log2(vt + 0.05), np.log2(vc + 0.05), equal_var=False)
        add_row("GSE114981", "Forward_ncRNA_to_mRNA", "MOLM13 (KMT2A-AF9)",
                "HOTTIP_KO_or_VP160", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "FPKM")

# ==============================================================================
# 6. GSE309556: NEAT1 Gapmer ASO Knockdown RNA-seq (n=3 vs 3)
# ==============================================================================
print("\n=== 6. GSE309556 (NEAT1 Gapmer ASO KD) ===")
d6 = os.path.join(WH, "GSE309556", "测序数据", "extracted")
f6s = sorted(glob.glob(os.path.join(d6, "*.txt.gz")))
inspect_head(f6s[0], 5)
dfs6 = {}
for fp in f6s:
    bn = os.path.basename(fp)
    # Detect header / comment lines (featureCounts or HTSeq)
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
    skip = 1 if first.startswith("#") else 0
    s = pd.read_csv(fp, sep="\t", skiprows=skip, header=0 if "gene" in first.lower() or first.startswith("#") else None)
    if s.shape[1] == 2:
        s.columns = ["gene_id", "count"]
    else:
        s = s.rename(columns={s.columns[0]: "gene_id", s.columns[-1]: "count"})
    s = s[~s["gene_id"].astype(str).str.startswith("__")]
    s["_g"] = s["gene_id"].astype(str).map(map_gene)
    s["count"] = pd.to_numeric(s["count"], errors="coerce").fillna(0.0)
    dfs6[bn] = s.groupby("_g")["count"].sum()
mat6 = pd.DataFrame(dfs6).fillna(0.0)
lib6 = mat6.sum(axis=0)
cpm6 = mat6.div(lib6, axis=1) * 1e6
cc6 = [c for c in cpm6.columns if "ctrl" in c.lower()]
tc6 = [c for c in cpm6.columns if "neat1" in c.lower()]
print(f"  GSE309556 CPM matrix: {cpm6.shape}, ctrl={len(cc6)}, neat1={len(tc6)}, targets={len(set(cpm6.index) & TARGET_SET)}")
for g in TARGETS:
    if g not in cpm6.index: continue
    vc = cpm6.loc[g, cc6].values.astype(float)
    vt = cpm6.loc[g, tc6].values.astype(float)
    lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
    _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
    add_row("GSE309556", "Forward_ncRNA_to_mRNA", "HeLa (NEAT1 Gapmer ASO)",
            "NEAT1_Gapmer_KD", "NEAT1_ASO_vs_Ctrl", g, lfc, p, np.nan, vc.mean(), vt.mean(), "CPM")

# ==============================================================================
# 7. GSE129624: GAS5 siRNA Knockdown RNA-seq
# ==============================================================================
print("\n=== 7. GSE129624 (GAS5 siRNA KD) ===")
f7 = os.path.join(WH, "GSE129624", "测序数据", "GSE129624_nc-vs-GAS5.mRNA.annot-PROCESSING_DATA.txt.gz")
inspect_head(f7, 3)
df7 = pd.read_csv(f7, sep="\t", low_memory=False)
print("  GSE129624 shape:", df7.shape, "cols:", list(df7.columns)[:15])
gcol7 = next((c for c in df7.columns if "symbol" in c.lower() or "gene_name" in c.lower() or c.lower() == "gene"), df7.columns[0])
lfc7 = next((c for c in df7.columns if "log2" in c.lower() or "logfc" in c.lower()), None)
p7 = next((c for c in df7.columns if c.lower() in ["pval", "pvalue", "p_value", "p.value"]), None)
padj7 = next((c for c in df7.columns if "padj" in c.lower() or "fdr" in c.lower() or "qval" in c.lower()), None)
print(f"  Using gcol={gcol7}, lfc={lfc7}, p={p7}, padj={padj7}")
df7["_g"] = df7[gcol7].astype(str).map(map_gene)
sub7 = df7[df7["_g"].isin(TARGET_SET)].copy()
# Find FPKM/count columns for ctrl & GAS5
c7_cols = [c for c in df7.columns if "nc" in c.lower() and ("fpkm" in c.lower() or "count" in c.lower() or "tpm" in c.lower())]
t7_cols = [c for c in df7.columns if "gas5" in c.lower() and ("fpkm" in c.lower() or "count" in c.lower() or "tpm" in c.lower())]
if lfc7 is not None:
    sub7 = sub7.drop_duplicates("_g")
    for _, r in sub7.iterrows():
        cmean = float(np.mean([float(r[c]) for c in c7_cols])) if c7_cols else np.nan
        tmean = float(np.mean([float(r[c]) for c in t7_cols])) if t7_cols else np.nan
        add_row("GSE129624", "Forward_ncRNA_to_mRNA", "Human cells (GAS5 siRNA)",
                "GAS5_siRNA_KD", "siGAS5_vs_siNC", r["_g"], r[lfc7],
                r[p7] if p7 else np.nan, r[padj7] if padj7 else np.nan, cmean, tmean, "Processed_DEG")

# ==============================================================================
# 8. GSE168444: Center-of-HOXA cis-lncRNA Knockdown (HOXA-AS3 / HOXA10-AS)
# ==============================================================================
print("\n=== 8. GSE168444 (HOXA-center cis lncRNA siRNA KD) ===")
d8 = os.path.join(WH, "GSE168444", "测序数据", "extracted")
f8s = sorted(glob.glob(os.path.join(d8, "*.txt.gz")))
inspect_head(f8s[0], 3)
dfs8 = {}
for fp in f8s:
    bn = os.path.basename(fp)
    s = pd.read_csv(fp, sep="\t")
    s["_g"] = s[s.columns[0]].astype(str).map(map_gene)
    fc = "TPM" if "TPM" in s.columns else ("FPKM" if "FPKM" in s.columns else s.columns[-1])
    dfs8[bn] = s.groupby("_g")[fc].sum()
mat8 = pd.DataFrame(dfs8).fillna(0.0)
cc8 = [c for c in mat8.columns if "_NT_" in c]
ta8 = [c for c in mat8.columns if "_siA_" in c]
tb8 = [c for c in mat8.columns if "_siB_" in c]
print(f"  GSE168444 matrix: {mat8.shape}, NT={len(cc8)}, siA={len(ta8)}, siB={len(tb8)}, targets={len(set(mat8.index) & TARGET_SET)}")
for cname, tc in [("HOXA_AS3_siA_vs_NT", ta8), ("HOXA_AS3_siB_vs_NT", tb8)]:
    for g in TARGETS:
        if g not in mat8.index: continue
        vc = mat8.loc[g, cc8].values.astype(float)
        vt = mat8.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
        _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
        add_row("GSE168444", "Forward_ncRNA_to_mRNA", "HT29 (HOXA-AS3 siRNA)",
                "HOXA_AS3_siRNA_KD", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "TPM")

res = pd.DataFrame(all_rows)
res.to_csv(os.path.join(TAB, "14_causal_perturbation_benchmark.csv"), index=False)
print(f"\nSaved 14_causal_perturbation_benchmark.csv: {res.shape}")

# Print crisp key findings per experiment!
print("\n================ KEY CAUSAL PERTURBATION READOUTS ================")
for (st, ct), grp in res.groupby(["study", "contrast"]):
    focus_genes = {
        "GSE153264": ["RUNX1", "RUNX1T1", "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "CASC15", "PROSER2-AS1", "NEAT1", "MYC"],
        "GSE196477": ["NPM1", "HOXA9", "HOXA10", "HOXA10-AS", "MEIS1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "MYC", "CD14"],
        "GSE197377": ["NPM1", "HOXA9", "HOXA10", "HOXA10-AS", "MEIS1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "MYC", "CD14"],
        "GSE127506": ["HOXA9", "HOXA10", "MEIS1", "HOXA10-AS", "HOXA-AS3", "HOXA-AS2", "HOTAIRM1", "HOTTIP", "MEIS1-AS3", "LINC00649", "NEAT1", "NPM1"],
        "GSE114981": ["HOTTIP", "HOXA13", "HOXA11", "HOXA10", "HOXA9", "HOXA7", "HOXA10-AS", "MEIS1", "NPM1", "TP53", "RUNX1", "CBFB"],
        "GSE309556": ["NEAT1", "MALAT1", "NPM1", "MYC", "TP53", "BCL2", "MCL1", "GAS5", "RUNX1", "CBFB"],
        "GSE129624": ["GAS5", "NPM1", "MYC", "TP53", "NEAT1", "ZFAS1", "SNHG6", "RUNX1", "CBFB"],
        "GSE168444": ["HOXA-AS3", "HOXA10-AS", "HOXA9", "HOXA10", "HOXA7", "MEIS1", "NPM1", "TP53", "RUNX1", "CBFB"],
    }.get(st, TARGETS[:12])
    sub = grp[grp["gene"].isin(focus_genes)].copy()
    sub["ord"] = sub["gene"].map({g: i for i, g in enumerate(focus_genes)})
    sub = sub.sort_values("ord")
    print(f"\n--- {st} | {ct} ---")
    for _, r in sub.iterrows():
        pstr = f"padj={r['padj']:.3g}" if pd.notna(r["padj"]) else (f"p={r['pvalue']:.3g}" if pd.notna(r["pvalue"]) else "p=NA")
        print(f"  {r['gene']:14s}: log2FC={r['log2FC']:+6.3f} | {pstr:14s} | ctrl={r['ctrl_expr']:8.2f} -> pert={r['pert_expr']:8.2f} ({r['expr_unit']})")
