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

# 1. Build comprehensive Symbol / Ensembl / Entrez / Alias lookup from local HGNC + biotype catalog
hgnc_files = glob.glob(os.path.join(WH, "HGNC", "**", "*"), recursive=True)
print("HGNC files:", [os.path.basename(x) for x in hgnc_files if os.path.isfile(x)][:10])

entrez2sym = {}
alias2sym = {}
ens2sym = {}

bio = pd.read_parquet(os.path.join(PROC, "gene_biotype_catalog.parquet"))
for _, r in bio.dropna(subset=["ensembl_gene_id", "gene_symbol"]).iterrows():
    ens2sym[str(r["ensembl_gene_id"]).split(".")[0]] = str(r["gene_symbol"])

# Load HGNC complete set (tsv or txt)
hgnc_tsv = next((x for x in hgnc_files if os.path.isfile(x) and ("complete_set" in x.lower() or x.endswith((".tsv", ".txt"))) and os.path.getsize(x) > 1e6), None)
if hgnc_tsv:
    print("Loading HGNC table:", hgnc_tsv)
    hdf = pd.read_csv(hgnc_tsv, sep="\t", low_memory=False)
    print("HGNC shape:", hdf.shape, "cols:", list(hdf.columns)[:15])
    sym_c = next((c for c in hdf.columns if c.lower() == "symbol"), hdf.columns[1])
    ent_c = next((c for c in hdf.columns if "entrez" in c.lower()), None)
    ens_c = next((c for c in hdf.columns if "ensembl" in c.lower()), None)
    prev_c = next((c for c in hdf.columns if "prev_symbol" in c.lower()), None)
    ali_c = next((c for c in hdf.columns if "alias_symbol" in c.lower()), None)
    for _, r in hdf.iterrows():
        sym = str(r[sym_c]).strip()
        if not sym or sym == "nan": continue
        if ent_c and pd.notna(r[ent_c]):
            entrez2sym[str(int(float(r[ent_c])))] = sym
        if ens_c and pd.notna(r[ens_c]):
            ens2sym[str(r[ens_c]).split(".")[0]] = sym
        for ac in [prev_c, ali_c]:
            if ac and pd.notna(r[ac]):
                for tok in str(r[ac]).replace('"', '').split("|"):
                    tok = tok.strip()
                    if tok and tok not in alias2sym:
                        alias2sym[tok] = sym

TARGETS = [
    # Drivers & pathway markers
    "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "FLT3", "DNMT3A", "IDH1", "IDH2",
    "HOXA9", "HOXA10", "HOXA7", "HOXA11", "HOXA13", "HOXA5", "MEIS1", "MYC", "BCL2", "MCL1",
    "CDKN1A", "CD14", "LYZ", "MPO", "CDK6", "PBX3",
    # Key ncRNAs
    "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "SNHG5", "SNHG1", "DANCR",
    "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "PROSER2-AS1", "CASC15",
    "HOTTIP", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "HOTAIRM1", "MEIS1-AS3",
    "FGD5-AS1", "CKMT2-AS1", "HCG18", "MCM3AP-AS1", "OIP5-AS1", "NNT-AS1", "LINC-PINT", "MEG3",
    "LINC00665", "FBXL19-AS1", "HOTAIR"
]
TARGET_SET = set(TARGETS)
# Explicit RefSeq/hg19 aliases for key ncRNAs
manual_aliases = {
    "LOC100131234": "MIR181A1HG", "MONC": "MIR181A1HG",
    "FLJ22536": "CASC15", "LINC00340": "CASC15",
    "LOC100507463": "ENTPD1-AS1", "C10orf131": "ENTPD1-AS1",
    "C21orf91-OT1": "LINC00649", "LOC100129028": "LINC00649", "AP000275.65": "LINC00649",
    "LOC100506474": "PROSER2-AS1", "C10orf114": "PROSER2-AS1",
    "HOXA10-HOXA9": "HOXA10-AS", "HOXA-AS4": "HOXA10-AS", "LOC100133311": "HOXA10-AS",
    "C20orf199": "ZFAS1", "ZNFX1-AS1": "ZFAS1", "NCRNA00275": "ZFAS1",
    "UHG": "SNHG1", "LINC00057": "SNHG1", "U50HG": "SNHG5", "U87HG": "SNHG6",
    "MGC10471": "LINC-PINT", "FLJ43663": "LINC-PINT",
    "LINC00084": "NEAT1", "MENepsilon": "NEAT1", "VINC": "NEAT1",
}
alias2sym.update(manual_aliases)

def map_gene(x):
    s = str(x).strip()
    if s in TARGET_SET:
        return s
    if s.isdigit() and s in entrez2sym:
        return entrez2sym[s]
    if s.startswith("ENSG"):
        base = s.split(".")[0].split("_")[0]
        if base in ens2sym:
            return ens2sym[base]
        if "_" in s:
            cand = s.split("_", 1)[1]
            return alias2sym.get(cand, cand)
    if s in alias2sym:
        return alias2sym[s]
    return s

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
# 1. GSE153264: Stengel Mol Cell 2021 — RUNX1-RUNX1T1 dTAG (Kasumi-1 2/4/8/24h + CD34 4h)
# ==============================================================================
d1 = os.path.join(WH, "GSE153264", "测序数据")
# Also inspect which locus matches chr21:35250000-35350000 (LINC00649!) or chr1:198790000-198860000 (MIR181A1HG!) in Cuffdiff
for fn, label in [
    ("GSE153264_0hr_v_2hr_gene_exp.diff.gz", "Kasumi1_dTAG_2h_vs_0h"),
    ("GSE153264_0hr_v_4hr_gene_exp.diff.gz", "Kasumi1_dTAG_4h_vs_0h"),
    ("GSE153264_0hr_v_8hr_gene_exp.diff.gz", "Kasumi1_dTAG_8h_vs_0h"),
    ("GSE153264_0hr_v_24hr_gene_exp.diff.gz", "Kasumi1_dTAG_24h_vs_0h"),
    ("GSE153264_CD34_DMSO_v_dTAG-4hr_gene_exp.diff.gz", "CD34_AE_dTAG_4h_vs_DMSO"),
]:
    df = pd.read_csv(os.path.join(d1, fn), sep="\t")
    df["_g"] = df["gene"].astype(str).str.split(",").str[0].map(map_gene)
    sub = df[df["_g"].isin(TARGET_SET)].copy()
    sub["_maxv"] = np.maximum(sub["value_1"].astype(float), sub["value_2"].astype(float))
    sub = sub.sort_values("_maxv", ascending=False).drop_duplicates("_g")
    for _, r in sub.iterrows():
        v1, v2 = float(r["value_1"]), float(r["value_2"])
        lfc = float(r["log2(fold_change)"])
        if not np.isfinite(lfc):
            lfc = np.log2((v2 + 0.1) / (v1 + 0.1))
        add_row("GSE153264", "Reverse_Driver_to_ncRNA", "Kasumi-1 / CD34+ t(8;21)",
                "RUNX1-RUNX1T1_dTAG", label, r["_g"], lfc, r["p_value"], r["q_value"],
                v1, v2, "FPKM", f"orig={r['gene']}")

# ==============================================================================
# 2. GSE196477: Uckelmann Cancer Discov 2023 — OCI-AML3 NPM1c dTAG 3h/24h & Selinexor 6h
# ==============================================================================
d2 = os.path.join(WH, "GSE196477", "测序数据")
# 24h file
df24 = pd.read_excel(os.path.join(d2, "GSE196477_OCIAML3_RNAseq_dTAG_24h_differentially_expressed_genes.xlsx"))
df24["_g"] = df24["name"].astype(str).map(map_gene)
for _, r in df24[df24["_g"].isin(TARGET_SET)].drop_duplicates("_g").iterrows():
    add_row("GSE196477", "Reverse_Driver_to_ncRNA", "OCI-AML3 (NPM1c)",
            "NPM1c_dTAG_Uckelmann2023", "OCIAML3_dTAG_24h_DEGlist", r["_g"],
            r["log2FoldChange"], r["pvalue"], r["padj"], np.nan, np.nan, "DESeq2_DEG")

# Table S5 (3h dTAG, 24h dTAG, 6h Selinexor) - inspect first 5 rows to find header
s5_raw = pd.read_excel(os.path.join(d2, "GSE196477_RNAseq-diffexp_OCIAML3-NPM1c-FKBP12_dTag13_OCIAML3_Selinexor_6h_Supp_S5.xlsx"), header=None)
print("\nGSE196477 Table S5 top 5 rows:")
print(s5_raw.head(5).to_string())
# Row 1 or 2 has headers
hdr_idx = None
for i in range(6):
    row_s = " ".join(str(x).lower() for x in s5_raw.iloc[i].values)
    if "log2" in row_s or "padj" in row_s or "gene" in row_s or "symbol" in row_s:
        hdr_idx = i
        break
if hdr_idx is not None:
    s5 = s5_raw.iloc[hdr_idx + 1:].copy()
    s5.columns = [str(x).strip() for x in s5_raw.iloc[hdr_idx].values]
    # Check if row hdr_idx-1 has group labels (3h / 24h / Selinexor)
    top_hdr = [str(x).strip() for x in s5_raw.iloc[max(hdr_idx - 1, 0)].values]
    print("Table S5 parsed header:", list(s5.columns))
    print("Table S5 upper header:", top_hdr)
    s5["_g"] = s5.iloc[:, 0].astype(str).map(map_gene)
    sub5 = s5[s5["_g"].isin(TARGET_SET)].drop_duplicates("_g")
    # Identify each log2FC column and its adjacent padj/pvalue
    for ci, cname in enumerate(s5.columns):
        if "log2" in cname.lower() or "lfc" in cname.lower() or "fc" in cname.lower():
            # Build unique contrast label using upper header if present
            grp_lbl = top_hdr[ci] if ci < len(top_hdr) and top_hdr[ci] != "nan" else ""
            if not grp_lbl and ci > 0 and top_hdr[ci - 1] != "nan":
                grp_lbl = top_hdr[ci - 1]
            contrast_lbl = f"S5_col{ci}_{grp_lbl}_{cname}".replace(" ", "_")
            # Look for padj within next 2 columns
            padj_ci = next((j for j in range(ci + 1, min(ci + 4, len(s5.columns))) if "padj" in s5.columns[j].lower() or "fdr" in s5.columns[j].lower()), None)
            p_ci = next((j for j in range(ci + 1, min(ci + 3, len(s5.columns))) if "pval" in s5.columns[j].lower() or s5.columns[j].lower() == "p"), None)
            for _, r in sub5.iterrows():
                val = pd.to_numeric(r.iloc[ci], errors="coerce")
                pv = pd.to_numeric(r.iloc[p_ci], errors="coerce") if p_ci is not None else np.nan
                qv = pd.to_numeric(r.iloc[padj_ci], errors="coerce") if padj_ci is not None else np.nan
                if pd.notna(val):
                    add_row("GSE196477", "Reverse_Driver_to_ncRNA", "OCI-AML3 (NPM1c)",
                            "NPM1c_dTAG_or_Selinexor", contrast_lbl, r["_g"], val, pv, qv, np.nan, np.nan, "DESeq2")

# ==============================================================================
# 3. GSE197377: Wang Cancer Discov 2023 — OCI-AML3 NPM1c dTAG & Selinexor (Entrez RSEM + DESeq2 counts)
# ==============================================================================
d3 = os.path.join(WH, "GSE197377", "测序数据", "extracted")
rsem_files = sorted(glob.glob(os.path.join(d3, "*.genes.results.gz")))
dfs3 = {}
for fp in rsem_files:
    bn = os.path.basename(fp)
    s = pd.read_csv(fp, sep="\t")
    s["_g"] = s["gene_id"].astype(str).map(map_gene)
    dfs3[bn] = s.groupby("_g")["TPM"].sum()
mat3 = pd.DataFrame(dfs3).fillna(0.0)
print(f"\nGSE197377 RSEM mapped targets: {len(set(mat3.index) & TARGET_SET)} / {len(TARGET_SET)}")
for cname, c_pat, t_pat in [
    ("OCIAML3_NPM1c_dTAG_vs_DMSO", "FKBP_DMSO", "FKBP_dTag"),
    ("OCIAML3_Selinexor_KPT_vs_DMSO", "O3_DMSO", "O3_KPT"),
]:
    cc = [c for c in mat3.columns if c_pat in c]
    tc = [c for c in mat3.columns if t_pat in c]
    for g in TARGETS:
        if g not in mat3.index: continue
        vc = mat3.loc[g, cc].values.astype(float)
        vt = mat3.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
        _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
        add_row("GSE197377", "Reverse_Driver_to_ncRNA", "OCI-AML3 (NPM1c)",
                "NPM1c_dTAG_Wang2023", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "TPM")

# ==============================================================================
# 4. GSE127506: Krivtsov Cancer Cell 2019 — MOLM13 Menin-i VTP50469 (d2 & d7) + DOT1L-i EPZ5676 (d7)
# ==============================================================================
f4 = os.path.join(WH, "GSE127506", "测序数据", "GSE127506_MOLM13_RS411_EPZ5676_VTP50469_d2_d7_180927_htseq_counts_rmdup.txt.gz")
df4 = pd.read_csv(f4, sep="\t")
df4["_g"] = df4.iloc[:, 0].astype(str).map(map_gene)
num4 = [c for c in df4.columns[1:] if c != "_g" and pd.api.types.is_numeric_dtype(df4[c])]
cpm4 = df4[num4].div(df4[num4].sum(axis=0), axis=1) * 1e6
cpm4["_g"] = df4["_g"]
cpm4 = cpm4.groupby("_g")[num4].sum()
for cname, c_pat, t_pat in [
    ("MOLM13_Menin_VTP50469_d2_vs_DMSO", "MOLM13_RNA_DMSO_d2", "MOLM13_RNA_VTP50469_330nM_d2"),
    ("MOLM13_Menin_VTP50469_d7_vs_DMSO", "MOLM13_RNA_DMSO_d7", "MOLM13_RNA_VTP50469_330nM_d7"),
    ("MOLM13_DOT1L_EPZ5676_d7_vs_DMSO", "MOLM13_RNA_DMSO_d7", "MOLM13_RNA_EPZ5676_1uM_d7"),
]:
    cc = [c for c in num4 if c_pat in c]
    tc = [c for c in num4 if t_pat in c]
    for g in TARGETS:
        if g not in cpm4.index: continue
        vc = cpm4.loc[g, cc].values.astype(float)
        vt = cpm4.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
        _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
        add_row("GSE127506", "Reverse_Driver_to_ncRNA", "MOLM13 (KMT2A-AF9)",
                "Menin_or_DOT1L_Inhibitor", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "CPM")

# ==============================================================================
# 5. GSE114981: Luo Cancer Cell 2019 — MOLM13 HOTTIP CRISPR KO & VP160 Activation
# ==============================================================================
d5 = os.path.join(WH, "GSE114981", "测序数据", "extracted")
dfs5 = {}
for tag, fn in [
    ("WT1", "GSM3161912_WT-RNA-seq-1_FPKM.txt.gz"), ("WT2", "GSM3161913_WT-RNA-seq-2_FPKM.txt.gz"),
    ("KO1", "GSM3161914_HOTTIP-KO-RNA-seq-1_FPKM.txt.gz"), ("KO2", "GSM3161915_HOTTIP-KO-RNA-seq-2_FPKM.txt.gz"),
    ("VP1", "GSM3161916_HOTTIP-VP160-RNA-seq-1_FPKM.txt.gz"), ("VP2", "GSM3161917_HOTTIP-VP160-RNA-seq-2_FPKM.txt.gz"),
]:
    s = pd.read_csv(os.path.join(d5, fn), sep="\t")
    s["_g"] = s.iloc[:, 0].astype(str).map(map_gene)
    dfs5[tag] = s.groupby("_g")[s.columns[1]].sum()
mat5 = pd.DataFrame(dfs5).fillna(0.0)
for cname, cc, tc in [("MOLM13_HOTTIP_KO_vs_WT", ["WT1", "WT2"], ["KO1", "KO2"]),
                      ("MOLM13_HOTTIP_VP160_vs_WT", ["WT1", "WT2"], ["VP1", "VP2"])]:
    for g in TARGETS:
        if g not in mat5.index: continue
        vc = mat5.loc[g, cc].values.astype(float)
        vt = mat5.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.05) / (vc.mean() + 0.05))
        _, p = stats.ttest_ind(np.log2(vt + 0.05), np.log2(vc + 0.05), equal_var=False)
        add_row("GSE114981", "Forward_ncRNA_to_mRNA", "MOLM13 (KMT2A-AF9)",
                "HOTTIP_KO_or_VP160", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "FPKM")

# ==============================================================================
# 6. GSE309556: NEAT1 Gapmer ASO KD
# ==============================================================================
d6 = os.path.join(WH, "GSE309556", "测序数据", "extracted")
dfs6 = {}
for fp in sorted(glob.glob(os.path.join(d6, "*.txt.gz"))):
    s = pd.read_csv(fp, sep="\t", header=None, names=["gene_id", "count"])
    s = s[~s["gene_id"].astype(str).str.startswith("__")]
    s["_g"] = s["gene_id"].astype(str).map(map_gene)
    dfs6[os.path.basename(fp)] = s.groupby("_g")["count"].sum()
mat6 = pd.DataFrame(dfs6).fillna(0.0)
cpm6 = mat6.div(mat6.sum(axis=0), axis=1) * 1e6
cc6 = [c for c in cpm6.columns if "ctrl" in c.lower()]
tc6 = [c for c in cpm6.columns if "neat1" in c.lower()]
for g in TARGETS:
    if g not in cpm6.index: continue
    vc, vt = cpm6.loc[g, cc6].values.astype(float), cpm6.loc[g, tc6].values.astype(float)
    lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
    _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
    add_row("GSE309556", "Forward_ncRNA_to_mRNA", "HeLa (NEAT1 Gapmer ASO)",
            "NEAT1_Gapmer_KD", "NEAT1_ASO_vs_Ctrl", g, lfc, p, np.nan, vc.mean(), vt.mean(), "CPM")

# ==============================================================================
# 7. GSE129624: GAS5 siRNA KD (gene-level summed from transcripts!)
# ==============================================================================
f7 = os.path.join(WH, "GSE129624", "测序数据", "GSE129624_nc-vs-GAS5.mRNA.annot-PROCESSING_DATA.txt.gz")
df7 = pd.read_csv(f7, sep="\t", low_memory=False)
df7["_g"] = df7["Symbol"].astype(str).map(map_gene)
# Gene-level sum of FPKM across isoforms + keep primary isoform padj
sub7 = df7[df7["_g"].isin(TARGET_SET)].copy()
sub7["nc_fpkm"] = pd.to_numeric(sub7["nc_fpkm"], errors="coerce").fillna(0.0)
sub7["GAS5_fpkm"] = pd.to_numeric(sub7["GAS5_fpkm"], errors="coerce").fillna(0.0)
g7 = sub7.groupby("_g").agg(
    nc_fpkm=("nc_fpkm", "sum"),
    gas5_fpkm=("GAS5_fpkm", "sum"),
    min_fdr=("FDR", "min"),
    min_p=("Pvalue", "min"),
).reset_index()
for _, r in g7.iterrows():
    lfc = np.log2((r["gas5_fpkm"] + 0.1) / (r["nc_fpkm"] + 0.1))
    add_row("GSE129624", "Forward_ncRNA_to_mRNA", "Human cells (GAS5 siRNA)",
            "GAS5_siRNA_KD", "siGAS5_vs_siNC_GeneSum", r["_g"], lfc, r["min_p"], r["min_fdr"],
            r["nc_fpkm"], r["gas5_fpkm"], "FPKM_sum")

# ==============================================================================
# 8. GSE168444: Center-of-HOXA cis-lncRNA KD (HOXA-AS3 siRNA, Entrez RSEM!)
# ==============================================================================
d8 = os.path.join(WH, "GSE168444", "测序数据", "extracted")
dfs8 = {}
for fp in sorted(glob.glob(os.path.join(d8, "*.txt.gz"))):
    s = pd.read_csv(fp, sep="\t")
    s["_g"] = s["gene_id"].astype(str).map(map_gene)
    dfs8[os.path.basename(fp)] = s.groupby("_g")["TPM"].sum()
mat8 = pd.DataFrame(dfs8).fillna(0.0)
print(f"GSE168444 RSEM mapped targets: {len(set(mat8.index) & TARGET_SET)} / {len(TARGET_SET)}")
cc8 = [c for c in mat8.columns if "_NT_" in c]
ta8 = [c for c in mat8.columns if "_siA_" in c]
tb8 = [c for c in mat8.columns if "_siB_" in c]
for cname, tc in [("HOXA_AS3_siA_vs_NT", ta8), ("HOXA_AS3_siB_vs_NT", tb8)]:
    for g in TARGETS:
        if g not in mat8.index: continue
        vc, vt = mat8.loc[g, cc8].values.astype(float), mat8.loc[g, tc].values.astype(float)
        lfc = np.log2((vt.mean() + 0.1) / (vc.mean() + 0.1))
        _, p = stats.ttest_ind(np.log2(vt + 0.1), np.log2(vc + 0.1), equal_var=False)
        add_row("GSE168444", "Forward_ncRNA_to_mRNA", "HT29 (HOXA-AS3 siRNA)",
                "HOXA_AS3_siRNA_KD", cname, g, lfc, p, np.nan, vc.mean(), vt.mean(), "TPM")

res = pd.DataFrame(all_rows)
res.to_csv(os.path.join(TAB, "14_causal_perturbation_benchmark.csv"), index=False)
print(f"\nSaved FULL 14_causal_perturbation_benchmark.csv: {res.shape}")

# Print focused summary for the newly unlocked datasets + key hits across all 8!
for st in ["GSE197377", "GSE196477", "GSE153264", "GSE127506", "GSE114981", "GSE168444", "GSE309556", "GSE129624"]:
    sgrp = res[res["study"] == st]
    print(f"\n==================== {st} ====================")
    for ct, grp in sgrp.groupby("contrast"):
        focus = {
            "GSE197377": ["NPM1", "HOXA9", "HOXA10", "HOXA10-AS", "HOXA-AS2", "HOXA-AS3", "MEIS1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "MYC", "CD14", "LYZ", "BCL2", "MCL1"],
            "GSE196477": ["NPM1", "HOXA9", "HOXA10", "HOXA10-AS", "MEIS1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "MYC", "CD14", "LYZ", "BCL2", "MCL1"],
            "GSE153264": ["RUNX1", "RUNX1T1", "MYC", "FTX", "MIR181A1HG", "LINC00649", "ENTPD1-AS1", "KCNQ1OT1", "CASC15", "PROSER2-AS1", "NEAT1"],
            "GSE127506": ["HOXA10", "MEIS1", "HOXA-AS3", "HOTAIRM1", "HOTTIP", "NEAT1", "NPM1", "LINC00649", "MYC", "CD14"],
            "GSE114981": ["HOTTIP", "HOXA13", "HOXA11", "HOXA10", "HOXA9", "HOXA7", "MEIS1", "NPM1", "TP53", "RUNX1", "CBFB"],
            "GSE168444": ["HOXA-AS3", "HOXA10-AS", "HOXA10", "HOXA9", "HOXA7", "HOXA5", "MEIS1", "NPM1", "TP53", "RUNX1", "CBFB"],
            "GSE309556": ["NEAT1", "MALAT1", "NPM1", "MYC", "TP53", "BCL2", "MCL1", "GAS5", "RUNX1", "CBFB"],
            "GSE129624": ["GAS5", "NPM1", "MYC", "TP53", "NEAT1", "ZFAS1", "SNHG6", "RUNX1", "CBFB"],
        }[st]
        if st == "GSE153264" and ct not in ["Kasumi1_dTAG_4h_vs_0h", "Kasumi1_dTAG_24h_vs_0h"]:
            continue
        sub = grp[grp["gene"].isin(focus)].copy()
        sub["ord"] = sub["gene"].map({g: i for i, g in enumerate(focus)})
        sub = sub.sort_values("ord")
        print(f"  [{ct}]")
        for _, r in sub.iterrows():
            pstr = f"padj={r['padj']:.3g}" if pd.notna(r["padj"]) else (f"p={r['pvalue']:.3g}" if pd.notna(r["pvalue"]) else "p=NA")
            cstr = f"({r['ctrl_expr']:.1f}->{r['pert_expr']:.1f})" if pd.notna(r["ctrl_expr"]) and pd.notna(r["pert_expr"]) else ""
            print(f"    {r['gene']:13s}: log2FC={r['log2FC']:+6.3f} | {pstr:14s} {cstr}")
