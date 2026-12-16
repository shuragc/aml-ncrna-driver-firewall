import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
OUT = Path("data/processed")

hgnc = pd.read_parquet(OUT / "hgnc_reference.parquet")
tcga_gm = pd.read_parquet(OUT / "tcga_laml_gene_meta.parquet")
bm_gm = pd.read_parquet(OUT / "beataml2_gene_meta.parquet")
ens_to_sym = {}
for df_src, kcol, vcol in [
    (bm_gm, "stable_id", "display_label"),
    (tcga_gm, "ensembl_clean", "gene_name"),
    (hgnc, "ensembl_gene_id", "symbol"),
]:
    sub = df_src[[kcol, vcol]].dropna()
    for k, v in zip(sub[kcol].astype(str), sub[vcol].astype(str)):
        ens_to_sym[k] = v

cnt = pd.read_csv(BASE / "GSE146173" / "测序数据" / "GSE146173_GEO_raw_gene_counts.txt.gz", sep="\t")
print("GSE146173 raw counts shape:", cnt.shape, "cols[:6]:", list(cnt.columns[:6]))

# Identify gene ID column
gene_col = cnt.columns[0]
sample_cols = list(cnt.columns[1:])
ids_raw = cnt[gene_col].astype(str)
if ids_raw.str.startswith("ENSG").mean() > 0.5:
    ens_clean = ids_raw.str.replace(r"\.\d+$", "", regex=True)
    syms = ens_clean.map(ens_to_sym)
else:
    syms = ids_raw

mat = cnt[sample_cols].to_numpy(dtype=np.float64)
lib = mat.sum(axis=0)
cpm = (mat / np.maximum(lib, 1.0)) * 1e6
log2_cpm = np.log2(cpm + 1.0).astype(np.float32)

# Keep mapped symbols, dedup by highest mean expression
valid = syms.notna() & (syms.astype(str).str.strip() != "")
gm = pd.DataFrame({
    "gene_id": ids_raw[valid].values,
    "gene_symbol": syms[valid].astype(str).values,
    "mean_log2cpm": log2_cpm[valid.values].mean(axis=1),
    "orig_i": np.where(valid.values)[0],
})
gm = gm.sort_values("mean_log2cpm", ascending=False).drop_duplicates("gene_symbol").reset_index(drop=True)
expr_df = pd.DataFrame(log2_cpm[gm["orig_i"].values, :], index=gm["gene_symbol"].values, columns=sample_cols)
expr_df.index.name = "gene_symbol"

clin = pd.read_csv(BASE / "GSE146173" / "非测序数据" / "GSE146173_GEO_clinical_table.tsv", sep="\t")
print("GSE146173 clin cols:", list(clin.columns))
print("GSE146173 char_cytogenetics:", clin["char_cytogenetics"].value_counts(dropna=False).to_dict())
print("GSE146173 sample_cols[:5]:", sample_cols[:5], "clin Sample_title[:5]:", clin["Sample_title"].head(5).tolist(), "clin GSM[:5]:", clin["Sample_geo_accession"].head(5).tolist())

# Match sample_cols to clin
m_gsm = sum(s in set(clin["Sample_geo_accession"]) for s in sample_cols)
m_title = sum(s in set(clin["Sample_title"].astype(str)) for s in sample_cols)
# Check prefix match on Sample_title
clin["title_prefix"] = clin["Sample_title"].astype(str).str.split(":").str[0].str.strip()
m_pref = sum(s in set(clin["title_prefix"]) for s in sample_cols)
print(f"Matches: GSM={m_gsm}, title={m_title}, title_prefix={m_pref}")

if m_gsm >= max(m_title, m_pref):
    key = "Sample_geo_accession"
elif m_title >= m_pref:
    key = "Sample_title"
else:
    key = "title_prefix"

clin_m = pd.DataFrame({"sample_id": sample_cols}).merge(clin, left_on="sample_id", right_on=key, how="left")
cyto = clin_m["char_cytogenetics"].fillna("").astype(str)
clin_m["NPM1_mut"] = (clin_m["char_npm1"].astype(str).str.upper() == "YES").astype(int)
clin_m["TP53_mut"] = (clin_m["char_tp53"].astype(str).str.upper() == "YES").astype(int)
clin_m["CBFB_MYH11"] = cyto.str.contains(r"inv\(?16\)?|t\(16;16\)|CBFB", case=False, regex=True).astype(int)
clin_m["RUNX1_RUNX1T1"] = cyto.str.contains(r"t\(8;21\)|RUNX1-RUNX1T1", case=False, regex=True).astype(int)
clin_m["OS_days"] = pd.to_numeric(clin_m["char_overall_survival_(days)"], errors="coerce")
clin_m["OS_event"] = clin_m["char_life_status"].astype(str).str.lower().str.strip().map({"dead": 1, "alive": 0, "1": 1, "0": 0})
clin_m["EFS_days"] = pd.to_numeric(clin_m["char_event-free_survival_(days)"], errors="coerce")
clin_m["EFS_event"] = clin_m["char_event_efs"].astype(str).str.upper().str.strip().map({"YES": 1, "NO": 0, "1": 1, "0": 0})
clin_m["RFS_days"] = pd.to_numeric(clin_m["char_relapse-free_survival_(days)"], errors="coerce")
clin_m["RFS_event"] = clin_m["char_relapse"].astype(str).str.upper().str.strip().map({"YES": 1, "NO": 0, "1": 1, "0": 0})
clin_m["Age"] = pd.to_numeric(clin_m["char_age_(years)"], errors="coerce")

expr_df.to_parquet(OUT / "gse146173_expr_log2cpm.parquet")
clin_m.to_parquet(OUT / "gse146173_meta.parquet", index=False)
print(f"Saved GSE146173: expr={expr_df.shape}, meta={clin_m.shape}")
print(f"  Subtypes -> NPM1={clin_m['NPM1_mut'].sum()}, TP53={clin_m['TP53_mut'].sum()}, CBFB-MYH11={clin_m['CBFB_MYH11'].sum()}, RUNX1-RUNX1T1={clin_m['RUNX1_RUNX1T1'].sum()}")
print("  Check key genes:", {g: g in expr_df.index for g in ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "LINC00649", "HOTAIRM1", "MEG3", "NEAT1"]})
