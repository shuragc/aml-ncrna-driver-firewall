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

# Build unified Ensembl -> Symbol map
hgnc = pd.read_parquet(PROC / "hgnc_reference.parquet")
tcga_gm = pd.read_parquet(PROC / "tcga_laml_gene_meta.parquet")
bm_gm = pd.read_parquet(PROC / "beataml2_gene_meta.parquet")
e2s = {}
for df_s, kc, vc in [(bm_gm, "stable_id", "display_label"), (tcga_gm, "ensembl_clean", "gene_name"), (hgnc, "ensembl_gene_id", "symbol")]:
    sub = df_s[[kc, vc]].dropna()
    for k, v in zip(sub[kc].astype(str), sub[vc].astype(str)):
        e2s[k] = v

print("=== 1. FIMM AML Independent Ex Vivo Drug Validation (Ensembl -> Symbol + Binary Mutations!) ===")
zpath = BASE / "FIMM_AML_Malani2022" / "测序数据" / "FIMM_AML_Zenodo7274740_RNAseq.zip"
with zipfile.ZipFile(zpath) as zf:
    with zf.open("File_7_RNA_seq_CPM_163S_4Healthy.csv") as fh:
        fimm_exp = pd.read_csv(fh)
    with zf.open("File_6_Binary_mutation_225S_57G.xlsx") as fh:
        fimm_mut = pd.read_excel(fh)

id_col = fimm_exp.columns[0]
raw_ids = fimm_exp[id_col].astype(str)
print("  FIMM raw ID sample:", raw_ids.head(5).tolist())
if raw_ids.str.startswith("ENSG").mean() > 0.5:
    syms = raw_ids.str.replace(r"\.\d+$", "", regex=True).map(e2s)
else:
    syms = raw_ids
num_cols = [c for c in fimm_exp.columns if c != id_col and pd.api.types.is_numeric_dtype(fimm_exp[c])]
valid = syms.notna()
fimm_mat = fimm_exp.loc[valid.values, num_cols].copy()
fimm_mat.index = syms[valid].values
fimm_mat = fimm_mat[~fimm_mat.index.duplicated(keep="first")]
if float(np.nanmax(fimm_mat.iloc[:50, :10].values)) > 50:
    fimm_mat = np.log2(fimm_mat.clip(lower=0) + 1.0)
print("  FIMM mapped expr shape:", fimm_mat.shape)

sdss = pd.read_excel(BASE / "FIMM_AML_Malani2022" / "非测序数据" / "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx")
drug_col = [c for c in sdss.columns if "name" in str(c).lower()][0]
sdss = sdss.dropna(subset=[drug_col]).drop_duplicates(drug_col).set_index(drug_col)
common_s = [s for s in fimm_mat.columns if s in sdss.columns]
print(f"  FIMM paired RNA-seq x sDSS samples: {len(common_s)}")

# Identify NPM1-mut samples in FIMM
print("  FIMM mut cols[:10]:", list(fimm_mut.columns[:10]), "shape:", fimm_mut.shape)
npm1_s = set()
if "NPM1" in fimm_mut.columns:
    scol = fimm_mut.columns[0]
    npm1_s = set(fimm_mut.loc[fimm_mut["NPM1"] == 1, scol].astype(str))
elif fimm_mut.iloc[:, 0].astype(str).str.contains("NPM1").any():
    row_n = fimm_mut[fimm_mut.iloc[:, 0].astype(str) == "NPM1"].iloc[0]
    npm1_s = {str(c) for c, v in row_n.items() if str(v) == "1" or v == 1}
npm1_common = [s for s in common_s if s in npm1_s]
print(f"  FIMM NPM1-mut paired RNA x sDSS: {len(npm1_common)}")

def znorm(s): return (s - s.mean()) / (s.std() + 1e-8)

rows = []
for subset_lbl, s_list in [("FIMM_All_AML", common_s), ("FIMM_NPM1_mut", npm1_common)]:
    if len(s_list) < 12:
        continue
    feats = {}
    for g in ["NEAT1", "MALAT1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "HOXA10-AS", "HOXA9", "BCL2", "MCL1", "FTX", "MIR181A1HG"]:
        if g in fimm_mat.index:
            feats[g] = fimm_mat.loc[g, s_list].astype(float)
    if "NEAT1" in feats and "NPM1" in feats:
        feats["NEAT1_minus_NPM1"] = znorm(feats["NEAT1"]) - znorm(feats["NPM1"])
    mon_g = [g for g in ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"] if g in fimm_mat.index]
    if len(mon_g) >= 3:
        feats["Monocytic_Score"] = fimm_mat.loc[mon_g, s_list].T.apply(znorm).mean(axis=1)

    for fname, x in feats.items():
        sub_rows = []
        for drug in sdss.index:
            y = pd.to_numeric(sdss.loc[drug, s_list], errors="coerce")
            ok = x.notna() & y.notna()
            if ok.sum() < min(20, max(10, len(s_list) // 2)):
                continue
            rho, p = stats.spearmanr(x[ok], y[ok])
            sub_rows.append({
                "subset": subset_lbl, "feature": fname, "drug": str(drug),
                "n": int(ok.sum()), "rho_sDSS": float(rho), "p_value": float(p),
                "direction": "Sensitive (Higher sDSS)" if rho > 0 else "Resistant (Lower sDSS)",
            })
        if sub_rows:
            dsub = pd.DataFrame(sub_rows)
            dsub["fdr"] = multipletests(dsub["p_value"], method="fdr_bh")[1]
            rows.append(dsub)

df_fimm = pd.concat(rows, ignore_index=True)
df_fimm.to_csv(RES / "11d_fimm_aml_exvivo_drug_validation.csv", index=False)
print("\nFIMM Validation (Venetoclax / Navitoclax / Azacitidine / Cytarabine / Selumetinib / Trametinib):")
kd = df_fimm[df_fimm["drug"].str.contains("Venetoclax|Navitoclax|Azacitidine|Cytarabine|Trametinib|Selumetinib|Idarubicin|Alisertib|Barasertib", case=False)]
print(kd[kd["feature"].isin(["NEAT1", "NPM1", "NEAT1_minus_NPM1", "GAS5", "SNHG6", "ZFAS1", "Monocytic_Score"])].sort_values(["subset", "drug", "p_value"]).round(4).to_string(index=False))

print("\n=== 2. Check Finland_VENHMA Raw_RNAseq_data.zip for NEAT1 / GAS5 / SNHG6 ===")
vz = BASE / "Finland_VENHMA" / "测序数据" / "Raw_RNAseq_data.zip"
with zipfile.ZipFile(vz) as zf:
    znames = [n for n in zf.namelist() if not n.endswith("/") and not n.startswith("__MACOSX")]
    print("  VENHMA Raw zip file count:", len(znames), "sample:", znames[:5])
    # Extract NEAT1/NPM1/GAS5/ZFAS1/SNHG6/MALAT1/HOXA10-AS/BCL2/MCL1 directly from raw count files!
    target_ens = {
        "ENSG00000245532": "NEAT1",
        "ENSG00000251562": "MALAT1",
        "ENSG00000181163": "NPM1",
        "ENSG00000234741": "GAS5",
        "ENSG00000177410": "ZFAS1",
        "ENSG00000245910": "SNHG6",
        "ENSG00000269893": "SNHG8",
        "ENSG00000171791": "BCL2",
        "ENSG00000143384": "MCL1",
        "ENSG00000253187": "HOXA10-AS",
        "ENSG00000078399": "HOXA9",
        "ENSG00000143995": "MEIS1",
        "ENSG00000170458": "CD14",
        "ENSG00000090382": "LYZ",
        "ENSG00000143546": "S100A8",
        "ENSG00000163220": "S100A9",
        "ENSG00000141510": "TP53",
    }
    # Peek first file format
    with zf.open(znames[0]) as fh:
        head_lines = [fh.readline().decode("utf-8", errors="ignore").strip() for _ in range(5)]
    print("  Sample raw file lines:", head_lines)
