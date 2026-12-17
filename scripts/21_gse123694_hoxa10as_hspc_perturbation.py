import gzip
import os
import sqlite3
import tarfile
import numpy as np
import pandas as pd
from scipy import stats

REPO_DIR = r"C:\omics_data_repos\GSE123694"
ROOT = r"d:\onedrive\01-研究\2026-33 Multi-Omics Audit of ncRNA-Driver Regulation in AML"
TAB = os.path.join(ROOT, "results", "tables")

tar_path = os.path.join(REPO_DIR, "clariomshumantranscriptcluster.db_8.8.0.tar.gz")
mat_path = os.path.join(REPO_DIR, "GSE123694_series_matrix.txt.gz")
sqlite_path = os.path.join(REPO_DIR, "clariomshumantranscriptcluster.sqlite")

# Extract SQLite from Bioconductor tarball if not yet extracted
if not os.path.exists(sqlite_path):
    with tarfile.open(tar_path, "r:gz") as tf:
        sqlite_member = next(m for m in tf.getmembers() if m.name.endswith(".sqlite"))
        with tf.extractfile(sqlite_member) as src, open(sqlite_path, "wb") as dst:
            dst.write(src.read())
print(f"Verified SQLite: {sqlite_path} ({os.path.getsize(sqlite_path):,} bytes)")

# Read probe -> Entrez gene_id -> HGNC symbol from SQLite + local HGNC reference
conn = sqlite3.connect(sqlite_path)
tables = [r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
print("SQLite tables:", tables)
probes_df = pd.read_sql_query("SELECT probe_id, gene_id FROM probes WHERE gene_id IS NOT NULL", conn)
conn.close()
print(f"Loaded {len(probes_df):,} Clariom S probe->Entrez mappings")

# Map Entrez gene_id to official HGNC symbol via org.Hs.eg.db export
e2s = pd.read_csv(os.path.join(REPO_DIR, "entrez_to_symbol.csv")).dropna()
entrez_to_sym = dict(zip(e2s["ENTREZID"].astype(str).str.replace(r"\.0$", "", regex=True), e2s["SYMBOL"].astype(str)))

probes_df["gene_id_str"] = probes_df["gene_id"].astype(str).str.replace(r"\.0$", "", regex=True)
probes_df["symbol"] = probes_df["gene_id_str"].map(entrez_to_sym)
probe_to_sym = dict(zip(probes_df["probe_id"], probes_df["symbol"].dropna()))
# Keep only non-null mappings
valid_map = probes_df.dropna(subset=["symbol"])
probe_to_sym = dict(zip(valid_map["probe_id"], valid_map["symbol"]))
print(f"Mapped {len(probe_to_sym):,} Clariom S probes to official HGNC symbols")

# Parse GSE123694 series matrix
sample_ids = []
sample_titles = []
in_mat = False
mat_header = None
mat_rows = []
with gzip.open(mat_path, "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        line = line.rstrip("\r\n")
        if line.startswith("!Sample_title"):
            sample_titles = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            sample_ids = [x.strip('"') for x in line.split("\t")[1:]]
        elif line == "!series_matrix_table_begin":
            in_mat = True
            continue
        elif line == "!series_matrix_table_end":
            break
        elif in_mat:
            parts = [x.strip('"') for x in line.split("\t")]
            if mat_header is None:
                mat_header = parts
            else:
                mat_rows.append(parts)

print("Samples:", list(zip(sample_ids, sample_titles)))
df = pd.DataFrame(mat_rows, columns=mat_header).set_index("ID_REF")
for c in df.columns:
    df[c] = pd.to_numeric(df[c], errors="coerce")

df["symbol"] = df.index.map(probe_to_sym)
df_sym = df.dropna(subset=["symbol"]).copy()
df_sym["_var"] = df_sym[sample_ids].var(axis=1)
df_sym = df_sym.sort_values("_var", ascending=False).drop_duplicates("symbol").set_index("symbol").drop(columns=["_var"])
print(f"Unique mapped genes in GSE123694: {len(df_sym):,}")

ctrl_cols = [sid for sid, t in zip(sample_ids, sample_titles) if "control" in t.lower() or "ctrl" in t.lower()]
oe_cols = [sid for sid, t in zip(sample_ids, sample_titles) if "hoxa10" in t.lower()]

ctrl_mat = df_sym[ctrl_cols].to_numpy(dtype=float)
oe_mat = df_sym[oe_cols].to_numpy(dtype=float)
log2fc = oe_mat.mean(axis=1) - ctrl_mat.mean(axis=1)
t_stat, p_val = stats.ttest_ind(oe_mat, ctrl_mat, axis=1, equal_var=True)
res = pd.DataFrame({
    "gene": df_sym.index,
    "mean_ctrl": ctrl_mat.mean(axis=1),
    "mean_oe": oe_mat.mean(axis=1),
    "log2FC": log2fc,
    "t_stat": t_stat,
    "p_val": p_val,
}).dropna(subset=["p_val"]).sort_values("p_val").reset_index(drop=True)
n = len(res)
res["padj"] = np.minimum.accumulate((res["p_val"].to_numpy() * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1.0)

bench_genes = [
    "HOXA10-AS", "HOXA10", "HOXA9", "HOXA11", "HOXA13", "HOXA7", "HOXA5", "HOTTIP", "HOTAIRM1", "MEIS1",
    "CBFB", "MYH11", "RUNX1", "RUNX1T1", "NPM1", "TP53", "FLT3", "DNMT3A", "IDH1", "IDH2", "MYC",
    "BCL2", "MCL1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "LINC00649",
    "BIRC3", "CCR7", "IL1B", "RELB", "NFKB1", "NFKB2", "RELA", "NFKBIA", "CDKN1A",
    "CCNB2", "CDKN3", "SPDL1", "CENPE", "KIF14",
    "PIK3CA", "PIK3CB", "AKT1", "MTOR", "CD14", "LYZ", "MPO", "CD34"
]
sub = res[res["gene"].isin(bench_genes)].copy()
sub["order"] = sub["gene"].map({g: i for i, g in enumerate(bench_genes)})
sub = sub.sort_values("order").drop(columns=["order"])
print("\n=== GSE123694 (Primary Human CD34+ HSPC: HOXA10-AS OE vs Ctrl, n=3 vs 3) ===")
print(sub.to_string(index=False))

print("\n=== Top 10 Up & Down genes (by |log2FC| among p < 0.01) ===")
sig = res[res["p_val"] < 0.01]
print("UP:", sig[sig["log2FC"] > 0].sort_values("log2FC", ascending=False).head(10)[["gene", "log2FC", "p_val"]].to_string(index=False))
print("DOWN:", sig[sig["log2FC"] < 0].sort_values("log2FC", ascending=True).head(10)[["gene", "log2FC", "p_val"]].to_string(index=False))

out_csv = os.path.join(TAB, "21_gse123694_hoxa10as_hspc_oe_benchmark.csv")
sub.to_csv(out_csv, index=False)
print(f"\nSaved -> {out_csv}")
