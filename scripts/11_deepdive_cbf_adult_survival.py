import gzip
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")
RES = Path("results/tables")

# Load PROGENy & Hallmark for pathway scoring on microarray cohorts too!
progeny = pd.read_csv(BASE / "PROGENy" / "非测序数据" / "PROGENy_top500_weights.csv")
gmt_lines = (BASE / "MSigDB_Hallmark_2026.1" / "非测序数据" / "Hallmark_2026.1_HGNC.gmt").read_text(encoding="utf-8").splitlines()
hallmarks = {l.split("\t")[0]: l.split("\t")[2:] for l in gmt_lines if len(l.split("\t")) >= 3}


def load_gpl570_map():
    p = BASE / "GPL570" / "非测序数据" / "GPL570_probe_symbols.tsv"
    df = pd.read_csv(p, sep="\t", low_memory=False)
    print("GPL570_probe_symbols cols:", list(df.columns), "shape:", df.shape)
    m = {}
    # Explicit priority multi-mapped key AML probes whose gene_symbol was NaN in unambiguous map
    priority_targets = {"NEAT1", "RUNX1", "HOXA9", "HOXA10-AS", "KCNQ1OT1", "MYH11", "RUNX1T1"}
    for pid, sym, orig in zip(df["probe_id"].astype(str), df["gene_symbol"].fillna("").astype(str), df["original_gene_symbol"].fillna("").astype(str)):
        s = sym.split("///")[0].strip()
        if s and s != "---" and s != "nan":
            m[pid] = s
        else:
            # Check if original_gene_symbol contains one of our explicit priority targets
            toks = [t.strip() for t in orig.split("///")]
            for pt in priority_targets:
                if pt in toks:
                    m[pid] = pt
                    break
    # Supplement from GPL570.annot.gz
    p2 = BASE / "GPL570" / "非测序数据" / "GPL570.annot.gz"
    if p2.exists():
        with gzip.open(p2, "rt", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith("ID\t"):
                    hdr = line.strip().split("\t")
                    gi = hdr.index("Gene symbol") if "Gene symbol" in hdr else 2
                    for l2 in fh:
                        if l2.startswith("!"):
                            break
                        parts = l2.rstrip("\n").split("\t")
                        if len(parts) > gi and parts[0] not in m:
                            s = parts[gi].split("///")[0].strip()
                            if s and s != "---":
                                m[parts[0]] = s
                    break
    print(f"GPL570 mapped probes: {len(m):,} (unique genes: {len(set(m.values())):,})")
    return m


def load_gpl96_map():
    p = BASE / "GPL96" / "非测序数据" / "GPL96.annot.gz"
    m = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ID\t"):
                hdr = line.strip().split("\t")
                gi = hdr.index("Gene symbol") if "Gene symbol" in hdr else 2
                for l2 in fh:
                    if l2.startswith("!"):
                        break
                    parts = l2.rstrip("\n").split("\t")
                    if len(parts) > gi:
                        s = parts[gi].split("///")[0].strip()
                        if s and s != "---":
                            m[parts[0]] = s
                break
    print(f"GPL96 mapped probes: {len(m):,} (unique genes: {len(set(m.values())):,})")
    return m


def read_series_matrix_to_genes(path: Path, probe_map: dict) -> pd.DataFrame:
    """Parse GEO series_matrix.txt(.gz) into Gene x Sample matrix (dedup by highest variance probe)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    lines_idx = 0
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for i, line in enumerate(fh):
            if line.startswith("!series_matrix_table_begin"):
                lines_idx = i + 1
                break
    df = pd.read_csv(path, sep="\t", skiprows=lines_idx, low_memory=False)
    df = df[~df.iloc[:, 0].astype(str).str.startswith("!series_matrix_table_end")].copy()
    id_col = df.columns[0]
    df[id_col] = df[id_col].astype(str).str.strip().str.strip('"')
    sample_cols = [c.strip().strip('"') for c in df.columns[1:]]
    df.columns = [id_col] + sample_cols
    df["gene"] = df[id_col].map(probe_map)
    df = df.dropna(subset=["gene"])
    mat = df[sample_cols].apply(pd.to_numeric, errors="coerce")
    # Log2 transform if linear MAS5 intensity (max > 50)
    mx = float(np.nanpercentile(mat.values, 99))
    if mx > 50:
        mat = np.log2(mat.clip(lower=1.0))
    df["_var"] = mat.var(axis=1).values
    df["_pos"] = np.arange(len(df))
    best = df.sort_values("_var", ascending=False).drop_duplicates("gene")
    gene_mat = mat.iloc[best["_pos"].values].copy()
    gene_mat.index = best["gene"].values
    gene_mat.index.name = "gene_symbol"
    return gene_mat


def score_pathways_microarray(expr: pd.DataFrame) -> pd.DataFrame:
    vals = expr.to_numpy(dtype=np.float64)
    mu = np.nanmean(vals, axis=1, keepdims=True)
    sd = np.nanstd(vals, axis=1, keepdims=True)
    sd[sd < 1e-6] = 1.0
    z = pd.DataFrame((vals - mu) / sd, index=expr.index, columns=expr.columns)
    sc = pd.DataFrame(index=expr.columns)
    for pw in ["TGFb", "MAPK", "PI3K", "p53", "Hypoxia", "Trail", "Estrogen"]:
        sub = progeny[(progeny["pathway"] == pw) & (progeny["gene"].isin(z.index))]
        if len(sub) >= 15:
            w = sub["weight"].to_numpy(dtype=np.float64)
            raw = (w[:, None] * z.loc[sub["gene"].values].to_numpy(dtype=np.float64)).sum(axis=0) / np.sum(np.abs(w))
            sc[f"PROGENy_{pw}"] = (raw - np.nanmean(raw)) / (np.nanstd(raw) + 1e-8)
    for hk in ["HALLMARK_PI3K_AKT_MTOR_SIGNALING", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_APOPTOSIS", "HALLMARK_MTORC1_SIGNALING"]:
        gs = [g for g in hallmarks.get(hk, []) if g in z.index]
        if len(gs) >= 10:
            v = z.loc[gs].mean(axis=0)
            sc[hk] = (v - v.mean()) / (v.std() + 1e-8)
    for nm, gl in {
        "SIG_HOXA_MEIS1": ["HOXA5", "HOXA7", "HOXA9", "HOXA10", "MEIS1", "PBX3"],
        "SIG_LSC_Primitive": ["CD34", "HOPX", "HLF", "MECOM", "SPINK2", "CRHBP", "AVP", "ADGRG1"],
        "SIG_Myeloid_Mature": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "CST3"],
    }.items():
        gs = [g for g in gl if g in z.index]
        if len(gs) >= 3:
            v = z.loc[gs].mean(axis=0)
            sc[nm] = (v - v.mean()) / (v.std() + 1e-8)
    return sc


KEY_GENES = [
    "MYH11", "CBFB", "RUNX1T1", "RUNX1", "NPM1", "TP53",
    "HOXA9", "HOXA10", "MEIS1", "HOXA10-AS", "HOTAIRM1", "HOTTIP", "HOXA-AS2", "HOXA-AS3",
    "NEAT1", "MALAT1", "MEG3", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "SNHG12", "SNHG14",
    "FTX", "MIR181A1HG", "LINC00649", "CASC15", "PROSER2-AS1", "MCM3AP-AS1", "FGD5-AS1",
    "ENTPD1-AS1", "KCNQ1OT1", "HCG18", "DANCR", "PVT1", "MAST4-AS1", "DHRS4-AS1", "NNT-AS1", "BCL2", "MCL1"
]


def build_adult_microarray_cohorts():
    gpl570 = load_gpl570_map()
    gpl96 = load_gpl96_map()

    out_records = []

    # 1. GSE6891 (HOVON <=60y, GPL570)
    print("\n=== Parsing GSE6891 (HOVON <=60y, GPL570) ===")
    e68 = read_series_matrix_to_genes(BASE / "GSE6891" / "测序数据" / "GSE6891_series_matrix.txt.gz", gpl570)
    c68 = pd.read_csv(BASE / "GSE6891" / "非测序数据" / "项目整理注释" / "GSE6891_clinical_join_all.csv")
    c68 = c68[c68["geo_sample_id"].isin(e68.columns)].drop_duplicates("geo_sample_id").set_index("geo_sample_id")
    e68 = e68[c68.index]
    s68 = score_pathways_microarray(e68)
    print(f"GSE6891 genes={e68.shape[0]}, samples={e68.shape[1]} | avail key genes={len([g for g in KEY_GENES if g in e68.index])}")
    print("  GSE6891 key genes present:", [g for g in KEY_GENES if g in e68.index])
    m68 = pd.DataFrame({
        "cohort": "GSE6891",
        "sample_id": c68.index,
        "OS_days": pd.to_numeric(c68["time"], errors="coerce") * 30.4375 if pd.to_numeric(c68["time"], errors="coerce").median() < 150 else pd.to_numeric(c68["time"], errors="coerce"),
        "OS_event": pd.to_numeric(c68["event"], errors="coerce"),
        "Age": pd.to_numeric(c68["age"], errors="coerce"),
        "NPM1_mut": (c68["npm1"].astype(str).str.lower() == "pos").astype(int),
        "TP53_mut": 0,
        "CBFB_MYH11": (c68["karyotype"].astype(str) == "idt(16)").astype(int),
        "RUNX1_RUNX1T1": (c68["karyotype"].astype(str) == "t(8;21)").astype(int),
    }).set_index("sample_id")
    # Verify GSE6891 idt(16) == CBFB-MYH11 using MYH11 expression AUC!
    if "MYH11" in e68.index:
        p16 = m68["CBFB_MYH11"] == 1
        u, p = stats.mannwhitneyu(e68.loc["MYH11", p16], e68.loc["MYH11", ~p16])
        print(f"  Verify GSE6891 idt(16) (n={p16.sum()}): MYH11 AUC={u/(p16.sum()*(~p16).sum()):.3f}, p={p:.2e}")
    if "RUNX1T1" in e68.index:
        p821 = m68["RUNX1_RUNX1T1"] == 1
        u, p = stats.mannwhitneyu(e68.loc["RUNX1T1", p821], e68.loc["RUNX1T1", ~p821])
        print(f"  Verify GSE6891 t(8;21) (n={p821.sum()}): RUNX1T1 AUC={u/(p821.sum()*(~p821).sum()):.3f}, p={p:.2e}")
    print(f"  GSE6891 OS median time (raw)={pd.to_numeric(c68['time'], errors='coerce').median():.2f} -> OS_days median={m68['OS_days'].median():.1f}, events={int(m68['OS_event'].sum())}")
    # Note: GSE6891 time is in years or months? Let's inspect raw time max!
    tmax68 = pd.to_numeric(c68["time"], errors="coerce").max()
    print(f"  GSE6891 raw time max={tmax68:.2f}")
    if tmax68 < 30:  # years!
        m68["OS_days"] = pd.to_numeric(c68["time"], errors="coerce") * 365.25
    avail68 = [g for g in KEY_GENES if g in e68.index]
    out_records.append(m68.join(s68).join(e68.loc[avail68].T).reset_index())

    # 2. GSE37642 (AMLCG-1999: GPL96 n=422 + GPL570 n=140!)
    c37 = pd.read_csv(BASE / "GSE37642" / "非测序数据" / "GSE37642_GEO_clinical_table.tsv", sep="\t")
    for plat, gpl_map, fname in [
        ("GSE37642_GPL96", gpl96, "GSE37642-GPL96_series_matrix.txt.gz"),
        ("GSE37642_GPL570", gpl570, "GSE37642-GPL570_series_matrix.txt.gz"),
    ]:
        print(f"\n=== Parsing {plat} ===")
        e37 = read_series_matrix_to_genes(BASE / "GSE37642" / "测序数据" / fname, gpl_map)
        sub_c = c37[c37["Sample_geo_accession"].isin(e37.columns)].drop_duplicates("Sample_geo_accession").set_index("Sample_geo_accession")
        e37 = e37[sub_c.index]
        s37 = score_pathways_microarray(e37)
        m37 = pd.DataFrame({
            "cohort": plat,
            "sample_id": sub_c.index,
            "OS_days": pd.to_numeric(sub_c["char_overall_survival_(days)"], errors="coerce"),
            "OS_event": sub_c["char_life_status"].astype(str).str.lower().str.strip().map({"dead": 1, "alive": 0, "1": 1, "0": 0}),
            "Age": pd.to_numeric(sub_c["char_age"], errors="coerce"),
            "NPM1_mut": 0,
            "TP53_mut": 0,
            "CBFB_MYH11": 0,
            "RUNX1_RUNX1T1": (sub_c["char_runx1-runx1t1_fusion"].astype(str).str.lower() == "yes").astype(int),
        }).set_index("sample_id")
        print(f"  {plat}: n={len(m37)}, RUNX1_RUNX1T1={m37['RUNX1_RUNX1T1'].sum()}, OS_events_in_t821={int(m37.loc[m37['RUNX1_RUNX1T1']==1, 'OS_event'].sum())}")
        avail37 = [g for g in KEY_GENES if g in e37.index]
        out_records.append(m37.join(s37).join(e37.loc[avail37].T).reset_index())

    # 3. GSE10358 (WashU GPL570, excl. any patients overlapping TCGA via crosswalk!)
    print("\n=== Parsing GSE10358 (WashU GPL570, deduplicating TCGA overlap!) ===")
    e10 = read_series_matrix_to_genes(BASE / "GSE10358" / "测序数据" / "GSE10358_series_matrix.txt.gz", gpl570)
    c10 = pd.read_csv(BASE / "GSE10358" / "非测序数据" / "GSE10358_GEO_clinical_table.tsv", sep="\t")
    cw_path = BASE / "GSE10358" / "非测序数据" / "项目整理注释" / "TCGA_GSE10358_crosswalk.csv"
    overlap_gsms = set()
    if cw_path.exists():
        cw = pd.read_csv(cw_path)
        for col in cw.columns:
            if cw[col].astype(str).str.startswith("GSM").any():
                overlap_gsms |= set(cw[col].dropna().astype(str))
    c10 = c10[c10["Sample_geo_accession"].isin(e10.columns)].drop_duplicates("Sample_geo_accession").set_index("Sample_geo_accession")
    # Exclude TCGA overlapping samples so our 6-cohort Meta-Analysis has ZERO duplicate patients!
    non_ov = [s for s in c10.index if s not in overlap_gsms]
    print(f"  GSE10358 total={len(c10)}, TCGA overlap removed={len(c10)-len(non_ov)}, independent n={len(non_ov)}")
    c10 = c10.loc[non_ov]
    e10 = e10[c10.index]
    s10 = score_pathways_microarray(e10)
    cyto10 = c10["char_cytogenetic_change"].fillna("").astype(str) + " " + c10["char_cytogenetics"].fillna("").astype(str)
    m10 = pd.DataFrame({
        "cohort": "GSE10358_Indep",
        "sample_id": c10.index,
        "OS_days": pd.to_numeric(c10["char_os_months_(3.31.10)"], errors="coerce") * 30.4375,
        "OS_event": c10["char_vital_status"].astype(str).str.lower().str.strip().map({"dead": 1, "alive": 0}),
        "Age": pd.to_numeric(c10["char_age"], errors="coerce"),
        "NPM1_mut": ((c10["char_npm1_ins"].astype(str) == "1.0") | c10["char_npm1"].astype(str).str.contains("fs", na=False)).astype(int),
        "TP53_mut": 0,
        "CBFB_MYH11": cyto10.str.contains(r"inv\(?16|t\(16;16", case=False, regex=True).astype(int),
        "RUNX1_RUNX1T1": cyto10.str.contains(r"t\(8;21", case=False, regex=True).astype(int),
    }).set_index("sample_id")
    print(f"  GSE10358_Indep with OS={m10['OS_days'].notna().sum()} | CBFB_MYH11={m10['CBFB_MYH11'].sum()} (OS={m10.loc[m10['CBFB_MYH11']==1,'OS_days'].notna().sum()}), RUNX1_RUNX1T1={m10['RUNX1_RUNX1T1'].sum()} (OS={m10.loc[m10['RUNX1_RUNX1T1']==1,'OS_days'].notna().sum()}), NPM1={m10['NPM1_mut'].sum()}")
    avail10 = [g for g in KEY_GENES if g in e10.index]
    out_records.append(m10.join(s10).join(e10.loc[avail10].T).reset_index())

    all_ma = pd.concat(out_records, ignore_index=True)
    all_ma.to_csv(PROC / "adult_microarray_cbf_npm1_survival.csv", index=False)
    print(f"\nSaved adult_microarray_cbf_npm1_survival.csv: {all_ma.shape}")


if __name__ == "__main__":
    build_adult_microarray_cohorts()
