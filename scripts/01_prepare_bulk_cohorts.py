import json
import re
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
OUT = Path("data/processed")
OUT.mkdir(parents=True, exist_ok=True)


def build_ncrna_catalog_and_hgnc():
    print("=== 0. Loading HGNC complete set ===")
    hgnc_path = BASE / "HGNC" / "非测序数据" / "20261120" / "hgnc_complete_set.tsv"
    hgnc = pd.read_csv(hgnc_path, sep="\t", low_memory=False)
    hgnc = hgnc[hgnc["status"] == "Approved"].copy()
    hgnc["chr"] = hgnc["location"].fillna("").astype(str).str.extract(r"^([0-9XYM]+)", expand=False).fillna("")
    hgnc_sub = hgnc[["symbol", "ensembl_gene_id", "locus_group", "locus_type", "location", "chr"]].drop_duplicates("symbol")
    hgnc_sub.to_parquet(OUT / "hgnc_reference.parquet", index=False)
    print(f"Saved HGNC reference: {len(hgnc_sub):,} approved genes")
    return hgnc_sub


def classify_tp53_mut(text: str) -> str:
    if pd.isna(text):
        return "WT"
    s = str(text).strip()
    if s in ["", "WT", "None", "none", "nan", "-"]:
        return "WT"
    low = s.lower()
    if any(k in low for k in ["fs", "*", "stop", "splice", "e6-", "e5-", "e7-", "e8-", "e4-", "e9-", "nonsense", "del", "ins"]):
        # distinguish in-frame vs truncating if needed
        if "in_frame" in low or "inframe" in low:
            return "inframe_indel"
        return "truncating_or_splice"
    if re.search(r"p\.[A-Z]\d+[A-Z]", s):
        return "missense"
    return "other_mut"


def extract_max_vaf(text: str) -> float:
    if pd.isna(text):
        return np.nan
    vals = re.findall(r"(\d+(?:\.\d+)?)%", str(text))
    if not vals:
        return np.nan
    return max(float(v) for v in vals)


def prepare_beataml2(hgnc_df: pd.DataFrame):
    print("\n=== 1. Building BeatAML 2.0 cohort (from raw counts -> log2 CPM + clinical + van Galen cts) ===")
    cnt_path = BASE / "BeatAML2" / "测序数据" / "beataml_waves1to4_counts_dbgap.txt"
    df_cnt = pd.read_csv(cnt_path, sep="\t")
    meta_cols = ["stable_id", "display_label", "description", "biotype"]
    sample_cols = [c for c in df_cnt.columns if c not in meta_cols]
    print(f"BeatAML2 raw counts shape: {df_cnt.shape} ({len(sample_cols)} RNA samples)")

    # Save gene biotype table
    b_genes = df_cnt[meta_cols].copy()
    b_genes = b_genes.merge(
        hgnc_df.rename(columns={"symbol": "display_label"}),
        on="display_label",
        how="left",
    )

    # Compute log2(CPM + 1) across all 63,677 genes
    mat = df_cnt[sample_cols].to_numpy(dtype=np.float64)
    lib_sizes = mat.sum(axis=0)
    cpm = (mat / np.maximum(lib_sizes, 1.0)) * 1e6
    log2_cpm = np.log2(cpm + 1.0).astype(np.float32)

    # Load clinical
    clin = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "BeatAML_clinical.xlsx")
    clin = clin[clin["dbgap_rnaseq_sample"].isin(sample_cols)].copy()
    # Keep AML samples (exclude NonAML, healthy controls handled separately if needed)
    clin_aml = clin[clin["ELN2017"] != "NonAML"].copy()
    # Prefer de novo / initial diagnosis when subject has multiple RNA samples
    clin_aml["is_init"] = clin_aml["specimenGroups"].astype(str).str.contains("Initial", case=False, na=False).astype(int)
    clin_aml["is_dn"] = (clin_aml["isDenovo"].astype(str).str.upper() == "TRUE").astype(int)
    clin_aml = clin_aml.sort_values(["is_init", "is_dn", "dbgap_rnaseq_sample"], ascending=[False, False, True])
    clin_aml = clin_aml.drop_duplicates("dbgap_subject_id").reset_index(drop=True)

    # Parse WES mutations for DNMT3A, KIT, NRAS, KRAS, ASXL2, etc.
    wes = pd.read_csv(BASE / "BeatAML2" / "测序数据" / "beataml_wes_wv1to4_mutations_dbgap.txt", sep="\t", low_memory=False)
    # Check WES sample ID column
    wes_id_col = "dbgap_sample_id" if "dbgap_sample_id" in wes.columns else wes.columns[0]
    wes_gene_col = "symbol" if "symbol" in wes.columns else [c for c in wes.columns if "sym" in c.lower() or "gene" in c.lower()][0]
    for g in ["DNMT3A", "KIT", "NRAS", "KRAS", "IDH1", "IDH2", "TET2", "ASXL2", "FLT3"]:
        mut_samples = set(wes.loc[wes[wes_gene_col] == g, wes_id_col].dropna().astype(str))
        clin_aml[f"{g}_wes_mut"] = clin_aml["dbgap_dnaseq_sample"].astype(str).isin(mut_samples).astype(int)

    # Harmonize core driver flags
    fus = clin_aml["consensusAMLFusions"].fillna("").astype(str)
    dx = clin_aml["specificDxAtAcquisition"].fillna("").astype(str)
    karyo = clin_aml["karyotype"].fillna("").astype(str)

    clin_aml["NPM1_mut"] = (clin_aml["NPM1"].astype(str).str.lower() == "positive").astype(int)
    clin_aml["TP53_mut"] = clin_aml["TP53"].notna().astype(int)
    clin_aml["TP53_mut_class"] = clin_aml["TP53"].apply(classify_tp53_mut)
    clin_aml["TP53_vaf"] = clin_aml["TP53"].apply(extract_max_vaf)
    clin_aml["del17p"] = karyo.str.contains(r"del\(17\)|-17|17p", case=False, regex=True).astype(int)
    clin_aml["CBFB_MYH11"] = (
        fus.str.contains("CBFB-MYH11", case=False)
        | dx.str.contains("CBFB-MYH11", case=False)
    ).astype(int)
    clin_aml["RUNX1_RUNX1T1"] = (
        fus.str.contains("RUNX1-RUNX1T1", case=False)
        | dx.str.contains("RUNX1-RUNX1T1", case=False)
    ).astype(int)
    clin_aml["FLT3_ITD_mut"] = (clin_aml["FLT3-ITD"].astype(str).str.lower() == "positive").astype(int)

    # Survival
    clin_aml["OS_days"] = pd.to_numeric(clin_aml["overallSurvival"], errors="coerce")
    clin_aml["OS_event"] = clin_aml["vitalStatus"].map({"Dead": 1, "Alive": 0})
    clin_aml["BM_blast"] = pd.to_numeric(clin_aml["%.Blasts.in.BM"], errors="coerce")
    clin_aml["PB_blast"] = pd.to_numeric(clin_aml["%.Blasts.in.PB"], errors="coerce")
    clin_aml["WBC"] = pd.to_numeric(clin_aml["wbcCount"], errors="coerce")
    clin_aml["Age"] = pd.to_numeric(clin_aml["ageAtDiagnosis"], errors="coerce")

    # Merge van Galen cell-type fractions
    vg = pd.read_excel(BASE / "BeatAML2" / "非测序数据" / "beataml2_manuscript_vg_cts.xlsx")
    clin_aml = clin_aml.merge(vg, on="dbgap_rnaseq_sample", how="left")

    keep_samples = clin_aml["dbgap_rnaseq_sample"].tolist()
    sample_idx = [sample_cols.index(s) for s in keep_samples]
    sub_cpm = cpm[:, sample_idx]
    sub_log2 = log2_cpm[:, sample_idx]

    # Filter genes: expressed (CPM >= 0.2) in at least 5% of all AML OR at least 20% of any target subtype
    mask_keep = (sub_cpm >= 0.2).mean(axis=1) >= 0.05
    for flag in ["NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1"]:
        idx_f = np.where(clin_aml[flag].values == 1)[0]
        if len(idx_f) > 0:
            mask_keep |= (sub_cpm[:, idx_f] >= 0.2).mean(axis=1) >= 0.20
    # Always keep key driver genes
    always_keep = b_genes["display_label"].isin(["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "HOXA9", "HOXA10", "MEIS1", "LINC00649", "HOTAIRM1", "HOTTIP", "HOTAIR"]).values
    mask_keep |= always_keep

    b_genes_f = b_genes.loc[mask_keep].reset_index(drop=True)
    # Deduplicate by display_label keeping highest mean expression
    means = sub_log2[mask_keep].mean(axis=1)
    b_genes_f["mean_log2cpm"] = means
    b_genes_f["orig_pos"] = np.where(mask_keep)[0]
    b_genes_f = b_genes_f.sort_values("mean_log2cpm", ascending=False).drop_duplicates("display_label").reset_index(drop=True)

    expr_df = pd.DataFrame(
        sub_log2[b_genes_f["orig_pos"].values, :],
        index=b_genes_f["display_label"].values,
        columns=keep_samples,
    )
    expr_df.index.name = "gene_symbol"
    b_genes_f.drop(columns=["orig_pos"]).to_parquet(OUT / "beataml2_gene_meta.parquet", index=False)
    expr_df.to_parquet(OUT / "beataml2_expr_log2cpm.parquet")
    clin_aml.to_parquet(OUT / "beataml2_meta.parquet", index=False)

    print(f"BeatAML2 saved: expr={expr_df.shape}, meta={clin_aml.shape}")
    print(
        f"  Subtypes -> NPM1={clin_aml['NPM1_mut'].sum()}, TP53={clin_aml['TP53_mut'].sum()}, "
        f"CBFB-MYH11={clin_aml['CBFB_MYH11'].sum()}, RUNX1-RUNX1T1={clin_aml['RUNX1_RUNX1T1'].sum()}"
    )
    print(f"  BeatAML2 TP53 classes: {clin_aml.loc[clin_aml['TP53_mut']==1, 'TP53_mut_class'].value_counts().to_dict()}")


def map_tcga_star_uuids(uuids: list[str]) -> dict[str, str]:
    cache = OUT / "tcga_star_uuid_map.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    print(f"Querying GDC API metadata (tiny JSON) for {len(uuids)} local STAR UUIDs...")
    payload = {
        "filters": {"op": "in", "content": {"field": "file_id", "value": uuids}},
        "fields": "file_id,cases.submitter_id,cases.samples.submitter_id",
        "format": "JSON",
        "size": 500,
    }
    req = urllib.request.Request(
        "https://api.gdc.cancer.gov/files",
        data=json.dumps(payload).encode("utf-8"),
        headers={"User-Agent": "Mozilla/5.0", "Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        hits = json.loads(r.read().decode("utf-8"))["data"]["hits"]
    mapping = {}
    for h in hits:
        if h.get("cases"):
            mapping[h["file_id"]] = h["cases"][0]["submitter_id"]
    cache.write_text(json.dumps(mapping, indent=2), encoding="utf-8")
    print(f"Mapped {len(mapping)} / {len(uuids)} local STAR files to TCGA patient barcodes")
    return mapping


def prepare_tcga_laml(hgnc_df: pd.DataFrame):
    print("\n=== 2. Building TCGA-LAML cohort (local 151 GDC STAR files + TCGA_S1 + CDR + GISTIC2 + miRNA) ===")
    star_dir = BASE / "TCGA_LAML" / "测序数据" / "TCGA" / "GDCdata" / "TCGA-LAML" / "Transcriptome_Profiling" / "Gene_Expression_Quantification"
    star_files = sorted(star_dir.rglob("*.tsv"))
    uuids = [p.parent.name for p in star_files]
    uuid_to_case = map_tcga_star_uuids(uuids)

    tpm_cols = {}
    gene_meta = None
    for p in star_files:
        uid = p.parent.name
        case_id = uuid_to_case.get(uid)
        if not case_id or case_id in tpm_cols:
            continue
        df = pd.read_csv(p, sep="\t", comment="#", usecols=["gene_id", "gene_name", "gene_type", "tpm_unstranded"])
        df = df[df["gene_id"].str.startswith("ENSG")].reset_index(drop=True)
        if gene_meta is None:
            gene_meta = df[["gene_id", "gene_name", "gene_type"]].copy()
        tpm_cols[case_id] = df["tpm_unstranded"].to_numpy(dtype=np.float32)

    tpm_mat = pd.DataFrame(tpm_cols, index=gene_meta["gene_id"].values)
    # Deduplicate gene_name keeping highest mean TPM
    gene_meta["mean_tpm"] = tpm_mat.mean(axis=1).values
    gene_meta["ensembl_clean"] = gene_meta["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    gene_meta = gene_meta.merge(
        hgnc_df.rename(columns={"symbol": "gene_name"}),
        on="gene_name",
        how="left",
    )
    # Filter expressed genes (TPM >= 0.2 in >= 5% samples or key drivers)
    expr_mask = (tpm_mat.values >= 0.2).mean(axis=1) >= 0.05
    expr_mask |= gene_meta["gene_name"].isin(["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "HOXA9", "HOXA10", "MEIS1", "LINC00649", "HOTAIRM1", "HOTTIP", "HOTAIR"]).values
    gm_f = gene_meta.loc[expr_mask].copy()
    gm_f["orig_i"] = np.where(expr_mask)[0]
    gm_f = gm_f.sort_values("mean_tpm", ascending=False).drop_duplicates("gene_name").reset_index(drop=True)

    log2_tpm = np.log2(tpm_mat.iloc[gm_f["orig_i"].values].to_numpy(dtype=np.float32) + 1.0)
    expr_df = pd.DataFrame(log2_tpm, index=gm_f["gene_name"].values, columns=tpm_mat.columns)
    expr_df.index.name = "gene_symbol"

    # Clinical from TCGA_S1 + TCGA-CDR + GISTIC2 CNV
    s1 = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA_S1.xlsx")
    s1["patient_id"] = "TCGA-AB-" + s1["TCGA Patient ID"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()

    def is_pos(col):
        v = col.fillna("").astype(str).str.strip()
        return ((v != "") & (~v.isin(["None", "none", "WT", "NA", "nan", "-"]))).astype(int)

    meta = pd.DataFrame({"patient_id": list(expr_df.columns)})
    meta = meta.merge(s1, on="patient_id", how="left")

    # Merge official TCGA-CDR survival
    cdr = pd.read_excel(BASE / "TCGA-LAML" / "非测序数据" / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
    cdr_laml = cdr[cdr["type"] == "LAML"][["bcr_patient_barcode", "OS", "OS.time", "PFI", "PFI.time"]].rename(
        columns={"bcr_patient_barcode": "patient_id", "OS": "CDR_OS_event", "OS.time": "CDR_OS_days"}
    )
    meta = meta.merge(cdr_laml, on="patient_id", how="left")

    # Merge GISTIC2 TP53 copy number
    gistic = pd.read_csv(BASE / "TCGA_LAML" / "测序数据" / "Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz", sep="\t")
    tp53_cnv_row = gistic[gistic.iloc[:, 0] == "TP53"]
    if len(tp53_cnv_row) > 0:
        cnv_s = tp53_cnv_row.iloc[0, 1:]
        cnv_map = {str(k)[:12]: float(v) for k, v in cnv_s.items()}
        meta["TP53_cnv"] = meta["patient_id"].map(cnv_map)
    else:
        meta["TP53_cnv"] = np.nan

    meta["NPM1_mut"] = is_pos(meta["NPM1"])
    meta["TP53_mut"] = is_pos(meta["TP53"])
    meta["TP53_mut_class"] = meta["TP53"].apply(classify_tp53_mut)
    meta["del17p"] = (meta["TP53_cnv"] <= -1).astype(int)
    meta["CBFB_MYH11"] = meta["MYH11-CBFB"].fillna("").astype(str).str.contains("CBFB", case=False).astype(int)
    meta["RUNX1_RUNX1T1"] = meta["RUNX1-RUNX1T1"].fillna("").astype(str).str.contains("RUNX1", case=False).astype(int)
    meta["FLT3_mut"] = is_pos(meta["FLT3"])
    meta["DNMT3A_mut"] = is_pos(meta["DNMT3A"])
    meta["KIT_mut"] = is_pos(meta["KIT"])
    meta["OS_days"] = pd.to_numeric(meta["CDR_OS_days"], errors="coerce")
    meta["OS_event"] = pd.to_numeric(meta["CDR_OS_event"], errors="coerce")
    meta["EFS_months"] = pd.to_numeric(meta["EFS months    3.31.12"], errors="coerce")
    meta["BM_blast"] = pd.to_numeric(meta["%BM Blast"], errors="coerce")
    meta["PB_blast"] = pd.to_numeric(meta["%PB Blast"], errors="coerce")
    meta["WBC"] = pd.to_numeric(meta["WBC"], errors="coerce")
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    meta["FAB"] = meta["FAB"].astype(str)
    meta["Risk_Cyto"] = meta["RISK (Cyto)"].astype(str)
    meta["Risk_Mol"] = meta["RISK (Molecular)"].astype(str)

    # Keep clean columns for meta
    keep_meta_cols = [
        "patient_id", "Sex", "Race", "FAB", "Age", "BM_blast", "PB_blast", "WBC",
        "Cytogenetics", "Cytogenetic Classification", "Risk_Cyto", "Risk_Mol",
        "NPM1_mut", "TP53_mut", "TP53_mut_class", "TP53_cnv", "del17p",
        "CBFB_MYH11", "RUNX1_RUNX1T1", "FLT3_mut", "DNMT3A_mut", "KIT_mut",
        "OS_days", "OS_event", "EFS_months", "PFI", "PFI.time",
    ]
    meta_clean = meta[[c for c in keep_meta_cols if c in meta.columns]].copy()

    # Also save TCGA miRNA matrix
    mir = pd.read_csv(BASE / "TCGA_LAML" / "测序数据" / "miRNA_GA_gene.gz", sep="\t")
    mir = mir.set_index("sample")
    mir.columns = [c[:12] for c in mir.columns]
    mir = mir.loc[:, ~mir.columns.duplicated()]
    mir.to_parquet(OUT / "tcga_laml_mirna.parquet")

    gm_f.drop(columns=["orig_i"]).to_parquet(OUT / "tcga_laml_gene_meta.parquet", index=False)
    expr_df.to_parquet(OUT / "tcga_laml_expr_log2tpm.parquet")
    meta_clean.to_parquet(OUT / "tcga_laml_meta.parquet", index=False)

    print(f"TCGA-LAML saved: expr={expr_df.shape}, meta={meta_clean.shape}, mirna={mir.shape}")
    print(
        f"  Subtypes -> NPM1={meta_clean['NPM1_mut'].sum()}, TP53={meta_clean['TP53_mut'].sum()}, "
        f"CBFB-MYH11={meta_clean['CBFB_MYH11'].sum()}, RUNX1-RUNX1T1={meta_clean['RUNX1_RUNX1T1'].sum()}"
    )


def prepare_stjude(hgnc_df: pd.DataFrame):
    print("\n=== 3. Building St. Jude Pediatric AML 2024 cohort (887 RNA-seq + subtypes + AAML1031/AML08 OS & EFS) ===")
    cpm_df = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "测序数据" / "aml_stjude_2024_data_mrna_seq_cpm.txt", sep="\t")
    cpm_df = cpm_df.dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
    sample_ids = list(cpm_df.columns)
    log2_cpm = np.log2(cpm_df.to_numpy(dtype=np.float32) + 1.0)
    expr_df = pd.DataFrame(log2_cpm, index=cpm_df.index, columns=sample_ids)
    expr_df.index.name = "gene_symbol"

    smp = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_sample.tsv", sep="\t", comment="#")
    pat = pd.read_csv(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "cbioportal_aml_stjude_2024_clinical_patient.tsv", sep="\t", comment="#")
    meta = pd.DataFrame({"sampleId": sample_ids}).merge(smp, on="sampleId", how="left").merge(pat, on="patientId", how="left")

    # Merge MOESM4 Supplementary Table 22 (AAML1031) & Table 24 (AML08) survival + Table 7 mutations
    xl4 = pd.ExcelFile(BASE / "StJude_Pediatric_AML_2024" / "非测序数据" / "41588_2023_1640_MOESM4_ESM.xlsx")
    st22 = pd.read_excel(xl4, sheet_name="Supplementary Table 22", skiprows=1)
    st24 = pd.read_excel(xl4, sheet_name="Supplementary Table 24", skiprows=1)
    st7 = pd.read_excel(xl4, sheet_name="Supplementary Table 7", skiprows=1)

    print("  ST22 cols[:8]:", list(st22.columns[:8]), "shape:", st22.shape)
    print("  ST24 cols[:8]:", list(st24.columns[:8]), "shape:", st24.shape)
    print("  ST7 cols[:8]:", list(st7.columns[:8]), "shape:", st7.shape)

    # Extract survival from ST22 and ST24
    surv_rows = []
    # ST22 id column
    id22 = st22.columns[0]
    os_t22 = [c for c in st22.columns if "overall survival time" in str(c).lower()][0]
    os_e22 = [c for c in st22.columns if "os label" in str(c).lower()][0]
    efs_t22 = [c for c in st22.columns if "event free survival time" in str(c).lower()][0]
    efs_e22 = [c for c in st22.columns if "efs label" in str(c).lower()][0]
    s22 = st22[[id22, os_t22, os_e22, efs_t22, efs_e22]].copy()
    s22.columns = ["match_id", "OS_days", "OS_event", "EFS_days", "EFS_event"]
    s22["surv_source"] = "AAML1031"
    surv_rows.append(s22)

    id24 = st24.columns[0]
    os_t24 = [c for c in st24.columns if "ostime" in str(c).lower()][0]
    os_e24 = [c for c in st24.columns if "os_label" in str(c).lower()][0]
    efs_t24 = [c for c in st24.columns if "efstime" in str(c).lower()][0]
    efs_e24 = [c for c in st24.columns if "efs_label" in str(c).lower() or "efs" in str(c).lower() and "label" in str(c).lower()]
    efs_e24_col = efs_e24[0] if efs_e24 else None
    s24 = pd.DataFrame({
        "match_id": st24[id24],
        "OS_days": st24[os_t24],
        "OS_event": st24[os_e24],
        "EFS_days": st24[efs_t24],
        "EFS_event": st24[efs_e24_col] if efs_e24_col else np.nan,
        "surv_source": "AML08",
    })
    surv_rows.append(s24)
    surv_all = pd.concat(surv_rows, ignore_index=True).dropna(subset=["match_id"])
    surv_all["match_id"] = surv_all["match_id"].astype(str).str.strip()
    surv_all = surv_all.drop_duplicates("match_id")

    # Match on patientId or sampleId prefix
    meta["pid_clean"] = meta["patientId"].astype(str).str.strip()
    meta["sid_clean"] = meta["sampleId"].astype(str).str.strip()
    # Try direct match on patientId first, then sampleId
    m1 = meta["pid_clean"].isin(set(surv_all["match_id"])).sum()
    m2 = meta["sid_clean"].isin(set(surv_all["match_id"])).sum()
    print(f"  Survival matches -> by patientId={m1}, by sampleId={m2}")
    if m1 >= m2:
        meta = meta.merge(surv_all, left_on="pid_clean", right_on="match_id", how="left")
    else:
        meta = meta.merge(surv_all, left_on="sid_clean", right_on="match_id", how="left")

    # Parse somatic mutations from ST7 for TP53, NPM1, KIT, FLT3, NRAS, KRAS
    st7_pat_col = st7.columns[0]
    st7_gene_col = [c for c in st7.columns if "gene" in str(c).lower()][0]
    for g in ["TP53", "NPM1", "KIT", "FLT3", "NRAS", "KRAS", "WT1", "CEBPA"]:
        mut_ids = set(st7.loc[st7[st7_gene_col].astype(str) == g, st7_pat_col].dropna().astype(str).str.strip())
        meta[f"{g}_st7_mut"] = (meta["pid_clean"].isin(mut_ids) | meta["sid_clean"].isin(mut_ids)).astype(int)

    mc = meta["MOLECULAR_CATEGORY"].fillna("").astype(str)
    meta["NPM1_mut"] = ((mc == "NPM1") | (meta["NPM1_st7_mut"] == 1)).astype(int)
    meta["TP53_mut"] = (meta["TP53_st7_mut"] == 1).astype(int)
    meta["CBFB_MYH11"] = (mc == "CBFB::MYH11").astype(int)
    meta["RUNX1_RUNX1T1"] = (mc == "RUNX1::RUNX1T1").astype(int)
    meta["BM_blast"] = pd.to_numeric(meta["BLASTS"], errors="coerce")
    meta["WBC"] = pd.to_numeric(meta["WBC"], errors="coerce")
    meta["Age"] = pd.to_numeric(meta["DIAGNOSIS_AGE"], errors="coerce")
    meta["OS_days"] = pd.to_numeric(meta["OS_days"], errors="coerce")
    meta["OS_event"] = pd.to_numeric(meta["OS_event"], errors="coerce")
    meta["EFS_days"] = pd.to_numeric(meta["EFS_days"], errors="coerce")
    meta["EFS_event"] = pd.to_numeric(meta["EFS_event"], errors="coerce")

    # Gene meta annotated with HGNC
    sj_gm = pd.DataFrame({"gene_symbol": expr_df.index}).merge(
        hgnc_df.rename(columns={"symbol": "gene_symbol"}),
        on="gene_symbol",
        how="left",
    )
    sj_gm.to_parquet(OUT / "stjude_gene_meta.parquet", index=False)
    expr_df.to_parquet(OUT / "stjude_expr_log2cpm.parquet")
    meta.to_parquet(OUT / "stjude_meta.parquet", index=False)

    print(f"StJude saved: expr={expr_df.shape}, meta={meta.shape}")
    print(
        f"  Subtypes -> NPM1={meta['NPM1_mut'].sum()}, TP53={meta['TP53_mut'].sum()}, "
        f"CBFB-MYH11={meta['CBFB_MYH11'].sum()}, RUNX1-RUNX1T1={meta['RUNX1_RUNX1T1'].sum()}"
    )
    for grp in ["NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1"]:
        sub = meta[meta[grp] == 1]
        print(f"  StJude {grp}: n={len(sub)}, with OS={sub['OS_days'].notna().sum()}, events={int(sub['OS_event'].fillna(0).sum())}")


if __name__ == "__main__":
    hgnc_df = build_ncrna_catalog_and_hgnc()
    prepare_beataml2(hgnc_df)
    prepare_tcga_laml(hgnc_df)
    prepare_stjude(hgnc_df)
    print("\n=== ALL THREE BULK COHORTS PREPARED SUCCESSFULLY ===")
