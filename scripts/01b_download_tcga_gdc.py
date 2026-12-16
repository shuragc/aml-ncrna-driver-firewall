import json
import tarfile
import io
import gzip
import urllib.request
from pathlib import Path
import pandas as pd

RAW_DIR = Path("data/raw/tcga_laml")
RAW_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0", "Content-Type": "application/json"}


def gdc_post(endpoint: str, payload: dict) -> bytes:
    url = f"https://api.gdc.cancer.gov/{endpoint}"
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode("utf-8"),
        headers=HEADERS,
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=300) as resp:
        return resp.read()


def query_gdc_files(data_type: str, workflow: str | None = None):
    content = [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-LAML"}},
        {"op": "=", "content": {"field": "data_type", "value": data_type}},
        {"op": "=", "content": {"field": "access", "value": "open"}},
    ]
    if workflow:
        content.append({"op": "=", "content": {"field": "analysis.workflow_type", "value": workflow}})

    payload = {
        "filters": {"op": "and", "content": content},
        "fields": "file_id,file_name,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,file_size",
        "format": "JSON",
        "size": 1000,
    }
    res = json.loads(gdc_post("files", payload).decode("utf-8"))
    hits = res["data"]["hits"]
    rows = []
    for h in hits:
        case_id = h["cases"][0]["submitter_id"] if h.get("cases") else None
        sample_id = None
        sample_type = None
        if h.get("cases") and h["cases"][0].get("samples"):
            sample_id = h["cases"][0]["samples"][0].get("submitter_id")
            sample_type = h["cases"][0]["samples"][0].get("sample_type")
        rows.append({
            "file_id": h["file_id"],
            "file_name": h["file_name"],
            "case_id": case_id,
            "sample_id": sample_id,
            "sample_type": sample_type,
            "file_size": h.get("file_size", 0),
        })
    return pd.DataFrame(rows)


def download_and_assemble_star():
    out_tpm = RAW_DIR / "tcga_laml_gdc_tpm.parquet"
    out_meta = RAW_DIR / "tcga_laml_gdc_gene_meta.parquet"
    if out_tpm.exists() and out_meta.exists():
        print("[SKIP] TCGA-LAML GDC STAR TPM parquet already exists")
        return

    print("=== Querying GDC API for TCGA-LAML STAR - Counts ===")
    df_files = query_gdc_files("Gene Expression Quantification", "STAR - Counts")
    df_files = df_files.drop_duplicates(subset=["case_id"]).reset_index(drop=True)
    df_files.to_csv(RAW_DIR / "gdc_star_manifest.csv", index=False)
    print(f"Found {len(df_files)} unique TCGA-LAML STAR-Counts files")

    print("Downloading tar.gz bundle from GDC /data ...")
    ids = df_files["file_id"].tolist()
    bundle_bytes = gdc_post("data", {"ids": ids})
    print(f"Downloaded bundle: {len(bundle_bytes):,} bytes")

    file_to_case = dict(zip(df_files["file_id"], df_files["case_id"]))
    tpm_dict = {}
    gene_meta = None

    with tarfile.open(fileobj=io.BytesIO(bundle_bytes), mode="r:*") as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith(".tsv"):
                continue
            parts = member.name.split("/")
            fid = parts[0] if len(parts) > 1 else None
            case_id = file_to_case.get(fid)
            if not case_id:
                continue
            f = tf.extractfile(member)
            df = pd.read_csv(f, sep="\t", comment="#")
            # Drop N_unmapped, N_multimapping, N_noFeature, N_ambiguous summary rows
            df = df[df["gene_id"].str.startswith("ENSG")].reset_index(drop=True)
            if gene_meta is None:
                gene_meta = df[["gene_id", "gene_name", "gene_type"]].copy()
            tpm_dict[case_id] = df["tpm_unstranded"].values

    tpm_df = pd.DataFrame(tpm_dict, index=gene_meta["gene_id"].values)
    tpm_df.index.name = "gene_id"
    gene_meta.to_parquet(out_meta, index=False)
    tpm_df.to_parquet(out_tpm)
    print(f"Saved TCGA-LAML STAR TPM matrix: {tpm_df.shape} -> {out_tpm}")


def download_and_assemble_mirna():
    out_mir = RAW_DIR / "tcga_laml_gdc_mirna_rpm.parquet"
    out_iso = RAW_DIR / "tcga_laml_gdc_isoform_rpm.parquet"
    if out_mir.exists() and out_iso.exists():
        print("[SKIP] TCGA-LAML GDC miRNA parquet already exists")
        return

    print("\n=== Querying GDC API for TCGA-LAML miRNA Expression Quantification ===")
    df_files = query_gdc_files("miRNA Expression Quantification")
    df_files = df_files.drop_duplicates(subset=["case_id"]).reset_index(drop=True)
    df_files.to_csv(RAW_DIR / "gdc_mirna_manifest.csv", index=False)
    print(f"Found {len(df_files)} unique TCGA-LAML miRNA files")

    if len(df_files) > 0:
        bundle_bytes = gdc_post("data", {"ids": df_files["file_id"].tolist()})
        print(f"Downloaded miRNA bundle: {len(bundle_bytes):,} bytes")
        file_to_case = dict(zip(df_files["file_id"], df_files["case_id"]))
        mir_dict = {}
        mir_index = None
        with tarfile.open(fileobj=io.BytesIO(bundle_bytes), mode="r:*") as tf:
            for member in tf.getmembers():
                if not member.isfile() or not member.name.endswith(".txt"):
                    continue
                fid = member.name.split("/")[0]
                case_id = file_to_case.get(fid)
                if not case_id:
                    continue
                df = pd.read_csv(tf.extractfile(member), sep="\t")
                if mir_index is None:
                    mir_index = df["miRNA_ID"].values
                mir_dict[case_id] = df["reads_per_million_miRNA_mapped"].values
        mir_df = pd.DataFrame(mir_dict, index=mir_index)
        mir_df.index.name = "miRNA_ID"
        mir_df.to_parquet(out_mir)
        print(f"Saved TCGA-LAML miRNA RPM matrix: {mir_df.shape} -> {out_mir}")

    # Also grab Isoform Expression Quantification so we have exact mature -3p/-5p strands (e.g., hsa-miR-10a-3p, hsa-miR-196b-5p)!
    print("\n=== Querying GDC API for TCGA-LAML Isoform Expression Quantification (mature miRNAs) ===")
    df_iso = query_gdc_files("Isoform Expression Quantification")
    df_iso = df_iso.drop_duplicates(subset=["case_id"]).reset_index(drop=True)
    print(f"Found {len(df_iso)} unique TCGA-LAML isoform files")
    if len(df_iso) > 0:
        bundle_bytes = gdc_post("data", {"ids": df_iso["file_id"].tolist()})
        print(f"Downloaded isoform bundle: {len(bundle_bytes):,} bytes")
        file_to_case = dict(zip(df_iso["file_id"], df_iso["case_id"]))
        iso_frames = {}
        with tarfile.open(fileobj=io.BytesIO(bundle_bytes), mode="r:*") as tf:
            for member in tf.getmembers():
                if not member.isfile() or not member.name.endswith(".txt"):
                    continue
                fid = member.name.split("/")[0]
                case_id = file_to_case.get(fid)
                if not case_id:
                    continue
                df = pd.read_csv(tf.extractfile(member), sep="\t")
                # Keep mature miRNAs (miRNA_region starts with 'mature,')
                m = df[df["miRNA_region"].str.startswith("mature,")].copy()
                m["mimat"] = m["miRNA_region"].str.replace("mature,", "", regex=False)
                # Group by (miRNA_ID, mimat) and sum RPM
                g = m.groupby(["miRNA_ID", "mimat"])["reads_per_million_miRNA_mapped"].sum()
                g.index = [f"{a}|{b}" for a, b in g.index]
                iso_frames[case_id] = g
        iso_df = pd.DataFrame(iso_frames).fillna(0.0)
        iso_df.index.name = "miRNA_mature"
        iso_df.to_parquet(out_iso)
        print(f"Saved TCGA-LAML mature miRNA RPM matrix: {iso_df.shape} -> {out_iso}")


def download_cbioportal_mutations():
    out_mut = RAW_DIR / "cbioportal_laml_tcga_pub_mutations.json"
    if out_mut.exists() and out_mut.stat().st_size > 1000:
        print("[SKIP] cBioPortal mutations already exist")
        return
    print("\n=== Downloading cBioPortal laml_tcga_pub sample lists & mutations ===")
    req = urllib.request.Request(
        "https://www.cbioportal.org/api/studies/laml_tcga_pub/sample-lists",
        headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        slists = json.loads(r.read().decode("utf-8"))
    print("Sample lists:", [s["sampleListId"] for s in slists])
    sl_id = "laml_tcga_pub_all"
    for s in slists:
        if "sequenced" in s["sampleListId"] or "all" in s["sampleListId"]:
            sl_id = s["sampleListId"]
            if "sequenced" in sl_id:
                break
    url = f"https://www.cbioportal.org/api/molecular-profiles/laml_tcga_pub_mutations/mutations?sampleListId={sl_id}&projection=DETAILED&pageSize=100000"
    req2 = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
    with urllib.request.urlopen(req2, timeout=120) as r:
        data = json.loads(r.read().decode("utf-8"))
    out_mut.write_text(json.dumps(data), encoding="utf-8")
    print(f"Saved {len(data):,} mutations from {sl_id}")

    # Also grab structural variants / fusions!
    out_sv = RAW_DIR / "cbioportal_laml_tcga_pub_sv.json"
    try:
        url_sv = f"https://www.cbioportal.org/api/molecular-profiles/laml_tcga_pub_structural_variants/structural-variants?sampleListId={sl_id}&pageSize=100000"
        req3 = urllib.request.Request(url_sv, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
        with urllib.request.urlopen(req3, timeout=60) as r:
            sv_data = json.loads(r.read().decode("utf-8"))
        out_sv.write_text(json.dumps(sv_data), encoding="utf-8")
        print(f"Saved {len(sv_data):,} structural variants")
    except Exception as e:
        print(f"SV fetch note: {e}")


if __name__ == "__main__":
    download_and_assemble_star()
    download_and_assemble_mirna()
    download_cbioportal_mutations()
    print("\n=== ALL TCGA-LAML GDC + cBioPortal DOWNLOADS COMPLETE ===")
