import os
import json
import gzip
import urllib.request
import urllib.error
from pathlib import Path
import pandas as pd

RAW_DIR = Path("data/raw/tcga_laml")
RAW_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}


def download_file(url: str, dest: Path, force: bool = False) -> bool:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"[SKIP] {dest} already exists ({dest.stat().st_size:,} bytes)")
        return True
    print(f"[GET] {url} -> {dest}")
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=120) as resp:
            data = resp.read()
        dest.write_bytes(data)
        print(f"  OK ({len(data):,} bytes)")
        return True
    except Exception as e:
        print(f"  FAIL: {e}")
        return False


def fetch_json(url: str):
    req = urllib.request.Request(url, headers={**HEADERS, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main():
    print("=== 1. Downloading TCGA-LAML from UCSC Xena (GDC hub) ===")
    xena_files = {
        "TCGA-LAML.star_tpm.tsv.gz": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LAML.star_tpm.tsv.gz",
        "TCGA-LAML.star_counts.tsv.gz": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LAML.star_counts.tsv.gz",
        "TCGA-LAML.mirna.tsv.gz": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LAML.mirna.tsv.gz",
        "TCGA-LAML.clinical.tsv.gz": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LAML.clinical.tsv.gz",
        "TCGA-LAML.somaticmutation_snv.tsv.gz": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-LAML.somaticmutation_snv.tsv.gz",
        "gencode.v36.annotation.gtf.gene.probemap": "https://gdc-hub.s3.us-east-1.amazonaws.com/download/gencode.v36.annotation.gtf.gene.probemap",
    }
    for fname, url in xena_files.items():
        download_file(url, RAW_DIR / fname)

    # Also check legacy TCGA-LAML miRNA mature strand if available on Xena TCGA hub
    download_file(
        "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.LAML.sampleMap%2FmiRNA_HiSeq_gene.gz",
        RAW_DIR / "TCGA.LAML.miRNA_HiSeq_gene.gz",
    )

    print("\n=== 2. Downloading TCGA-LAML clinical & subtype annotations from cBioPortal (laml_tcga_pub & laml_tcga) ===")
    for study in ["laml_tcga_pub", "laml_tcga"]:
        for data_type in ["PATIENT", "SAMPLE"]:
            out_json = RAW_DIR / f"cbioportal_{study}_{data_type.lower()}_clinical.json"
            if not out_json.exists():
                url = f"https://www.cbioportal.org/api/studies/{study}/clinical-data?clinicalDataType={data_type}&pageSize=100000"
                try:
                    data = fetch_json(url)
                    out_json.write_text(json.dumps(data), encoding="utf-8")
                    print(f"  OK {study} {data_type}: {len(data):,} records")
                except Exception as e:
                    print(f"  FAIL {study} {data_type}: {e}")
            else:
                print(f"[SKIP] {out_json} exists")

        # Also fetch molecular profiles & mutations for key AML driver genes
        mp_path = RAW_DIR / f"cbioportal_{study}_molecular_profiles.json"
        if not mp_path.exists():
            try:
                mps = fetch_json(f"https://www.cbioportal.org/api/studies/{study}/molecular-profiles")
                mp_path.write_text(json.dumps(mps, indent=2), encoding="utf-8")
                print(f"  OK {study} molecular profiles: {[m['molecularProfileId'] for m in mps]}")
            except Exception as e:
                print(f"  FAIL {study} molecular profiles: {e}")

    # Download mutations from laml_tcga_pub_mutations (NEJM 2013 curated AML drivers!)
    mut_json = RAW_DIR / "cbioportal_laml_tcga_pub_mutations.json"
    if not mut_json.exists():
        url = "https://www.cbioportal.org/api/molecular-profiles/laml_tcga_pub_mutations/mutations?sampleListId=laml_tcga_pub_sequenced&projection=DETAILED&pageSize=100000"
        try:
            data = fetch_json(url)
            mut_json.write_text(json.dumps(data), encoding="utf-8")
            print(f"  OK laml_tcga_pub_mutations: {len(data):,} mutation calls")
        except Exception as e:
            print(f"  FAIL laml_tcga_pub_mutations: {e}")

    print("\n=== Done TCGA-LAML download ===")


if __name__ == "__main__":
    main()
