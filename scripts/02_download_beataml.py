import json
import urllib.request
from pathlib import Path

RAW_DIR = Path("data/raw/beataml")
RAW_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}


def fetch_json(url: str):
    req = urllib.request.Request(url, headers={**HEADERS, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def download_file(url: str, dest: Path, force: bool = False) -> bool:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"[SKIP] {dest} already exists ({dest.stat().st_size:,} bytes)")
        return True
    print(f"[GET] {url} -> {dest}")
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=180) as resp:
            data = resp.read()
        dest.write_bytes(data)
        print(f"  OK ({len(data):,} bytes)")
        return True
    except Exception as e:
        print(f"  FAIL: {e}")
        return False


def main():
    print("=== 1. Inspecting biodev/beataml2.0_data GitHub repository ===")
    try:
        items = fetch_json("https://api.github.com/repos/biodev/beataml2.0_data/contents")
        for it in items:
            print(f"  - {it['name']} ({it.get('size', 0):,} bytes)")
        (RAW_DIR / "github_manifest.json").write_text(json.dumps(items, indent=2), encoding="utf-8")

        # Download key clinical, mutation, expression files (skip huge raw drug/bam files if unnecessary)
        wanted_keywords = [
            "clinical", "rnaseq", "gene_cpm", "gene_rpkm", "counts",
            "waves1to4", "mutations", "sample", "cohort"
        ]
        for it in items:
            name = it["name"]
            low = name.lower()
            if it["type"] != "file":
                continue
            # Skip drug AUC files to keep download fast
            if "drug" in low or "probit" in low or "inhibitor" in low:
                continue
            if any(k in low for k in wanted_keywords) or low.endswith((".xlsx", ".txt", ".tsv", ".csv", ".gz")):
                dl_url = it.get("download_url")
                if dl_url:
                    download_file(dl_url, RAW_DIR / name)
    except Exception as e:
        print(f"GitHub biodev/beataml2.0_data failed: {e}")

    print("\n=== 2. Checking cBioPortal aml_ohsu_2022 clinical/mutations as backup/complement ===")
    for study in ["aml_ohsu_2022"]:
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

    print("\n=== Done BeatAML download ===")


if __name__ == "__main__":
    main()
