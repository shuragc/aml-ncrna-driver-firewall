import urllib.request
from pathlib import Path

RAW_DIR = Path("data/raw/beataml")
RAW_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0"}

LFS_FILES = [
    "beataml_waves1to4_norm_exp_dbgap.txt",
    "beataml_waves1to4_counts_dbgap.txt",
    "beataml_wv1to4_clinical.xlsx",
    "beataml_wes_wv1to4_mutations_dbgap.txt",
    "beataml_waves1to4_sample_mapping.xlsx",
]


def download_lfs(filename: str):
    dest = RAW_DIR / filename
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"[SKIP] {dest} already downloaded ({dest.stat().st_size:,} bytes)")
        return
    url = f"https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/{filename}"
    print(f"[GET LFS] {url} -> {dest}")
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=300) as resp:
            chunk_size = 1024 * 1024
            total = 0
            with open(dest, "wb") as f:
                while True:
                    chunk = resp.read(chunk_size)
                    if not chunk:
                        break
                    f.write(chunk)
                    total += len(chunk)
        print(f"  OK ({total:,} bytes)")
    except Exception as e:
        print(f"  FAIL {filename}: {e}")


def main():
    for fn in LFS_FILES:
        download_lfs(fn)
    print("=== Done BeatAML 2.0 LFS downloads ===")


if __name__ == "__main__":
    main()
