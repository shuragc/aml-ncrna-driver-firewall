import json
import urllib.request
from pathlib import Path

RAW_DIR = Path("data/raw/aml_hierarchies")
RAW_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0"}


def fetch_json(url: str):
    req = urllib.request.Request(url, headers={**HEADERS, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def download_file(url: str, dest: Path):
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[SKIP] {dest}")
        return
    print(f"[GET] {url} -> {dest}")
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=120) as resp:
        dest.write_bytes(resp.read())
    print(f"  OK ({dest.stat().st_size:,} bytes)")


def main():
    tree = fetch_json("https://api.github.com/repos/andygxzeng/AMLHierarchies/git/trees/main?recursive=1")
    files = [t["path"] for t in tree.get("tree", []) if t["type"] == "blob"]
    (RAW_DIR / "repo_tree.json").write_text(json.dumps(files, indent=2), encoding="utf-8")
    print(f"Found {len(files)} files in andygxzeng/AMLHierarchies:")
    for f in files:
        print("  ", f)

    # Download signature matrices and precomputed TCGA / BeatAML deconvolution tables
    for f in files:
        low = f.lower()
        if any(k in low for k in ["signature", "cibersort", "tcga", "beataml", "composition", "deconv", "meta", "clinical"]):
            if low.endswith((".txt", ".tsv", ".csv", ".gz")):
                url = f"https://raw.githubusercontent.com/andygxzeng/AMLHierarchies/main/{urllib.request.quote(f)}"
                dest = RAW_DIR / f.replace("/", "__")
                try:
                    download_file(url, dest)
                except Exception as e:
                    print(f"  FAIL {f}: {e}")


if __name__ == "__main__":
    main()
