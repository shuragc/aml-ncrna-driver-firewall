import re
import urllib.request
from pathlib import Path

# Inspect available small processed supplementary files in GEO for GSE153281, GSE197387, GSE114981, GSE127508
BASE_URL_LIST = {
    "GSE153281": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153281/suppl/",
    "GSE197387": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197387/suppl/",
    "GSE114981": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114981/suppl/",
    "GSE127508": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE127nnn/GSE127508/suppl/",
}

for gse, url in BASE_URL_LIST.items():
    print(f"\n=== {gse} ({url}) ===")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            html = r.read().decode("utf-8", errors="ignore")
        # Parse <a href="...">filename</a> and sizes
        for line in html.splitlines():
            m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s*(.*)', line)
            if m and not m.group(1).startswith(("?", "/", "Parent")):
                print(" ", m.group(2), " | ", m.group(3).strip())
    except Exception as e:
        print("  ERR:", e)
