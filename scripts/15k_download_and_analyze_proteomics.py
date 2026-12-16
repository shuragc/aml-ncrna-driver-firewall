import os, urllib.request, json, gzip
import numpy as np
import pandas as pd
from scipy import stats

OUT_REPO = r"C:\omics_data_repos\CCLE_Gygi_Proteomics_2020"
os.makedirs(os.path.join(OUT_REPO, "测序数据"), exist_ok=True)
os.makedirs(os.path.join(OUT_REPO, "非测序数据"), exist_ok=True)

def download(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        print(f"  [EXISTS] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
        return dest
    print(f"  [GET] {url} -> {dest}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as r, open(dest, "wb") as f:
        while True:
            b = r.read(1024 * 512)
            if not b: break
            f.write(b)
    print(f"  [DONE] {os.path.getsize(dest)/1e6:.2f} MB")
    return dest

# 1. Download Gygi Lab Harvard CCLE TMT Global Proteomics (Nusinow et al., Cell 2020, 30.9 MB) directly into C:\omics_data_repos
prot_gz = download(
    "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz",
    os.path.join(OUT_REPO, "测序数据", "protein_quant_current_normalized.csv.gz")
)

# 2. Check paired CCLE RNA-seq (full GENCODE incl. lncRNAs!) via DepMap / Broad / GEO GSE36133 / cBioPortal CCLE 2019
# First inspect CCLE proteomics columns (cell line names!)
prot_head = pd.read_csv(prot_gz, nrows=5)
print("CCLE Proteomics cols[:15]:", list(prot_head.columns)[:15])
tenplex_cols = [c for c in prot_head.columns if "TenPx" in c]
print(f"Total cell line TenPx columns: {len(tenplex_cols)}")
# Identify myeloid/AML cell lines in CCLE proteomics
aml_lines = [c for c in tenplex_cols if "HAEMATOPOIETIC" in c.upper()]
print(f"Hematopoietic/Lymphoid cell lines in CCLE proteomics: {len(aml_lines)}")
for x in sorted(aml_lines)[:25]:
    print(" ", x)

# Check if CCLE 2019 full RNA-seq TPM (with lncRNAs like NEAT1, GAS5, ZFAS1, SNHG6, HOXA10-AS, FTX!) is directly reachable from Broad / DepMap Figshare / UCSC Xena
urls_to_test = [
    ("Broad_CCLE_2019_RNAseq_TPM", "https://data.broadinstitute.org/ccle/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz"),
    ("Broad_CCLE_SampleInfo", "https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt"),
    ("PRIDE_PXD023201_SEARCH", "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD023201/files?fileCategory=SEARCH&pageSize=20"),
    ("PRIDE_PXD023201_RESULT", "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD023201/files?fileCategory=RESULT&pageSize=20"),
    ("PRIDE_PXD023201_OTHER", "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD023201/files?fileCategory=OTHER&pageSize=20"),
]
print("\n=== Testing Paired CCLE Full-ncRNA RNA-seq & PRIDE Result Endpoints ===")
for lbl, u in urls_to_test:
    try:
        req = urllib.request.Request(u, method="HEAD" if "broadinstitute" in u else "GET", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            if "broadinstitute" in u:
                print(f"  [OK {r.status}] {lbl}: size={int(r.headers.get('Content-Length',0))/1e6:.2f} MB")
            else:
                js = json.loads(r.read().decode())
                print(f"  [OK {r.status}] {lbl}: {len(js)} files -> {[x.get('fileName') for x in js[:5]]}")
    except Exception as e:
        print(f"  [ERR] {lbl}: {e}")
