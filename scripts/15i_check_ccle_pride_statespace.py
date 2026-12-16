import os, shutil, urllib.request, json

# Clean up HTML stub folder if files are < 30KB HTML
stub_dir = r"C:\omics_data_repos\BeatAML_Proteomics_PMC10829797"
if os.path.exists(stub_dir):
    first_f = os.path.join(stub_dir, "测序数据", "mmc2.csv")
    if os.path.exists(first_f):
        with open(first_f, "rb") as fh:
            head = fh.read(200)
        if b"<html" in head.lower() or b"<!doctype" in head.lower():
            shutil.rmtree(stub_dir)
            print("Removed HTML challenge stub folder:", stub_dir)

# 1. Check Jayavelu 2022 (PMID 35303420) & Kramer/Gosline & Nusinow 2020 CCLE proteomics direct open URLs
def check_url(label, url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=15) as r:
            print(f"  [OK {r.status}] {label}: len={r.headers.get('Content-Length')} type={r.headers.get('Content-Type')} | {url}")
    except Exception as e:
        print(f"  [ERR] {label}: {e}")

print("\n=== Checking Direct Open Proteomics Sources ===")
# Gygi Lab Harvard CCLE Mass-Spec Proteomics (Nusinow et al., Cell 2020)
check_url("CCLE_Gygi_Protein", "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz")
check_url("CCLE_Gygi_SampleInfo", "https://gygi.hms.harvard.edu/data/ccle/sample_info.csv")
# DepMap / Broad CCLE RNA-seq TPM (small or cBioPortal CCLE)
check_url("GDC_Jayavelu_check", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=35303420")
# PRIDE API check for Jayavelu PXD023201 (correct v2 endpoint /files without filter)
try:
    req = urllib.request.Request("https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD023201/files?pageSize=20", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as r:
        data = json.loads(r.read().decode())
    print(f"\nPRIDE PXD023201 files sample ({len(data)} returned):")
    for f in data[:10]:
        print(" ", f.get("fileName"), f.get("fileCategory", {}).get("value"), round(f.get("fileSizeBytes", 0)/1e6, 2), "MB")
except Exception as e:
    print("PRIDE err:", e)

# Also check PRIDE for BeatAML Proteomics (PXD034663 / PXD023201 / search AML proteomics)
try:
    req = urllib.request.Request("https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD023201", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as r:
        d = json.loads(r.read().decode())
    print("PXD023201 title:", d.get("title"))
except Exception as e:
    print("PXD023201 meta err:", e)

# 2. Inspect AML_StateSpace_2025 metadata & genotype tables
import pandas as pd
ss = r"C:\omics_data_repos\AML_StateSpace_2025\非测序数据\原文及配套资料\repository\R\data"
scm = pd.read_csv(os.path.join(ss, "SingleCell_Metadata.csv.gz"), low_memory=False)
print(f"\n=== AML_StateSpace_2025 SingleCell_Metadata: {scm.shape} ===")
print("Unique orig.ident:", scm["orig.ident"].nunique())
print("celltype.l3 counts:\n", scm["celltype.l3"].value_counts().head(15).to_string())
print("celltype.aml counts:\n", scm["celltype.aml"].value_counts(dropna=False).head(15).to_string())

geno_dir = os.path.join(ss, "single_cell_mutation_data")
gfiles = sorted(os.listdir(geno_dir))
print(f"\nSingle-cell genotype tables ({len(gfiles)}):", gfiles[:10])
g0 = pd.read_csv(os.path.join(geno_dir, gfiles[0]))
print(f"Sample genotype table {gfiles[0]}: shape={g0.shape}, cols={list(g0.columns)}")
print(g0.head(3).to_string())
