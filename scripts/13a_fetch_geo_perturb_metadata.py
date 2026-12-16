import urllib.request
import json
import re
import os

WAREHOUSE = r"D:\onedrive\03-仓储\09_大件"

def fetch_url(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")

def list_geo_suppl(gse):
    prefix = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    print(f"\n=== {gse} ({url}) ===")
    try:
        html = fetch_url(url)
        # Parse links and sizes
        lines = html.splitlines()
        for line in lines:
            m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s+([0-9-]+\s+[0-9:]+)\s+(\S+)', line)
            if m:
                fname, _, dt, sz = m.groups()
                if fname != "../":
                    print(f"  {fname:65s} {sz:>10s}")
        # Also fetch filelist.txt if present
        if "filelist.txt" in html:
            fl = fetch_url(url + "filelist.txt")
            fl_lines = [x for x in fl.splitlines() if x.strip()]
            print(f"  [filelist.txt: {len(fl_lines)} lines]")
            for l in fl_lines[:25]:
                print("   ", l[:120])
            if len(fl_lines) > 25:
                print(f"    ... ({len(fl_lines) - 25} more lines)")
    except Exception as e:
        print(f"  ERROR: {e}")

# 1. Inspect our 4 anchor perturbation GSEs
for gse in ["GSE153281", "GSE197387", "GSE114981", "GSE127508"]:
    list_geo_suppl(gse)

# 2. Search NCBI GEO (gds) for NEAT1, GAS5, HOXA10-AS, FTX RNA-seq perturbation studies in human/leukemia/AML/K562
queries = [
    ("NEAT1_KD_KO", '(NEAT1[Title] OR "NEAT1"[All Fields]) AND ("knockdown"[All Fields] OR "knockout"[All Fields] OR "ASO"[All Fields] OR "CRISPR"[All Fields] OR "siRNA"[All Fields] OR "shRNA"[All Fields]) AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'),
    ("GAS5_KD_KO", '(GAS5[Title]) AND ("knockdown"[All Fields] OR "knockout"[All Fields] OR "siRNA"[All Fields] OR "shRNA"[All Fields] OR "CRISPR"[All Fields]) AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'),
    ("HOXA10AS_KD", '("HOXA10-AS"[All Fields] OR "HOXA-AS3"[All Fields]) AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'),
    ("NPM1_dTAG_KD", '("NPM1"[Title] OR "NPM1c"[Title]) AND ("degradation"[All Fields] OR "dTAG"[All Fields] OR "knockdown"[All Fields]) AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'),
]

print("\n=== NCBI GEO SEARCH FOR FORWARD & REVERSE CAUSAL PERTURBATION RNA-SEQ ===")
existing = set(os.listdir(WAREHOUSE))
for label, q in queries:
    print(f"\n--- Query: {label} ---")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmax=12&retmode=json&term=" + urllib.parse.quote(q)
    try:
        res = json.loads(fetch_url(url))
        ids = res["esearchresult"]["idlist"]
        if not ids:
            print("  No hits")
            continue
        sum_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids)
        sres = json.loads(fetch_url(sum_url))["result"]
        for uid in ids:
            rec = sres.get(uid, {})
            acc = rec.get("accession", "")
            title = rec.get("title", "")
            nsamp = rec.get("n_samples", "")
            supp = rec.get("suppfile", "")
            in_wh = "[IN_09_DAJIAN]" if acc in existing else ""
            print(f"  {acc:10s} (n={str(nsamp):3s}) {in_wh} | {title[:95]} | supp={supp}")
    except Exception as e:
        print(f"  ERROR: {e}")
