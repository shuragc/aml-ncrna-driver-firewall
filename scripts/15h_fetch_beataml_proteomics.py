import urllib.request, urllib.parse, json, re, os

def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

def download(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 100:
        print(f"  [EXISTS] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
        return
    print(f"  [GET] {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"})
    with urllib.request.urlopen(req, timeout=90) as r, open(dest, "wb") as f:
        while True:
            b = r.read(1024 * 512)
            if not b: break
            f.write(b)
    print(f"  [SAVED] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")

# 1. Inspect PMC10829797 captions for mmc2..mmc7
html = fetch_text("https://pmc.ncbi.nlm.nih.gov/articles/PMC10829797/")
for fn in ["mmc2.csv", "mmc3.xlsx", "mmc4.xlsx", "mmc5.csv", "mmc6.csv", "mmc7.xlsx"]:
    idx = html.find(fn)
    if idx != -1:
        snippet = re.sub(r"<[^>]+>", " ", html[max(0, idx-300):idx+500])
        snippet = re.sub(r"\s+", " ", snippet).strip()
        print(f"[{fn}] {snippet[:260]}")

# Download mmc2..mmc7 into C:\omics_data_repos\BeatAML_Proteomics_PMC10829797\
out_base = r"C:\omics_data_repos\BeatAML_Proteomics_PMC10829797\测序数据"
for fn in ["mmc2.csv", "mmc3.xlsx", "mmc4.xlsx", "mmc5.csv", "mmc6.csv", "mmc7.xlsx"]:
    try:
        download(f"https://pmc.ncbi.nlm.nih.gov/articles/instance/10829797/bin/{fn}", os.path.join(out_base, fn))
    except Exception as e:
        print(f"  ERR {fn}: {e}")

# 2. Also find Jayavelu 2022 Cancer Cell exact PMID/PMC
es = json.loads(fetch_text("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=5&retmode=json&term=" + urllib.parse.quote("Jayavelu[au] AND acute myeloid leukemia")))
pmids = es["esearchresult"]["idlist"]
print("\n=== Jayavelu AML PubMed hits ===")
if pmids:
    sm = json.loads(fetch_text("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pmids)))["result"]
    for p in pmids:
        rec = sm[p]
        pmcid = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "pmc"), "NONE")
        doi = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "doi"), "NONE")
        print(f"  PMID={p} | PMC={pmcid} | DOI={doi} | {rec.get('title','')} ({rec.get('source','')} {rec.get('pubdate','')})")
        if pmcid != "NONE" and "2022" in rec.get("pubdate", ""):
            jhtml = fetch_text(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/")
            jlinks = sorted(set(re.findall(r'href="([^"]*(?:mmc|Data_S|supplement|xlsx|csv)[^"]*)"', jhtml, flags=re.I)))
            for jl in jlinks[:12]:
                print("    JAYAVELU SUPPL:", jl)
