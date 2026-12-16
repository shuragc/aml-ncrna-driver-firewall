import urllib.request, urllib.parse, json, re

def fetch_url(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")

def list_suppl(gse):
    prefix = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    print(f"\n=== {gse} ===")
    try:
        html = fetch_url(url)
        for line in html.splitlines():
            m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s+([0-9-]+\s+[0-9:]+)\s+(\S+)', line)
            if m and m.group(1) != "../":
                print(f"  {m.group(1):68s} {m.group(4):>8s}")
    except Exception as e:
        print(f"  ERR: {e}")

# Check RNA-seq subseries for Stengel 2021 RUNX1-RUNX1T1 dTAG & Krivtsov 2019 VTP50469 + our lightweight forward/reverse GSEs
for gse in ["GSE153277", "GSE153278", "GSE153279", "GSE153280",
            "GSE197377", "GSE196477", "GSE127507", "GSE127506",
            "GSE114981", "GSE309556", "GSE129624", "GSE168444"]:
    list_suppl(gse)

# Also search RUNX1-RUNX1T1 dTAG RNA-seq specifically
q = '("RUNX1-RUNX1T1"[All Fields] OR "AML1-ETO"[All Fields]) AND ("dTAG"[All Fields] OR "degradation"[All Fields] OR "degron"[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type]'
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmax=10&retmode=json&term=" + urllib.parse.quote(q)
res = json.loads(fetch_url(url))
ids = res["esearchresult"]["idlist"]
if ids:
    sres = json.loads(fetch_url("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids)))["result"]
    print("\n=== RUNX1-RUNX1T1 degron GEO search ===")
    for uid in ids:
        rec = sres.get(uid, {})
        print(f"  {rec.get('accession',''):10s} (n={str(rec.get('n_samples','')):3s}) | {rec.get('title','')[:90]} | supp={rec.get('suppfile','')}")
