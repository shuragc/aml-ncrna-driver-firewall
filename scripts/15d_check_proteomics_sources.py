import urllib.request, json, re, os

def fetch(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

# 1. Check PNNL-CompBio/BeatAMLproteomics & amlresistancenetworks GitHub API for direct protein tables
for repo in ["PNNL-CompBio/BeatAMLproteomics", "PNNL-CompBio/amlresistancenetworks", "biodev/beataml2.0_data"]:
    print(f"\n=== GitHub {repo} ===")
    try:
        data = json.loads(fetch(f"https://api.github.com/repos/{repo}/git/trees/HEAD?recursive=1"))
        paths = [x["path"] for x in data.get("tree", []) if any(k in x["path"].lower() for k in ["prot", "global", "tmt", "csv", "tsv", "txt", "xlsx", "rds", "rda"])]
        for p in paths[:30]:
            print(" ", p)
    except Exception as e:
        print("  ERR:", e)

# 2. Check PubMed Central for Jayavelu 2022 Cancer Cell ("The proteogenomic subtypes of acute myeloid leukemia", PMID 35245448)
print("\n=== Checking Jayavelu 2022 Cancer Cell PMC & Suppl ===")
try:
    es = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pmc&retmode=json&term=Jayavelu+proteogenomic+subtypes+acute+myeloid+leukemia"))
    pmcs = es["esearchresult"]["idlist"]
    print("  PMC IDs:", pmcs)
    for pid in pmcs[:2]:
        # Query PMC OA FTP API
        oa = fetch(f"https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC{pid}")
        print(f"  PMC{pid} OA:", oa[:500])
        # Check article page for Data S1 links
        html = fetch(f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{pid}/")
        links = sorted(set(re.findall(r'href="([^"]*(?:Data_S|mmc|supplement)[^"]*)"', html, flags=re.I)))
        print(f"  PMC{pid} suppl links ({len(links)}):")
        for l in links[:15]:
            print("   ", l)
except Exception as e:
    print("  ERR:", e)

# 3. Also check BeatAML Proteomics paper (Pino/Gosline/Kramer/Traer 2022 Cancer Cell / Cell Reports Medicine) on PMC
print("\n=== Checking BeatAML Proteomics (Kramer/Gosline/Pino 2022) PMC ===")
try:
    es2 = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pmc&retmode=json&term=proteogenomic+landscape+BeatAML+OR+Gosline+proteomics+acute+myeloid+leukemia"))
    pmcs2 = es2["esearchresult"]["idlist"]
    print("  PMC IDs:", pmcs2[:5])
    for pid in pmcs2[:3]:
        summ = json.loads(fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pmc&retmode=json&id={pid}"))["result"][pid]
        print(f"  PMC{pid}: {summ.get('title','')[:110]} ({summ.get('pubdate','')})")
except Exception as e:
    print("  ERR:", e)

# 4. Also check Karakaslar 2025 NPM1 AML study (published in Nature Communications / Blood / Leukemia)
print("\n=== Checking Karakaslar 2025 NPM1 AML & local AML_StateSpace_2025 ===")
try:
    es3 = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&term=Karakaslar+NPM1+AML"))
    pmids3 = es3["esearchresult"]["idlist"]
    print("  PMIDs:", pmids3)
    if pmids3:
        summ3 = json.loads(fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pmids3)))["result"]
        for p in pmids3:
            print(f"  PMID {p}: {summ3[p].get('title','')} | {summ3[p].get('source','')} {summ3[p].get('pubdate','')}")
except Exception as e:
    print("  ERR:", e)
