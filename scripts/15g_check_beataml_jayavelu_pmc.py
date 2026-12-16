import urllib.request, urllib.parse, json, re

def fetch(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

# 1. Find exact PMID & PMC for Jayavelu 2022 "The proteogenomic subtypes of acute myeloid leukemia"
q = '"The proteogenomic subtypes of acute myeloid leukemia"[ti]'
es = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&term=" + urllib.parse.quote(q)))
pmids = es["esearchresult"]["idlist"]
print("Jayavelu 2022 exact PMIDs:", pmids)
if pmids:
    sm = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pmids)))["result"]
    for p in pmids:
        rec = sm[p]
        pmcid = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "pmc"), "NONE")
        doi = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "doi"), "NONE")
        print(f"  PMID={p} | PMC={pmcid} | DOI={doi} | {rec.get('title','')}")

# 2. Check PMC10829797 (BeatAML Proteomics Cell Rep Med 2024, Pino/Gosline/Rodland/Tyner), PMC9327422 (Gosline 2022 Clin Proteomics), PMC9991901 (Leukemia 2023), and Jayavelu PMC if open
pmcs_to_check = ["PMC10829797", "PMC9327422", "PMC9991901", "PMC13309276"]
if pmids:
    pmcid = next((x["value"] for x in sm[pmids[0]].get("articleids", []) if x["idtype"] == "pmc"), None)
    if pmcid:
        pmcs_to_check.insert(0, pmcid)

for pmcid in pmcs_to_check:
    print(f"\n=== {pmcid} Supplementary Links ===")
    try:
        html = fetch(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/")
        links = sorted(set(re.findall(r'href="([^"]*(?:mmc|Data_S|MOESM|suppl|table|xlsx|csv|zip|tsv|txt|synapse|zenodo|figshare)[^"]*)"', html, flags=re.I)))
        for l in links[:20]:
            print(" ", l)
        # Also search for Figshare / Zenodo / GitHub / Synapse / PRIDE URLs in text
        urls = sorted(set(re.findall(r'https?://[^\s"<>]+(?:figshare|zenodo|github|synapse|ebi\.ac\.uk/pride|box\.com|datadryad)[^\s"<>]*', html, flags=re.I)))
        for u in urls[:12]:
            print("  [EXT]", u)
    except Exception as e:
        print("  ERR:", e)

# 3. Also check PMC8971575 or Cell Press OA / Figshare API for BeatAML proteomics ("BeatAML" proteomics on figshare)
print("\n=== Figshare & Zenodo API Search for BeatAML / Jayavelu AML Proteomics ===")
for api_name, url in [
    ("Figshare_BeatAML", "https://api.figshare.com/v2/articles/search"),
    ("Zenodo_AML_Prot", "https://zenodo.org/api/records?q=BeatAML+proteomics&size=5"),
    ("Zenodo_Jayavelu", "https://zenodo.org/api/records?q=Jayavelu+AML+proteomics&size=5"),
    ("Zenodo_AML_Prot2", "https://zenodo.org/api/records?q=%22acute+myeloid+leukemia%22+proteomics+global&size=5"),
]:
    try:
        if "figshare" in url:
            req = urllib.request.Request(url, data=json.dumps({"search_for": "BeatAML proteomics"}).encode(), headers={"Content-Type": "application/json", "User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                res = json.loads(r.read().decode())
            for it in res[:6]:
                print(f"  [Figshare] id={it.get('id')} | {it.get('title','')[:90]} | {it.get('url_public_html','')}")
        else:
            res = json.loads(fetch(url))
            hits = res.get("hits", {}).get("hits", [])
            for h in hits[:5]:
                files = [(f["key"], round(f["size"]/1e6, 2)) for f in h.get("files", [])[:4]]
                print(f"  [{api_name}] id={h.get('id')} | {h.get('metadata',{}).get('title','')[:80]} | files={files}")
    except Exception as e:
        print(f"  [{api_name}] ERR: {e}")
