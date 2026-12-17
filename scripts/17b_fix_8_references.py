import urllib.request, urllib.parse, json, time

FP = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA\results\tables\17_verified_references.json"
with open(FP, "r", encoding="utf-8") as f:
    verified = json.load(f)

def fetch_json(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (mailto:research@example.org)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))

fix_queries = [
    ("Dohner2022_ELN", '"Diagnosis and management of AML in adults: 2022 recommendations"[ti]'),
    ("Bamopoulos2020_AMLCG", 'Bamopoulos[au] AND 2020[dp] AND "acute myeloid leukemia"'),
    ("Zeng2025_BoneMarrowMap", 'Zeng[au] AND Dick[au] AND (2025[dp] OR 2024[dp]) AND ("BoneMarrowMap"[all] OR "single-cell"[ti] OR "leukemia"[ti])'),
    ("Lasry2023_NatCancer", 'Lasry[au] AND 2023[dp] AND "An inflammatory state remodels"[ti] NOT "Correction"[ti]'),
    ("Kuusanmaki2023_VENHMA", 'Kuusanmaki[au] AND "venetoclax"[all] AND (2023[dp] OR 2022[dp] OR 2024[dp])'),
    ("DiNardo2020_VIALEA", 'DiNardo[au] AND 2020[dp] AND "Azacitidine and Venetoclax in Previously Untreated"[ti]'),
    ("Wang2023_NPM1c", 'Wang[au] AND "NPM1c"[ti] AND 2023[dp]'),
    ("Guo2020_LINC00649", '"LINC00649"[ti] AND "acute myeloid leukemia"[ti]'),
]

for key, q in fix_queries:
    try:
        es = fetch_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=3&retmode=json&term=" + urllib.parse.quote(q))
        ids = es["esearchresult"]["idlist"]
        if not ids:
            print(f"[MISS] {key}")
            continue
        pmid = ids[0]
        sm = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={pmid}")["result"][pmid]
        authors = [a["name"] for a in sm.get("authors", [])]
        doi = next((x["value"] for x in sm.get("articleids", []) if x["idtype"] == "doi"), "")
        verified[key] = {
            "pmid": pmid, "doi": doi, "authors": authors[:6],
            "first_author": authors[0] if authors else "", "n_authors": len(authors),
            "title": sm.get("title", "").rstrip("."), "journal": sm.get("source", ""),
            "year": sm.get("pubdate", "")[:4], "volume": sm.get("volume", ""),
            "issue": sm.get("issue", ""), "pages": sm.get("pages", ""),
        }
        print(f"[OK] {key:24s} | PMID={pmid:8s} | {verified[key]['first_author']} ({verified[key]['year']}) {verified[key]['journal']} | {verified[key]['title'][:68]}")
        time.sleep(0.35)
    except Exception as e:
        print(f"[ERR] {key}: {e}")

# Also check Zeng 2025 Nature Medicine (BoneMarrowMap / 21-cohort AML atlas) via CrossRef if PubMed missed
if verified.get("Zeng2025_BoneMarrowMap", {}).get("first_author", "").startswith("Liu"):
    try:
        cr = fetch_json("https://api.crossref.org/works?query=BoneMarrowMap+Zeng+Dick+AML&rows=3")["message"]["items"]
        for it in cr:
            t = it.get("title", [""])[0]
            auths = [f"{a.get('family','')} {a.get('given','')[:1]}" for a in it.get("author", [])]
            if any("Zeng" in a for a in auths):
                yr = str(it.get("published", {}).get("date-parts", [[2025]])[0][0])
                verified["Zeng2025_BoneMarrowMap"] = {
                    "pmid": "", "doi": it.get("DOI", ""), "authors": auths[:6],
                    "first_author": auths[0] if auths else "", "n_authors": len(auths),
                    "title": t, "journal": it.get("container-title", ["Nat Med"])[0] if it.get("container-title") else "bioRxiv / Nat Med",
                    "year": yr, "volume": it.get("volume", ""), "issue": "", "pages": it.get("page", "")
                }
                print(f"[CR OK] Zeng2025_BoneMarrowMap | DOI={it.get('DOI','')} | {auths[0]} ({yr}) {t[:68]}")
                break
    except Exception as e:
        print("CR Zeng err:", e)

with open(FP, "w", encoding="utf-8") as f:
    json.dump(verified, f, indent=2, ensure_ascii=False)
print(f"Updated {FP}: total {len(verified)} verified references.")
