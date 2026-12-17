import json
import subprocess
import time
import urllib.parse
from pathlib import Path

REF_PATH = Path(r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA\results\tables\17_verified_references.json")


def fetch_json(url: str):
    cmd = ["C:\\Windows\\System32\\curl.exe", "-sS", "--max-time", "15", url]
    out = subprocess.check_output(cmd, text=True, encoding="utf-8", errors="replace")
    return json.loads(out)


def esearch(term: str, retmax: int = 5):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmax": retmax, "retmode": "json"}
    )
    return fetch_json(url)["esearchresult"]["idlist"]


def esummary(pmids):
    if not pmids:
        return {}
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": ",".join(pmids), "retmode": "json"}
    )
    return fetch_json(url)["result"]


def fetch_entry(pmid: str):
    summ = esummary([pmid]).get(pmid, {})
    authors = [a["name"] for a in summ.get("authors", [])[:6]]
    n_authors = len(summ.get("authors", []))
    doi = ""
    for aid in summ.get("articleids", []):
        if aid.get("idtype") == "doi":
            doi = aid.get("value", "")
            break
    year = (summ.get("pubdate", "") or "")[:4]
    title = (summ.get("title", "") or "").rstrip(".")
    return {
        "pmid": pmid,
        "doi": doi,
        "authors": authors,
        "first_author": authors[0] if authors else "",
        "n_authors": n_authors,
        "title": title,
        "journal": summ.get("source", ""),
        "year": year,
        "volume": summ.get("volume", ""),
        "issue": summ.get("issue", ""),
        "pages": summ.get("pages", ""),
    }


# 1. Resolve exact PMIDs for the remaining few queries
search_queries = {
    "Dohner2022_ELN": "Dohner H[Author] AND 2022[DP] AND Blood[Journal] AND ELN[Title/Abstract]",
    "Wang2023_NPM1c": "Wang XQD[Author] AND NPM1[Title] AND Cancer Discov[Journal]",
    "Kuusanmaki2023_Blood": "Kuusanmaki[Author] AND 2023[DP] AND Blood[Journal] AND venetoclax[Title/Abstract]",
    "Salmena2011_ceRNA": "A ceRNA hypothesis: the Rosetta Stone of a hidden RNA language[Title]",
}

found = {}
for k, q in search_queries.items():
    ids = esearch(q, 5)
    summ = esummary(ids)
    print(f"=== {k} ({len(ids)} hits) ===", flush=True)
    for pid in ids:
        d = summ.get(pid, {})
        au = d.get("authors", [{}])[0].get("name", "") if d.get("authors") else ""
        yr = (d.get("pubdate", "") or "")[:4]
        src = d.get("source", "")
        ttl = (d.get("title", "") or "")[:110]
        print(f"  PMID={pid} | {au} ({yr}) {src} | {ttl}", flush=True)
    if ids:
        found[k] = ids[0]
    time.sleep(0.35)

# 2. Load existing verified JSON, remove wrong/correction entries, and add all exact verified PMIDs
refs = json.loads(REF_PATH.read_text(encoding="utf-8"))

exact_pmids = {
    "Zeng2025_BoneMarrowMap": "40294241",
    "Lasry2023_NatCancer": "36581735",
    "DiNardo2020_VIALEA": "32786187",
    "AML_StateSpace_2025": "41290664",
    "Vanttinen2026_VENHMA": "41531664",
    "Denzler2014_ceRNA": "24793693",
    "Bosson2014_ceRNA": "25449132",
    "Liu2016_ProteomeBuffer": "27104977",
}

for k in ["Dohner2022_ELN", "Wang2023_NPM1c", "Kuusanmaki2023_Blood", "Salmena2011_ceRNA"]:
    if k in found:
        exact_pmids[k] = found[k]

# Remove wrong T-PLL entry
refs.pop("Kuusanmaki2023_VENHMA", None)

batch_summ = esummary(list(exact_pmids.values()))
for key, pmid in exact_pmids.items():
    d = batch_summ.get(pmid, {})
    authors = [a["name"] for a in d.get("authors", [])[:6]]
    n_authors = len(d.get("authors", []))
    doi = ""
    for aid in d.get("articleids", []):
        if aid.get("idtype") == "doi":
            doi = aid.get("value", "")
            break
    entry = {
        "pmid": pmid,
        "doi": doi,
        "authors": authors,
        "first_author": authors[0] if authors else "",
        "n_authors": n_authors,
        "title": (d.get("title", "") or "").rstrip("."),
        "journal": d.get("source", ""),
        "year": (d.get("pubdate", "") or "")[:4],
        "volume": d.get("volume", ""),
        "issue": d.get("issue", ""),
        "pages": d.get("pages", ""),
    }
    refs[key] = entry
    print(f"[SAVED] {key:25s} | PMID={pmid} | {entry['first_author']} ({entry['year']}) {entry['journal']} | {entry['title'][:75]}", flush=True)

REF_PATH.write_text(json.dumps(refs, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\nTotal verified references in {REF_PATH}: {len(refs)}", flush=True)
