import urllib.request, json, re

def fetch(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

# 1. Exact PMC ID for Jayavelu 2022 Cancer Cell (PMID 35245448) and BeatAML Proteomics (Pino/Gosline/Kramer)
for label, q in [
    ("Jayavelu_2022", "35245448[pmid]"),
    ("Gosline_BeatAML_Prot", "Gosline[au] AND BeatAML AND proteomics"),
    ("Kramer_BeatAML_Prot", "Kramer[au] AND proteogenomic AND acute myeloid leukemia"),
    ("Pino_BeatAML_Prot", "Pino[au] AND acute myeloid leukemia AND proteomics"),
    ("Bagger_OR_vanAlphen_Prot", "proteogenomic AND acute myeloid leukemia AND 2022[dp]"),
]:
    print(f"\n=== {label} ===")
    try:
        es = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=5&retmode=json&term=" + urllib.parse.quote(q)))
        pmids = es["esearchresult"]["idlist"]
        if not pmids:
            print("  no hits")
            continue
        sm = json.loads(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pmids)))["result"]
        for p in pmids:
            rec = sm[p]
            pmcid = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "pmc"), "NONE")
            doi = next((x["value"] for x in rec.get("articleids", []) if x["idtype"] == "doi"), "NONE")
            print(f"  PMID={p} | PMC={pmcid} | DOI={doi} | {rec.get('title','')[:85]} ({rec.get('source','')} {rec.get('pubdate','')})")
            if pmcid != "NONE":
                try:
                    html = fetch(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/")
                    links = sorted(set(re.findall(r'href="([^"]*(?:mmc|Data_S|suppl|table|xlsx|csv|zip)[^"]*)"', html, flags=re.I)))
                    for l in links[:10]:
                        print(f"     SUPPL: {l}")
                except Exception as e2:
                    print(f"     PMC fetch err: {e2}")
    except Exception as e:
        print("  ERR:", e)

# 2. Check cBioPortal API for BeatAML2 (aml_ohsu_2022) & TCGA-LAML (laml_tcga_pub / laml_tcga) protein expression profiles!
print("\n=== cBioPortal AML Proteomics / RPPA Profiles ===")
for study in ["aml_ohsu_2022", "aml_ohsu_2018", "laml_tcga", "laml_tcga_pan_can_atlas_2018", "laml_tcga_pub"]:
    try:
        profs = json.loads(fetch(f"https://www.cbioportal.org/api/studies/{study}/molecular-profiles"))
        prot_profs = [p["molecularProfileId"] + " (" + p["molecularAlterationType"] + ")" for p in profs if "PROT" in p["molecularAlterationType"] or "RPPA" in p["molecularProfileId"].upper() or "PROT" in p["molecularProfileId"].upper()]
        print(f"  {study:30s}: {prot_profs}")
    except Exception as e:
        print(f"  {study:30s}: ERR {e}")

# 3. Check PRIDE API for Jayavelu PXD023201 & PXD023090 processed proteinGroups / supplementary tables
for pxd in ["PXD023201", "PXD023090"]:
    print(f"\n=== PRIDE {pxd} processed files ===")
    try:
        fl = json.loads(fetch(f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{pxd}/files?pageSize=100"))
        for f in fl:
            fn = f.get("fileName", "")
            sz = f.get("fileSizeBytes", 0) / 1e6
            if any(k in fn.lower() for k in ["proteingroup", "matrix", "table", "txt", "tsv", "csv", "xlsx", "result", "quant"]):
                loc = next((x.get("value","") for x in f.get("publicFileLocations", []) if "http" in x.get("value","").lower() or "ftp" in x.get("value","").lower()), "")
                print(f"  {fn:55s} ({sz:7.2f} MB) | {loc}")
    except Exception as e:
        print("  ERR:", e)
