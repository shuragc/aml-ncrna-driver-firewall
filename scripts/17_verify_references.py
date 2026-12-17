import urllib.request, urllib.parse, json, time, os

OUT = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA\results\tables\17_verified_references.json"

def fetch_json(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (mailto:research@example.org)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))

queries = [
    ("Dohner2022_ELN", "Dohner[au] AND 2022[dp] AND Diagnosis and management of AML in adults 2022 recommendations"),
    ("Papaemmanuil2016_NEJM", "Papaemmanuil[au] AND 2016[dp] AND Genomic Classification and Prognosis in Acute Myeloid Leukemia"),
    ("TCGA2013_LAML", "2013[dp] AND Genomic and epigenomic landscapes of adult de novo acute myeloid leukemia"),
    ("Tyner2018_BeatAML", "Tyner[au] AND 2018[dp] AND Functional genomic landscape of acute myeloid leukaemia"),
    ("Bottomly2022_BeatAML2", "Bottomly[au] AND 2022[dp] AND Integrative analysis of drug response and clinical outcome in acute myeloid leukemia"),
    ("Herold2018_AMLCG", "Herold[au] AND acute myeloid leukemia AND GSE146173 OR (Bamopoulos[au] AND 2020[dp] AND AMLCG)"),
    ("Umeda2024_StJude", "Umeda[au] AND 2024[dp] AND pediatric acute myeloid leukemia AND Nature Genetics"),
    ("Verhaak2009_GSE6891", "Verhaak[au] AND 2009[dp] AND Prediction of molecular subtypes in acute myeloid leukemia"),
    ("Li2013_GSE37642", "Li[au] AND Herold[au] AND 2013[dp] AND acute myeloid leukemia AND gene expression"),
    ("vanGalen2019_Cell", "van Galen[au] AND 2019[dp] AND Single-Cell RNA-Seq Reveals AML Hierarchies"),
    ("Zeng2022_NatMed", "Zeng[au] AND Dick[au] AND 2022[dp] AND A cellular hierarchy framework for understanding heterogeneity"),
    ("Zeng2025_BoneMarrowMap", "Zeng[au] AND Dick[au] AND 2025[dp] AND BoneMarrowMap OR (Zeng[au] AND 2025[dp] AND acute myeloid leukemia AND single-cell)"),
    ("Lasry2023_NatCancer", "Lasry[au] AND 2023[dp] AND An inflammatory state remodels the immune microenvironment and improves risk stratification"),
    ("BeneytoCalabuig2023_CSC", "Beneyto-Calabuig[au] AND 2023[dp] AND Clonally resolved single-cell multi-omics"),
    ("Mumme2023_NatComm", "Mumme[au] AND 2023[dp] AND Single-cell analysis reveals altered tumor microenvironments of relapse"),
    ("RodriguezMeira2023_NG", "Rodriguez-Meira[au] AND 2023[dp] AND Single-cell multi-omics identifies chronic inflammation as a driver of TP53-mutant"),
    ("Malani2022_FIMM", "Malani[au] AND 2022[dp] AND Implementing a Functional Precision Medicine Tumor Board for Acute Myeloid Leukemia"),
    ("Kuusanmaki2023_VENHMA", "Kuusanmaki[au] AND venetoclax AND acute myeloid leukemia"),
    ("DiNardo2020_VIALEA", "DiNardo[au] AND 2020[dp] AND Azacitidine and Venetoclax in Previously Untreated Acute Myeloid Leukemia"),
    ("Pei2020_MonocyticVEN", "Pei[au] AND Pollyea[au] AND 2020[dp] AND Monocytic Subclones Confer Resistance to Venetoclax"),
    ("Nusinow2020_CCLEProt", "Nusinow[au] AND Gygi[au] AND 2020[dp] AND Quantitative Proteomics of the Cancer Cell Line Encyclopedia"),
    ("Ghandi2019_CCLE", "Ghandi[au] AND 2019[dp] AND Next-generation characterization of the Cancer Cell Line Encyclopedia"),
    ("Jayavelu2022_CancerCell", "Jayavelu[au] AND Mann[au] AND 2022[dp] AND proteogenomic AND acute myeloid leukemia"),
    ("Uckelmann2023_NPM1c", "Uckelmann[au] AND 2023[dp] AND Mutant NPM1 Directly Regulates Oncogenic Transcription in Acute Myeloid Leukemia"),
    ("Wang2023_NPM1c", "Wang[au] AND 2023[dp] AND NPM1c AND Cancer Discovery AND 2023"),
    ("Stengel2021_MolCell", "Stengel[au] AND Hiebert[au] AND 2021[dp] AND Definition of a small core transcriptional circuit regulated by AML1-ETO"),
    ("Krivtsov2019_Menin", "Krivtsov[au] AND 2019[dp] AND A Menin-MLL Inhibitor Induces Specific Chromatin Changes and Eradicates Disease"),
    ("Luo2019_HOTTIP", "Luo[au] AND Huang[au] AND 2019[dp] AND HOTTIP lncRNA Promotes Hematopoietic Stem Cell Self-Renewal"),
    ("Guo2020_LINC00649", "Guo[au] AND 2020[dp] AND LINC00649 underexpression is an adverse prognostic marker in acute myeloid leukemia"),
    ("Garzon2014_PNAS", "Garzon[au] AND 2014[dp] AND Expression and prognostic impact of lncRNAs in acute myeloid leukemia"),
    ("Schwarzer2017_NatComm", "Schwarzer[au] AND Klusmann[au] AND 2017[dp] AND The non-coding RNA landscape of human hematopoiesis and leukemia"),
    ("Schubert2018_PROGENy", "Schubert[au] AND Saez-Rodriguez[au] AND 2018[dp] AND Perturbation-response genes reveal signaling footprints"),
    ("Liberzon2015_Hallmark", "Liberzon[au] AND 2015[dp] AND The Molecular Signatures Database Hallmark Gene Set Collection"),
    ("Mattick2023_NRMCB", "Mattick[au] AND 2023[dp] AND Long non-coding RNAs definitions functions challenges and recommendations"),
    ("Clemson2009_NEAT1", "Clemson[au] AND 2009[dp] AND An architectural role for a nuclear noncoding RNA NEAT1"),
    ("Adriaens2016_NEAT1p53", "Adriaens[au] AND Marine[au] AND 2016[dp] AND p53 induces formation of NEAT1 lncRNA-containing paraspeckles"),
    ("Meyuhas2015_5TOP", "Meyuhas[au] AND Kahan[au] AND 2015[dp] AND The race to decipher the top secrets of TOP mRNAs"),
    ("Brunetti2018_NPM1c", "Brunetti[au] AND Goodell[au] AND 2018[dp] AND Mutant NPM1 Maintains the Leukemic State through HOX Expression"),
    ("Paschka2006_CBF_KIT", "Paschka[au] AND 2006[dp] AND Adverse prognostic significance of KIT mutations in adult acute myeloid leukemia with inv(16)"),
]

verified = {}
for key, q in queries:
    try:
        es = fetch_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=1&retmode=json&term=" + urllib.parse.quote(q))
        ids = es["esearchresult"]["idlist"]
        if not ids:
            print(f"[MISS] {key}")
            continue
        pmid = ids[0]
        sm = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={pmid}")["result"][pmid]
        authors = [a["name"] for a in sm.get("authors", [])]
        doi = next((x["value"] for x in sm.get("articleids", []) if x["idtype"] == "doi"), "")
        verified[key] = {
            "pmid": pmid,
            "doi": doi,
            "authors": authors[:6],
            "first_author": authors[0] if authors else "",
            "n_authors": len(authors),
            "title": sm.get("title", "").rstrip("."),
            "journal": sm.get("source", ""),
            "year": sm.get("pubdate", "")[:4],
            "volume": sm.get("volume", ""),
            "issue": sm.get("issue", ""),
            "pages": sm.get("pages", ""),
        }
        print(f"[OK] {key:24s} | PMID={pmid:8s} | {verified[key]['first_author']} ({verified[key]['year']}) {verified[key]['journal']} | {verified[key]['title'][:65]}")
        time.sleep(0.35)
    except Exception as e:
        print(f"[ERR] {key}: {e}")

# Also query CrossRef for AML_StateSpace_2025 DOI (10.1038/s41467-025-66546-6 or search 41467_2025_66546!)
for doi_try in ["10.1038/s41467-025-66546-6", "10.1038/s41467-025-66546-5", "10.1038/s41467-025-66546-7", "10.1038/s41467-025-66546-4", "10.1038/s41467-025-66546-8"]:
    try:
        cr = fetch_json(f"https://api.crossref.org/works/{doi_try}")["message"]
        auths = [f"{a.get('family','')} {a.get('given','')[:1]}" for a in cr.get("author", [])]
        verified["AML_StateSpace_2025"] = {
            "pmid": "", "doi": doi_try, "authors": auths[:6], "first_author": auths[0] if auths else "",
            "n_authors": len(auths), "title": cr["title"][0], "journal": cr["container-title"][0],
            "year": str(cr.get("published", {}).get("date-parts", [[2025]])[0][0]),
            "volume": cr.get("volume", ""), "issue": "", "pages": cr.get("page", "") or cr.get("article-number", "")
        }
        print(f"[OK] AML_StateSpace_2025      | DOI={doi_try} | {auths[0]} (2025) {cr['title'][0][:65]}")
        break
    except Exception:
        pass

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(verified, f, indent=2, ensure_ascii=False)
print(f"\nVerified {len(verified)}/{len(queries)+1} references -> {OUT}")
