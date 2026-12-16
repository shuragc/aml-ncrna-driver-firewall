import gzip
import urllib.request
import json
from pathlib import Path
import pandas as pd

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. Check missing GPL570 probesets in GSE6891 (NEAT1, RUNX1, HOXA9, MYH11) ===")
p = BASE / "GPL570" / "非测序数据" / "GPL570_probe_symbols.tsv"
g570 = pd.read_csv(p, sep="\t", low_memory=False)
for g in ["MYH11", "RUNX1", "HOXA9", "NEAT1", "LINC00649", "MIR181A1HG", "KCNQ1OT1", "HOXA10-AS"]:
    m = g570[g570["gene_symbol"].astype(str).str.contains(rf"\b{g}\b", regex=True, na=False) |
             g570["original_gene_symbol"].astype(str).str.contains(rf"\b{g}\b", regex=True, na=False)]
    print(f"  {g}: {len(m)} probes -> {m[['probe_id','gene_symbol','original_gene_symbol']].head(4).to_dict('records')}")

# Also check NEAT1 / RUNX1 / HOXA9 by known Affymetrix GPL570 probe IDs!
known_probes = {
    "224565_at": "NEAT1", "224566_at": "NEAT1", "225239_at": "NEAT1", "227062_at": "NEAT1",
    "209905_at": "HOXA9", "214651_s_at": "HOXA9",
    "209360_s_at": "RUNX1", "210365_at": "RUNX1", "211182_x_at": "RUNX1",
    "201496_x_at": "MYH11", "201497_x_at": "MYH11", "207961_x_at": "MYH11",
    "231904_at": "LINC00649", "235850_at": "LINC00649",
}
print("  Known Affy probes in GPL570:")
print(g570[g570["probe_id"].isin(known_probes.keys())][["probe_id", "gene_symbol", "original_gene_symbol"]].to_string(index=False))

print("\n=== 2. Query NCBI GEO supplementary files for Causal Perturbation Benchmarks ===")
def check_geo_supp(gse_id: str):
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term={gse_id}[ACCN]+AND+gse[ETYP]&retmode=json"
    try:
        with urllib.request.urlopen(url, timeout=20) as r:
            res = json.loads(r.read().decode("utf-8"))
        ids = res["esearchresult"]["idlist"]
        if not ids:
            print(f"  {gse_id}: not found")
            return
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id={ids[0]}&retmode=json"
        with urllib.request.urlopen(u2, timeout=20) as r:
            s = json.loads(r.read().decode("utf-8"))["result"][ids[0]]
        print(f"  {gse_id}: {s.get('title','')[:95]} | n={s.get('n_samples')} | supp={s.get('suppfile','')[:120]} | ftp={s.get('ftplink','')}")
    except Exception as e:
        print(f"  {gse_id}: err={e}")

for gid in ["GSE153281", "GSE153279", "GSE153280", "GSE127508", "GSE197387", "GSE215994", "GSE114981", "GSE121122", "GSE116976"]:
    check_geo_supp(gid)
