import os
import re
import tarfile
import urllib.request

WAREHOUSE = r"D:\onedrive\03-仓储\09_大件"

def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")

def download_file(url, dest_path):
    os.makedirs(os.path.dirname(dest_path), exist_ok=True)
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        print(f"  [SKIP exists] {dest_path} ({os.path.getsize(dest_path)/1e6:.2f} MB)")
        return dest_path
    print(f"  [GET] {url} -> {dest_path}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest_path, "wb") as f:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            f.write(chunk)
    print(f"  [DONE] {os.path.getsize(dest_path)/1e6:.2f} MB")
    return dest_path

# First check GSE153264 exact filenames
gse153264_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153264/suppl/"
html = fetch_text(gse153264_url)
gse153264_files = []
for line in html.splitlines():
    m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s+([0-9-]+\s+[0-9:]+)\s+(\S+)', line)
    if m and m.group(1) != "../":
        print(f"GSE153264 suppl: {m.group(1):65s} {m.group(4):>8s}")
        gse153264_files.append(m.group(1))

# Download manifest (all lightweight processed RNA-seq count/DEG files -> D:\onedrive\03-仓储\09_大件\<GSE>\测序数据\)
downloads = [
    # 1. Reverse: RUNX1-RUNX1T1 acute dTAG degradation (Stengel Mol Cell 2021)
    ("GSE153264", gse153264_url, [f for f in gse153264_files if not f.endswith(".bw")]),
    # 2. Reverse: NPM1c acute dTAG + Selinexor RNA-seq (Wang Cancer Discov 2023)
    ("GSE197377", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197377/suppl/", ["GSE197377_RAW.tar"]),
    # 3. Reverse: NPM1c acute dTAG 6h/24h + Selinexor 6h (Uckelmann Cancer Discov 2023)
    ("GSE196477", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196477/suppl/", [
        "GSE196477_OCIAML3_RNAseq_dTAG_24h_differentially_expressed_genes.xlsx",
        "GSE196477_RNAseq-diffexp_OCIAML3-NPM1c-FKBP12_dTag13_OCIAML3_Selinexor_6h_Supp_S5.xlsx",
    ]),
    # 4. Reverse: KMT2A-r Menin inhibitor VTP50469 & DOT1L inhibitor EPZ5676 (Krivtsov Cancer Cell 2019)
    ("GSE127506", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE127nnn/GSE127506/suppl/", [
        "GSE127506_MOLM13_RS411_EPZ5676_VTP50469_d2_d7_180927_htseq_counts_rmdup.txt.gz",
    ]),
    # 5. Forward: HOTTIP CRISPR KO & VP160 activation in MOLM13 AML (Luo Cancer Cell 2019)
    ("GSE114981", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114981/suppl/", ["GSE114981_RAW.tar"]),
    # 6. Forward: NEAT1 gapmer ASO knockdown RNA-seq
    ("GSE309556", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309556/suppl/", ["GSE309556_RAW.tar"]),
    # 7. Forward: GAS5 siRNA knockdown RNA-seq
    ("GSE129624", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129624/suppl/", [
        "GSE129624_nc-vs-GAS5.mRNA.annot-PROCESSING_DATA.txt.gz",
    ]),
    # 8. Forward: HOXA10-AS / HOXA-center cis-acting lncRNA perturbation
    ("GSE168444", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168444/suppl/", ["GSE168444_RAW.tar"]),
]

for gse, base_url, files in downloads:
    print(f"\n=== Processing {gse} ===")
    out_dir = os.path.join(WAREHOUSE, gse, "测序数据")
    os.makedirs(out_dir, exist_ok=True)
    # Also fetch soft/series_matrix or minimal GEO summary into 非测序数据 for provenance
    meta_dir = os.path.join(WAREHOUSE, gse, "非测序数据")
    os.makedirs(meta_dir, exist_ok=True)
    prefix = gse[:-3] + "nnn"
    mat_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/{gse}_series_matrix.txt.gz"
    try:
        download_file(mat_url, os.path.join(meta_dir, f"{gse}_series_matrix.txt.gz"))
    except Exception as e:
        print(f"  [note] series_matrix skipped: {e}")

    for fn in files:
        dest = os.path.join(out_dir, fn)
        download_file(base_url + fn, dest)
        if fn.endswith(".tar"):
            ext_dir = os.path.join(out_dir, "extracted")
            os.makedirs(ext_dir, exist_ok=True)
            with tarfile.open(dest, "r") as tf:
                members = tf.getmembers()
                # Extract only lightweight RNA-seq / diff / txt / results / fpkm / count files (skip huge bed/bw)
                keep = [m for m in members if not m.name.endswith((".bw", ".bigwig", ".bed.gz", ".bedgraph.gz")) or "RNA" in m.name or "FPKM" in m.name or "diff" in m.name.lower()]
                if not keep:
                    keep = members
                for m in keep:
                    target = os.path.join(ext_dir, os.path.basename(m.name))
                    if not os.path.exists(target):
                        with tf.extractfile(m) as src, open(target, "wb") as dst:
                            dst.write(src.read())
                print(f"  [EXTRACTED] {len(keep)}/{len(members)} files -> {ext_dir}")
                for m in keep[:12]:
                    print(f"    - {os.path.basename(m.name)} ({m.size/1e3:.1f} KB)")

print("\nALL DOWNLOADS COMPLETED TO D:\\onedrive\\03-仓储\\09_大件!")
