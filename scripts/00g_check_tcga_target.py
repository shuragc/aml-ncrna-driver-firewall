import json
import pandas as pd
from pathlib import Path

BASE = Path(r"D:\onedrive\03-仓储\09_大件")

print("=== 1. Check TCGA STAR UUID -> Barcode mapping locally ===")
star_dir = BASE / "TCGA_LAML" / "测序数据" / "TCGA" / "GDCdata" / "TCGA-LAML" / "Transcriptome_Profiling" / "Gene_Expression_Quantification"
star_uuids = {p.parent.name for p in star_dir.rglob("*.tsv")}
print(f"Local STAR UUID count: {len(star_uuids)}")

# Check all json/tsv files in TCGA_LAML and TCGA-LAML for these UUIDs
sample_uuid = next(iter(star_uuids))
print("Sample STAR UUID:", sample_uuid)
for root in [BASE / "TCGA_LAML", BASE / "TCGA-LAML"]:
    for f in root.rglob("*"):
        if f.is_file() and f.suffix.lower() in [".tsv", ".txt", ".csv", ".json"] and f.stat().st_size < 20_000_000:
            try:
                txt = f.read_text(encoding="utf-8", errors="ignore")
                if sample_uuid in txt:
                    print("  MATCH FOUND IN:", f)
            except Exception:
                pass

# Also check TCGA_LAML/测序数据/TCGA/TCGA_clin.tsv or TCGA-LAML/测序数据/TCGA_RSEM_expression.txt
rsem = pd.read_csv(BASE / "TCGA-LAML" / "测序数据" / "TCGA_RSEM_expression.txt", sep="\t", nrows=5)
print("TCGA_RSEM_expression cols[:8]:", list(rsem.columns[:8]), "total cols:", rsem.shape[1])

print("\n=== 2. Check TARGET-AML RNA-seq overlap & lncRNA coverage ===")
t_exp = pd.read_csv(BASE / "TARGET-AML" / "测序数据" / "aml_target_2018_pub_data_mrna_seq_rpkm.txt", sep="\t", nrows=5)
t_genes = pd.read_csv(BASE / "TARGET-AML" / "测序数据" / "aml_target_2018_pub_data_mrna_seq_rpkm.txt", sep="\t", usecols=["Hugo_Symbol"])
t_samples = list(t_exp.columns[2:])
print(f"TARGET-AML RNA samples={len(t_samples)}, genes={len(t_genes)}, sample IDs[:5]={t_samples[:5]}")
print("TARGET key genes:", {g: (t_genes["Hugo_Symbol"] == g).sum() for g in ["NPM1", "TP53", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "LINC00649", "HOTAIRM1", "HOTTIP", "MEG3", "NEAT1", "MALAT1", "PVT1"]})

t_pat = pd.read_csv(BASE / "TARGET-AML" / "非测序数据" / "cbioportal_aml_target_2018_pub_clinical_patient.tsv", sep="\t", comment="#")
t_smp = pd.read_csv(BASE / "TARGET-AML" / "非测序数据" / "cbioportal_aml_target_2018_pub_clinical_sample.tsv", sep="\t", comment="#")
t_m = t_smp[t_smp["sampleId"].isin(t_samples)].merge(t_pat, on="patientId", how="left")
print("TARGET RNA matched clinical rows:", len(t_m))
print("  TARGET RNA PRIMARY_CYTOGENETIC_CODE:", t_m["PRIMARY_CYTOGENETIC_CODE"].value_counts(dropna=False).to_dict())
print("  TARGET RNA NPM_MUTATION:", t_m["NPM_MUTATION"].value_counts(dropna=False).to_dict())
print("  TARGET RNA OS_STATUS:", t_m["OS_STATUS"].value_counts(dropna=False).to_dict())

print("\n=== 3. Check BeatAML2 HGNC / biotypes & PROGENy / Hallmark ===")
hgnc = pd.read_csv(BASE / "HGNC" / "非测序数据" / "20261120" / "hgnc_complete_set.tsv", sep="\t", low_memory=False)
print("HGNC locus_group counts:", hgnc["locus_group"].value_counts().to_dict())
prog = pd.read_csv(BASE / "PROGENy" / "非测序数据" / "PROGENy_top500_weights.csv")
print("PROGENy cols:", list(prog.columns), "pathways:", prog["pathway"].unique().tolist() if "pathway" in prog.columns else prog.iloc[:, 1].unique()[:15])
