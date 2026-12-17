"""End-to-end verification of the reusable ncrna_firewall package and CLI."""

import subprocess
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ncrna_firewall import audit_proteome_decoupling, compute_pgpi, run_firewall_bulk_audit

PROC = ROOT / "data" / "processed"
TAB = ROOT / "results" / "tables"

bm_expr = pd.read_parquet(PROC / "beataml2_expr_log2cpm.parquet")
bm_meta = pd.read_parquet(PROC / "beataml2_meta.parquet").set_index("dbgap_rnaseq_sample", drop=False)
bm_sig = pd.read_parquet(PROC / "beataml2_signaling.parquet")
gcat = pd.read_parquet(PROC / "gene_biotype_catalog.parquet")

coding = gcat.loc[gcat["broad_class"] == "protein_coding", "gene_symbol"].dropna().unique().tolist()
biotype_map = dict(zip(gcat["gene_symbol"].astype(str), gcat["broad_class"].astype(str)))

sentinels = [
    "CKMT2-AS1", "NNT-AS1", "HCG18", "MCM3AP-AS1", "NEAT1", "MALAT1",
    "HOXA10-AS", "HOTTIP", "LINC00649", "MEIS1-AS3", "GAS5", "DANCR", "NPM1P27",
]

# 1. PGPI exact reproduction test against Table 11a
pg = compute_pgpi(bm_expr, coding_genes=coding, ncrna_genes=sentinels)
ref11a = pd.read_csv(TAB / "11a_ncrna_pangene_promiscuity_audit.csv").set_index("ncRNA")
for g in ["CKMT2-AS1", "NEAT1", "HOXA10-AS", "HOTTIP", "LINC00649", "MEIS1-AS3"]:
    got = float(pg.loc[pg["gene"] == g, "pgpi_pct"].iloc[0])
    exp = float(ref11a.loc[g, "pct_coding_r_ge_04"])
    assert abs(got - exp) < 0.001, f"PGPI mismatch for {g}: got={got}, exp={exp}"
print("[PASS] 1. PGPI reproduces Table 11a exactly across all benchmark ncRNAs.")

# 2. Bulk F1-F4 + pan-cohort PGPI reference test on BeatAML 2.0 NPM1-mut
npm1_ids = bm_meta.index[(bm_meta["NPM1_mut"] == True) & bm_meta.index.isin(bm_expr.columns)]
aud = run_firewall_bulk_audit(
    expr_df=bm_expr[npm1_ids],
    target_gene="NPM1",
    ncrna_genes=sentinels,
    coding_genes=coding,
    pgpi_reference_expr_df=bm_expr,
    biotype_map=biotype_map,
    covariates_f3=bm_sig.loc[npm1_ids, ["SIG_LSC_Primitive", "SIG_Myeloid_Mature"]],
    covariates_f4=bm_sig.loc[npm1_ids, ["HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "SIG_Ribosome_Nucleolar"]],
)
assert bool(aud.loc[aud["gene"] == "NPM1P27", "is_f1_pseudogene"].iloc[0]) is True
assert bool(aud.loc[aud["gene"] == "NPM1P27", "pass_f2"].iloc[0]) is False
assert bool(aud.loc[aud["gene"] == "DANCR", "pass_f4"].iloc[0]) is False
assert bool(aud.loc[aud["gene"] == "CKMT2-AS1", "pass_f4_and_pgpi"].iloc[0]) is False
assert float(aud.loc[aud["gene"] == "NEAT1", "pgpi_pct"].iloc[0]) < 2.0
print("[PASS] 2. Bulk Layers F1-F4 + pan-cohort PGPI filtering verified on BeatAML 2.0 NPM1-mut.")

# 3. Synthetic Layer F7 proteome decoupling test
import numpy as np
rng = np.random.default_rng(42)
n_samp = 80
samples = [f"S{i}" for i in range(n_samp)]
latent = rng.normal(size=n_samp)
rna = pd.DataFrame(
    {
        "DRV": latent + rng.normal(scale=0.3, size=n_samp),
        "NC_REAL": latent + rng.normal(scale=0.3, size=n_samp),
        "NC_BUF": latent + rng.normal(scale=0.3, size=n_samp),
    },
    index=samples,
).T
prot = pd.DataFrame({"DRV": rng.normal(size=n_samp)}, index=samples).T
f7 = audit_proteome_decoupling(rna, prot, target_gene="DRV", ncrna_genes=["NC_REAL", "NC_BUF"])
assert (f7["attenuation_delta"] > 0.5).all() and (~f7["pass_f7_protein"]).all()
print("[PASS] 3. Layer F7 proteome decoupling engine verified.")

# 4. CLI help check
cp = subprocess.run([sys.executable, "-m", "ncrna_firewall", "--help"], capture_output=True, text=True, check=True)
assert "pgpi" in cp.stdout and "audit" in cp.stdout and "proteome" in cp.stdout
print("[PASS] 4. CLI `python -m ncrna_firewall` verified.")
