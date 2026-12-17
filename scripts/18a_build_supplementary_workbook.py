import shutil
from pathlib import Path
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = Path(r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA")
TAB_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"
PKG_DIR = ROOT / "submission_package"
PKG_FIG_DIR = PKG_DIR / "Figures"
PKG_FIG_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------
# 1. Copy all 6 verified main figures (300 DPI PNG + vector PDF)
# ------------------------------------------------------------------
fig_map = [
    ("Fig1_Fused_SixLayer_Firewall_PGPI_and_F6Null", "Fig1_SevenLayer_Firewall_PGPI_F6Null"),
    ("Fig2_Fused_Bulk_vs_SC_F4Collapse_and_CellSource", "Fig2_Bulk_vs_SC_F4Collapse_CellSource"),
    ("Fig3_Fused_Bidirectional_Causal_Perturbation_Benchmark", "Fig3_Bidirectional_Causal_Perturbation_Benchmark"),
    ("Fig4_Fused_NPM1_NEAT1_Axis_and_VENHMA_Reversal", "Fig4_NPM1_NEAT1_Axis_and_VENHMA_Reversal"),
    ("Fig5_Fused_CBF_AML_HOXA10AS_DrugRes_and_t821_SC", "Fig5_CBF_AML_HOXA10AS_DrugRes_and_t821_SC"),
    ("Fig6_Fused_MultiOmics_CITEseq_Genotyping_and_Proteome_F7", "Fig6_MultiOmics_CITEseq_Genotyping_Proteome_F7"),
]
for src_stem, dst_stem in fig_map:
    for ext in [".png", ".pdf"]:
        src = FIG_DIR / f"{src_stem}{ext}"
        dst = PKG_FIG_DIR / f"{dst_stem}{ext}"
        assert src.exists(), f"Missing figure: {src}"
        shutil.copy2(src, dst)
print(f"Copied 6 main figures (PNG + PDF) to {PKG_FIG_DIR}")

# ------------------------------------------------------------------
# 2. Prepare all 10 Supplementary Tables (strictly clean, zero white text)
# ------------------------------------------------------------------
# Table S1: Comprehensive cohort & data modality summary
df_s1 = pd.DataFrame([
    ["Bulk RNA-seq (Discovery/Validation)", "BeatAML 2.0", "Full-transcriptome RNA-seq", "602 patients (465 with inhibitor AUC)", "Adult + pediatric AML", "Vizome / biodev/beataml2.0_data", "F1-F4 confounding audit, PGPI benchmark, survival, ex vivo drug response"],
    ["Bulk RNA-seq (Discovery/Validation)", "GSE146173 (AMLCG)", "Full-transcriptome RNA-seq", "246 patients", "Adult AML", "NCBI GEO GSE146173", "F2-F4 bulk meta-analysis, survival validation"],
    ["Bulk RNA-seq (Discovery/Validation)", "TCGA-LAML", "Full-transcriptome RNA-seq", "151 patients", "Adult de novo AML", "NCI GDC TCGA-LAML", "F2-F4 bulk meta-analysis, survival validation, NPM1 Class I/II"],
    ["Bulk RNA-seq (Discovery/Validation)", "St. Jude Pediatric AML 2024", "Full-transcriptome RNA-seq", "887 patients", "Pediatric AML", "St. Jude Cloud / Umeda et al. 2024", "F2-F4 bulk meta-analysis across 12 driver targets"],
    ["Adult Microarray (Survival Validation)", "GSE6891 (HOVON)", "Affymetrix U133 Plus 2.0", "521 patients (33 inv(16), 37 t(8;21), 139 NPM1m)", "Adult AML", "NCBI GEO GSE6891", "Independent adult CBF-AML & NPM1 survival replication; HOXA10-AS multivariate Cox"],
    ["Adult Microarray (Survival Validation)", "GSE37642 (AMLCG GPL96)", "Affymetrix U133A/B", "422 patients", "Adult AML", "NCBI GEO GSE37642", "Independent adult CBF-AML survival meta-analysis"],
    ["Adult Microarray (Survival Validation)", "GSE37642 (AMLCG GPL570)", "Affymetrix U133 Plus 2.0", "140 patients", "Adult AML", "NCBI GEO GSE37642", "Independent adult CBF-AML survival meta-analysis"],
    ["Single-Cell Atlas (Discovery)", "Zeng et al. 2025 AML Atlas (9 core cohorts)", "scRNA-seq + BoneMarrowMap", "306,230 malignant blasts + paired normal immune cells", "Adult + pediatric AML across 8 driver genotypes", "BoneMarrowMap / Zeng et al. 2025", "F5 within-patient within-state metacell audit & malignant vs immune cell-source deconvolution"],
    ["Single-Cell CITE-seq + Genotyping (Replication)", "AML StateSpace 2025 (Lilljebjörn et al.)", "CITE-seq (RNA + 14 ADT surface proteins) + sc-NPM1 genotyping", "12 independent NPM1-mutated patients (44,891 malignant cells; 54 state units)", "Adult NPM1-mutated AML (zero overlap with Zeng 2025)", "Nature Communications 2025 (10.1038/s41467-025-66546-6)", "Independent within-state replication, direct NPM1_Mut vs NPM1_WT genotyping, surface ADT polarity"],
    ["Ex Vivo Functional Drug Screen", "FIMM_AML (Malani et al. 2022)", "Bulk RNA-seq + 515-drug sDSS screen", "132 AML patients (98 with Venetoclax sDSS)", "Adult AML", "FIMM AML / Malani et al. 2022", "Independent validation of monocytic state confounding in ex vivo Venetoclax/Navitoclax sensitivity"],
    ["Real-World Clinical Therapy Cohort", "Finland VEN+HMA Cohort", "Pre-treatment bulk RNA-seq (raw Salmon quant.genes.sf) + clinical CR/OS", "74 AML patients (53 responders, 15 refractory, 6 ex vivo resistant; 50 deaths)", "Adult AML treated with Venetoclax + HMA", "Finnish VEN+HMA cohort (Vänttinen et al. 2026)", "NEAT1 therapy-context reversal & 16-model technical/genomic/transcriptomic multivariate Cox audit"],
    ["Quantitative Proteomics (Layer F7)", "CCLE Gygi 2020 TMT Mass-Spec + CCLE 2019 RNA-seq", "Paired quantitative TMT proteomics + full-ncRNA RNA-seq TPM", "371 pan-cancer lines (40 hematopoietic, 14 myeloid/AML)", "Human cancer & myeloid cell lines", "Nusinow et al. Cell 2020 & Ghandi et al. Nature 2019", "Layer F7 mRNA-to-protein coupling & ncRNA-to-protein decoupling benchmark"],
    ["Bidirectional Perturbation (Reverse)", "GSE153264 (Stengel et al. 2021)", "RUNX1-RUNX1T1 dTAG acute degradation RNA-seq", "Kasumi-1 (2h, 4h, 8h, 24h) + CD34+ AE (4h)", "t(8;21) AML cell model", "NCBI GEO GSE153264", "Reverse causality test (fusion protein -> PROSER2-AS1 vs SC Tier-A ncRNAs)"],
    ["Bidirectional Perturbation (Reverse)", "GSE196477 (Uckelmann et al. 2023)", "NPM1c dTAG acute degradation (3h, 24h) & Selinexor (6h) RNA-seq", "OCI-AML3 (NPM1-mutated)", "NPM1-mutated AML cell model", "NCBI GEO GSE196477", "Reverse causality test (NPM1c -> cis HOXA10-AS/HOTTIP at 3h; differentiation + NEAT1 + BCL2 at 24h)"],
    ["Bidirectional Perturbation (Reverse)", "GSE127506 (Krivtsov et al. 2019)", "Menin inhibitor VTP50469 (d2, d7) & DOT1L inhibitor EPZ5676 RNA-seq", "MOLM13 (KMT2A-AF9)", "KMT2A-rearranged AML cell model", "NCBI GEO GSE127506", "Reverse causality test (KMT2A-Menin complex -> MEIS1/HOXA vs HOTAIRM1)"],
    ["Bidirectional Perturbation (Forward cis)", "GSE114981 (Luo et al. 2019)", "HOTTIP CRISPR KO & HOTTIP-VP160 activation RNA-seq", "MOLM13 AML", "AML cis-regulatory benchmark", "NCBI GEO GSE114981", "Forward cis positive control (HOTTIP <-> HOXA11/HOXA13 vs null trans CBFB/MEIS1)"],
    ["Bidirectional Perturbation (Forward trans)", "GSE309556", "NEAT1 Gapmer ASO knockdown RNA-seq (70% KD)", "n = 3 ASO vs 3 Ctrl", "Human cell line", "NCBI GEO GSE309556", "Forward trans null benchmark (NEAT1 KD -> zero shift in NPM1/TP53/MYC/BCL2/MCL1/RUNX1/CBFB)"],
    ["Bidirectional Perturbation (Forward trans)", "GSE129624", "GAS5 siRNA knockdown RNA-seq", "siGAS5 vs siNC", "Human cell line", "NCBI GEO GSE129624", "Forward trans null benchmark (GAS5 KD -> zero shift in NPM1/MYC/TP53/CBFB)"],
    ["Bidirectional Perturbation (Forward cis/trans)", "GSE168444", "HOXA-AS3 siRNA knockdown RNA-seq (siA & siB)", "siA/siB vs NT", "Human cell line", "NCBI GEO GSE168444", "Supplementary HOXA-locus knockdown benchmark"],
], columns=["Data_Modality", "Dataset_Name", "Platform_Assay", "Sample_Size", "Disease_Scope", "Public_Accession_Source", "Primary_Role_in_Study"])

# Table S2: 12-Driver Seven-Layer Attrition Master
df_s2 = pd.read_csv(TAB_DIR / "13a_all12_drivers_6layer_attrition_master.csv")

# Table S3: Pan-Gene Promiscuity Index (PGPI) Benchmark
df_s3 = pd.read_csv(TAB_DIR / "11a_ncrna_pangene_promiscuity_audit.csv")

# Table S4: Curated Candidate Audit Master (all Tier_A1/A2/A3 + top 15 per driver by |meta_rho_raw| or |meta_rho_adj4|)
df_cand = pd.read_csv(TAB_DIR / "13b_all12_drivers_candidate_master.csv")
keep_frames = []
for (sub, drv), grp in df_cand.groupby(["subtype", "driver_gene"], sort=False):
    tier_a = grp[grp["audit_tier"].astype(str).str.startswith("Tier_A")]
    top_raw = grp.reindex(grp["meta_rho_raw"].abs().sort_values(ascending=False).index).head(15)
    top_adj4 = grp.reindex(grp["meta_rho_adj4_master"].abs().sort_values(ascending=False).index).head(10)
    merged = pd.concat([tier_a, top_raw, top_adj4]).drop_duplicates(subset=["subtype", "driver_gene", "gene"])
    keep_frames.append(merged)
df_s4 = pd.concat(keep_frames, ignore_index=True)
cols_s4 = [
    "subtype", "driver_gene", "gene", "chr", "location", "is_same_chr", "is_same_band",
    "n_cohorts", "total_n", "meta_rho_raw", "fdr_raw", "meta_rho_adj3", "fdr_adj3",
    "meta_rho_adj4_master", "fdr_adj4", "n_patients", "total_cells", "median_rho_metacell",
    "wilcox_p_metacell", "log2fc_malig_vs_norm", "pgpi_pct_r04", "audit_tier"
]
df_s4 = df_s4[[c for c in cols_s4 if c in df_s4.columns]].sort_values(
    ["subtype", "driver_gene", "audit_tier", "fdr_adj4"], ascending=[True, True, True, True]
)

# Table S5: Bidirectional Causal Perturbation Benchmark (28 core benchmark genes across all 7 studies)
df_pert = pd.read_csv(TAB_DIR / "14_causal_perturbation_benchmark.csv")
bench_genes = [
    "PROSER2-AS1", "MYC", "FTX", "ENTPD1-AS1", "KCNQ1OT1", "MIR181A1HG", "LINC00649",
    "HOXA10-AS", "HOTTIP", "HOXA-AS3", "HOTAIRM1", "HOXA9", "HOXA10", "HOXA11", "HOXA13",
    "MEIS1", "NEAT1", "MALAT1", "GAS5", "ZFAS1", "SNHG6", "SNHG8", "DANCR",
    "NPM1", "TP53", "RUNX1", "RUNX1T1", "CBFB", "MYH11", "BCL2", "MCL1", "LYZ", "MPO", "CD14", "CDKN1A"
]
df_s5 = df_pert[df_pert["gene"].isin(bench_genes)].copy()

# Table S6: Finland VEN+HMA Univariate + 16-Model Multivariate OS & Response Audit
df_ven_mv = pd.read_csv(TAB_DIR / "12d_finland_venhma_multivariate_audit.csv")
df_ven_mv.insert(0, "analysis_block", "Multivariate_and_Stratified_Audit")
df_ven_uni = pd.read_csv(TAB_DIR / "12c_finland_venhma_os_cox.csv")
df_ven_uni_fmt = pd.DataFrame({
    "analysis_block": "Univariate_Biomarker_OS_Cox",
    "model": "Univariate_" + df_ven_uni["feature"].astype(str),
    "endpoint": "OS_Cox",
    "n": df_ven_uni["n"],
    "events": df_ven_uni["events"],
    "term": df_ven_uni["feature"],
    "hr_or_or": df_ven_uni["hr"],
    "lci": (df_ven_uni["beta"] - 1.96 * df_ven_uni["se"]).apply(lambda x: round(float(pd.np.exp(x)), 4) if hasattr(pd, "np") else None),
    "uci": None,
    "p": df_ven_uni["p_cox"],
    "logrank_p": df_ven_uni["p_lr"],
})
import math
df_ven_uni_fmt["lci"] = [round(math.exp(b - 1.96 * s), 4) for b, s in zip(df_ven_uni["beta"], df_ven_uni["se"])]
df_ven_uni_fmt["uci"] = [round(math.exp(b + 1.96 * s), 4) for b, s in zip(df_ven_uni["beta"], df_ven_uni["se"])]
df_ven_mv["logrank_p"] = None
df_s6 = pd.concat([df_ven_mv, df_ven_uni_fmt], ignore_index=True)

# Table S7: Adult 6-Cohort Meta-OS Summary + CBFB-MYH11 HOXA10-AS Multivariate Cox
df_meta_os = pd.read_csv(TAB_DIR / "12b_adult_6cohort_meta_os_summary.csv")
df_meta_os.insert(0, "analysis_block", "Adult_6Cohort_Meta_OS")
df_cbf_mv = pd.read_csv(TAB_DIR / "12e_cbfb_myh11_hoxa10as_multivariate.csv")
df_cbf_mv_fmt = pd.DataFrame({
    "analysis_block": "CBFB_MYH11_HOXA10AS_Multivariate_Cox",
    "subtype": "CBFB_MYH11",
    "feature": "HOXA10-AS (" + df_cbf_mv["cohort"].astype(str) + ": " + df_cbf_mv["model"].astype(str) + ")",
    "n_cohorts": 1,
    "total_n": df_cbf_mv["n"],
    "total_events": df_cbf_mv["events"],
    "meta_hr": df_cbf_mv["hr"],
    "lci": df_cbf_mv["lci"],
    "uci": df_cbf_mv["uci"],
    "meta_p": df_cbf_mv["p"],
    "same_dir": 1,
    "meta_fdr": None,
})
df_s7 = pd.concat([df_meta_os, df_cbf_mv_fmt], ignore_index=True)

# Table S8: Ex Vivo Drug Confounding & CBFB-MYH11 HOXA10-AS Multi-Drug Resistance
df_ven_conf = pd.read_csv(TAB_DIR / "11e_npm1_venetoclax_state_confounding.csv")
df_ven_conf.insert(0, "analysis_block", "BeatAML2_NPM1m_Venetoclax_State_Confounding")
df_beat_drug = pd.read_csv(TAB_DIR / "11b_beataml2_exvivo_drug_associations.csv")
df_cbf_drug = df_beat_drug[
    (df_beat_drug["subtype"] == "CBFB_MYH11")
    & (df_beat_drug["feature"] == "HOXA10-AS")
    & (df_beat_drug["fdr"] < 0.05)
].sort_values("rho_auc", ascending=False).copy()
df_cbf_drug_fmt = pd.DataFrame({
    "analysis_block": "BeatAML2_CBFB_MYH11_HOXA10AS_FDR05_Resistance",
    "gene": "HOXA10-AS -> " + df_cbf_drug["inhibitor"].astype(str),
    "n": df_cbf_drug["n"],
    "rho_ven_raw": df_cbf_drug["rho_auc"],
    "p_raw": df_cbf_drug["p_value"],
    "rho_ven_adj_state": df_cbf_drug["fdr"],
    "p_adj_state": None,
})
df_fimm = pd.read_csv(TAB_DIR / "11d_fimm_aml_exvivo_drug_validation.csv")
df_fimm_sub = df_fimm[
    (df_fimm["drug"].isin(["Venetoclax", "Navitoclax"]))
    & (df_fimm["feature"].isin(["NPM1", "NEAT1", "GAS5", "BCL2", "MCL1", "Monocytic_Score", "SIG_Myeloid_Mature"]))
].copy()
df_fimm_fmt = pd.DataFrame({
    "analysis_block": "FIMM_AML_ExVivo_sDSS_Replication",
    "gene": df_fimm_sub["feature"].astype(str) + " -> " + df_fimm_sub["drug"].astype(str) + " (sDSS)",
    "n": df_fimm_sub["n"],
    "rho_ven_raw": df_fimm_sub["rho_sDSS"],
    "p_raw": df_fimm_sub["p_value"],
    "rho_ven_adj_state": df_fimm_sub["fdr"],
    "p_adj_state": None,
})
df_s8 = pd.concat([df_ven_conf, df_cbf_drug_fmt, df_fimm_fmt], ignore_index=True)
df_s8.rename(columns={
    "gene": "Feature_or_Drug_Pair",
    "rho_ven_raw": "Spearman_Rho_Raw",
    "p_raw": "P_Value_Raw",
    "rho_ven_adj_state": "Partial_Rho_StateAdj_or_FDR",
    "p_adj_state": "P_Value_StateAdj"
}, inplace=True)

# Table S9: Independent AML_StateSpace_2025 CITE-seq, Genotyping & NPM1 Class I/II
df_15a = pd.read_csv(TAB_DIR / "15a_statespace_sc_within_state_replication.csv")
df_15b = pd.read_csv(TAB_DIR / "15b_statespace_genotyped_mut_vs_wt.csv")
df_15c = pd.read_csv(TAB_DIR / "15c_statespace_citeseq_adt_protein_cor.csv")
df_15c_top = df_15c[df_15c["adt_protein"].isin(["CD117", "C3AR", "CD33", "CD123", "CD45RA", "CD45RO", "CD34", "CD38"])].copy()
df_15e = pd.read_csv(TAB_DIR / "15e_statespace_npm1_class1_vs_class2_bulk.csv")
s9_rows = []
for _, r in df_15a.iterrows():
    s9_rows.append(["WithinState_NPM1_Cor_Replication", r["gene"], "vs_NPM1_mRNA (54 units, 12 pts)", int(r["total_cells"]), r["median_rho"], r["mean_rho"], r["wilcox_p"], f"pct_neg={r['pct_neg']:.1f}%"])
for _, r in df_15b.iterrows():
    s9_rows.append(["SingleCell_NPM1_Genotyping_Mut_vs_WT", r["gene"], "NPM1_Mut_vs_NPM1_WT (12 paired pts)", int(r["n_pts_geno"]), r["med_mut"], r["med_wt"], r["p_mut_vs_wt"], f"log2FC_malig_vs_imm={r['log2fc_malig_imm']:+.2f}"])
for _, r in df_15c_top.iterrows():
    s9_rows.append(["CITEseq_ADT_Surface_Protein_Cor", r["gene"], "ADT_" + str(r["adt_protein"]), int(r["n_patients"]), r["median_rho"], r["mean_rho"], r["wilcox_p"], "Within-patient malignant blasts"])
for _, r in df_15e.iterrows():
    s9_rows.append(["Bulk_NPM1_ClassII_vs_ClassI_" + str(r["cohort"]), r["gene"], f"ClassII(n={int(r['n_class2_mono'])})_vs_ClassI(n={int(r['n_class1_prim'])})", int(r["n_class1_prim"]) + int(r["n_class2_mono"]), r["diff_c2_minus_c1"], r["mean_class2"], r["p_mw"], f"mean_ClassI={r['mean_class1']:.2f}"])
df_s9 = pd.DataFrame(s9_rows, columns=["Analysis_Module", "Gene", "Comparison_or_ADT_Target", "N_Patients_or_Cells", "Primary_Estimate", "Secondary_Estimate", "P_Value", "Additional_Metric"])

# Table S10: Layer F7 Quantitative TMT Proteomics (CCLE Gygi 2020)
df_16a = pd.read_csv(TAB_DIR / "16a_ccle_driver_mrna_vs_protein_coupling.csv")
df_16b = pd.read_csv(TAB_DIR / "16b_ccle_ncrna_to_mrna_vs_protein_decoupling.csv")
df_16a_fmt = pd.DataFrame({
    "Analysis_Block": "Driver_mRNA_vs_Protein_Coupling",
    "Scope": df_16a["scope"],
    "Driver": df_16a["driver"],
    "ncRNA_or_Benchmark": "Self_mRNA_to_Protein",
    "Class": "Driver_Protein_Coupling",
    "N_Paired_Lines": df_16a["n_paired"],
    "Rho_to_mRNA": df_16a["rho_mrna_vs_protein"],
    "P_to_mRNA": df_16a["p_mrna_vs_protein"],
    "Rho_to_Protein": df_16a["rho_mrna_vs_protein"],
    "P_to_Protein": df_16a["p_mrna_vs_protein"],
    "Attenuation_Delta": 0.0,
})
df_16b_fmt = pd.DataFrame({
    "Analysis_Block": "ncRNA_to_mRNA_vs_Protein_Decoupling",
    "Scope": df_16b["scope"],
    "Driver": df_16b["driver"],
    "ncRNA_or_Benchmark": df_16b["ncRNA"],
    "Class": df_16b["ncRNA_class"],
    "N_Paired_Lines": df_16b["n_paired"],
    "Rho_to_mRNA": df_16b["rho_nc_to_mRNA"],
    "P_to_mRNA": df_16b["p_nc_to_mRNA"],
    "Rho_to_Protein": df_16b["rho_nc_to_Protein"],
    "P_to_Protein": df_16b["p_nc_to_Protein"],
    "Attenuation_Delta": df_16b["attenuation_delta"],
})
df_s10 = pd.concat([df_16a_fmt, df_16b_fmt], ignore_index=True)

# ------------------------------------------------------------------
# 3. Write Multi-Sheet Excel Workbook (ZERO white text, ZERO hidden sheets/rows/cols)
# ------------------------------------------------------------------
sheets = [
    ("Table_S1_Cohort_Summary", "Supplementary Table S1. Summary of all 19 multi-omics bulk, microarray, single-cell/CITE-seq, proteomics, ex vivo drug, clinical VEN+HMA, and perturbation cohorts.", df_s1),
    ("Table_S2_12Driver_Firewall", "Supplementary Table S2. Complete Seven-Layer Confounding Firewall attrition counts, median PGPI, single-cell survival rates, and adult F6 driver mRNA meta-OS across 12 AML driver targets.", df_s2),
    ("Table_S3_PGPI_Benchmark", "Supplementary Table S3. Pan-Gene Promiscuity Index (PGPI) benchmark across 28 sentinel lncRNAs against 15,886 protein-coding genes in BeatAML 2.0 (n = 602).", df_s3),
    ("Table_S4_Candidate_Audit", "Supplementary Table S4. Curated bulk-to-single-cell candidate audit across all 12 AML driver targets (all Tier-A single-cell survivors and top bulk-collapsed benchmarks).", df_s4),
    ("Table_S5_Perturbation_Bench", "Supplementary Table S5. Complete 7-study bidirectional causal perturbation RNA-seq benchmark across 17 experimental contrasts and 35 core driver/ncRNA/differentiation genes.", df_s5),
    ("Table_S6_VENHMA_Multivar", "Supplementary Table S6. Real-world Finland VEN+HMA cohort (n = 74) univariate biomarker OS Cox regressions and 16-model technical, genomic, and transcriptomic multivariate/stratified audit for NEAT1.", df_s6),
    ("Table_S7_CBF_MetaOS_Multivar", "Supplementary Table S7. Adult 6-cohort meta-OS summary for CBFB-MYH11, RUNX1-RUNX1T1, and NPM1-mutated AML, plus BeatAML 2.0 and GSE6891 multivariate Cox validation of HOXA10-AS in CBFB-MYH11 AML.", df_s7),
    ("Table_S8_Drug_Confound_Res", "Supplementary Table S8. BeatAML 2.0 NPM1-mutated ex vivo Venetoclax state-confounding partial correlations, all 11 FDR < 0.05 CBFB-MYH11 HOXA10-AS drug-resistance hits, and FIMM_AML replication.", df_s8),
    ("Table_S9_StateSpace_CITEseq", "Supplementary Table S9. Independent AML StateSpace 2025 CITE-seq validation (12 NPM1-mutated patients, 44,891 blasts): within-state replication, single-cell NPM1_Mut vs NPM1_WT genotyping, surface ADT correlations, and NPM1 Class I vs Class II comparisons.", df_s9),
    ("Table_S10_Proteome_F7", "Supplementary Table S10. Layer F7 quantitative TMT mass-spectrometry proteomics audit (CCLE Gygi 2020, n = 371 pan-cancer / n = 40 hematopoietic / n = 14 myeloid lines): driver mRNA-protein coupling and ncRNA-to-protein decoupling.", df_s10),
]

wb = openpyxl.Workbook()
# Remove default empty sheet
wb.remove(wb.active)

# Palette strictly uses dark text on pale tints -> ZERO #FFFFFF text anywhere!
title_font = Font(name="Calibri", size=11, bold=True, color="1B365D")
header_font = Font(name="Calibri", size=10, bold=True, color="1B365D")
data_font = Font(name="Calibri", size=10, bold=False, color="111827")
title_fill = PatternFill(start_color="EEF3F8", end_color="EEF3F8", fill_type="solid")
header_fill = PatternFill(start_color="DCE6F1", end_color="DCE6F1", fill_type="solid")
zebra_fill = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
thin_border = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="thin", color="CBD5E1"),
    bottom=Side(style="thin", color="CBD5E1"),
)
header_border = Border(
    left=Side(style="thin", color="94A3B8"),
    right=Side(style="thin", color="94A3B8"),
    top=Side(style="medium", color="1B365D"),
    bottom=Side(style="medium", color="1B365D"),
)

for sheet_name, title_text, df in sheets:
    ws = wb.create_sheet(title=sheet_name)
    ws.sheet_state = "visible"
    n_cols = len(df.columns)

    # Row 1: Complete Table Title merged across columns
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=n_cols)
    tcell = ws.cell(row=1, column=1, value=title_text)
    tcell.font = title_font
    tcell.fill = title_fill
    tcell.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
    ws.row_dimensions[1].height = 30

    # Row 2: Column Headers
    for ci, col_name in enumerate(df.columns, start=1):
        hcell = ws.cell(row=2, column=ci, value=str(col_name))
        hcell.font = header_font
        hcell.fill = header_fill
        hcell.border = header_border
        hcell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.row_dimensions[2].height = 24

    # Data rows (Row 3+)
    for ri, row in enumerate(df.itertuples(index=False), start=3):
        is_even = (ri % 2 == 0)
        for ci, val in enumerate(row, start=1):
            if pd.isna(val):
                out_val = ""
            elif isinstance(val, float):
                if abs(val) > 0 and (abs(val) < 1e-3 or abs(val) >= 1e5):
                    out_val = float(f"{val:.3e}")
                else:
                    out_val = round(val, 4)
            else:
                out_val = val
            dcell = ws.cell(row=ri, column=ci, value=out_val)
            dcell.font = data_font
            dcell.border = thin_border
            if is_even:
                dcell.fill = zebra_fill
            dcell.alignment = Alignment(
                horizontal="right" if isinstance(out_val, (int, float)) else "left",
                vertical="center",
            )

    # Auto-fit column widths reasonably
    for ci, col_name in enumerate(df.columns, start=1):
        col_vals = [str(col_name)] + [str(v) for v in df.iloc[:100, ci - 1].dropna().tolist()]
        max_len = max(len(s) for s in col_vals)
        ws.column_dimensions[get_column_letter(ci)].width = min(max(max_len + 3, 12), 48)

    ws.freeze_panes = "A3"

xlsx_out = PKG_DIR / "Supplementary_Tables.xlsx"
wb.save(xlsx_out)
print(f"Saved 10-sheet Supplementary_Tables.xlsx -> {xlsx_out} ({xlsx_out.stat().st_size / 1024:.1f} KB)")
