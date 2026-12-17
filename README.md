# Seven-Layer Multi-Omics Confounding Firewall and Bidirectional Perturbation Audit of ncRNA-to-Driver Regulation in Acute Myeloid Leukemia

<!-- ZENODO-DOI-BADGE:START -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25328574.svg)](https://doi.org/10.5281/zenodo.25328574)
<!-- ZENODO-DOI-BADGE:END -->

This repository contains the complete reproducible computational analysis code, summary audit tables, and publication-grade figures for our multi-cohort, multi-omics audit of bulk-inferred `ncRNA -> driver mRNA -> signaling -> prognosis` regulatory hypotheses across Acute Myeloid Leukemia (AML).

## Overview & Core Findings

Across **1,886 full-transcriptome bulk RNA-seq AML patients** (BeatAML 2.0, GSE146173/AMLCG, TCGA-LAML, St. Jude Pediatric AML 2024), **1,083 independent adult microarray AML patients** (GSE6891, GSE37642 GPL96/GPL570), **351,121 malignant single cells** across two independent scRNA-seq / CITE-seq atlases (Zeng 2025 9-cohort atlas `306,230` blasts + AML StateSpace 2025 CITE-seq with single-cell `NPM1` genotyping `44,891` blasts), **paired quantitative TMT mass-spectrometry proteomics** (CCLE Gygi 2020 `n = 371` pan-cancer / `n = 40` hematopoietic), **8 bidirectional causal perturbation studies** (including primary human CD34+ HSPC `HOXA10-AS` overexpression `GSE123694`), **two ex vivo drug screens** (BeatAML 2.0 `n = 465`, FIMM_AML `n = 132`), and **real-world Venetoclax + HMA clinical cohorts** (Finland VEN+HMA `n = 74` + BeatAML 2.0 real-world VEN subset `n = 23`), we show:

1. **Systematic Attrition Across a Seven-Layer Confounding Firewall (12 Driver Targets, 8 AML Genotypes)**:
   - **F1 (Pseudogene Cross-Mapping)**: `4,807` pseudogene–driver pairs (`|rho| >= 0.4` in BeatAML 2.0, led by `NPM1P27`, `rho = 0.943`).
   - **F2 (Pan-Gene Promiscuity Index, PGPI)**: Recurrent bulk *trans* hits (`CKMT2-AS1` 29.9%, `NNT-AS1` 29.7%, `HCG18` 29.5%, `MCM3AP-AS1` 29.1%, `OIP5-AS1` 28.9%, `ENTPD1-AS1` 27.9%) correlate (`|rho| >= 0.4`) with 25%–30% of the entire human protein-coding genome yet collapse to `r ≈ 0` in single cells, contrasting sharply with *cis*-locus benchmarks (`MEIS1-AS3` 0.06%, `HOTTIP` 0.12%, `LINC00649` 0.24%, `HOTAIRM1` 0.60%, `HOXA10-AS` 2.30%) and `NEAT1` (1.79%).
   - **F3–F4 (Cell-Source, Genomic & Master-Program Confounding)**: Direct single-cell `NPM1` mutation genotyping confirms `LINC00649` in `NPM1`-mutated AML is ~10-fold higher in `NPM1`-wild-type normal marrow cells than in `NPM1`-mutated malignant clones (`paired p = 0.0122`, `log2FC = -1.99`), whereas `HOXA10-AS` is strictly enriched in `NPM1`-mutated blasts (`p = 4.88e-4`). Adjusting for `MYC` and ribosome biogenesis collapses `DANCR`, `KTN1-AS1`, and `SNHG` family associations.
   - **F5 (Single-Cell Within-Patient Within-State Metacells)**: Only **38 / 454 (8.4%)** F4-passing bulk candidates survive within-patient within-state single-cell testing (`CBFB-MYH11`: `0/19`; `TP53`-mut: `1/30` promiscuous `ENTPD1-AS1`).
   - **F6 (Adult Clinical Survival Audit)**: **0 / 12 (0.0%)** AML driver mRNA levels predict overall survival (OS) within their own mutated or rearranged subtype (all adult meta-Cox `p >= 0.11`).
   - **F7 (Quantitative TMT Mass-Spec Proteome Decoupling)**: Post-transcriptional buffering decouples `GAS5 -> NPM1` (Heme mRNA `+0.298` -> protein `+0.031, p = 0.85`), `SNHG6 -> NPM1` (`+0.194 -> +0.008, p = 0.88`), `GAS5 -> RPL5` (`+0.445 -> +0.080, p = 0.12`), `FGD5-AS1 -> CBFB` (`+0.246 -> -0.006, p = 0.91`), and `LINC-PINT -> TP53` (`-0.224 -> -0.075, p = 0.15`), while `t(8;21)` single-cell Tier-A `MIR181A1HG` (`+0.556, p = 2.0e-4`) and *cis* 21q22 `LINC00649` (`+0.209, p < 1e-4`) retain direct `RUNX1` protein coupling.
2. **Bidirectional Experimental Perturbation Benchmark (8 GEO Studies)**:
   - Acute `RUNX1-RUNX1T1` dTAG degradation (`GSE153264`) immediately downregulates bulk #1 candidate `PROSER2-AS1` at 4h (`log2FC = -0.595, q = 0.0061`) and 24h (`-0.703, q = 0.0013`), proving reverse causality (`fusion protein -> ncRNA`).
   - Acute `NPM1c` dTAG degradation (`GSE196477`) shuts down *cis* `HOXA10-AS` (`-1.31, padj = 7.1e-124`) and `HOTTIP` (`-0.88, padj = 6.7e-39`) within 3h, and at 24h co-induces differentiation (`CD14 +0.81`, `LYZ +1.50`), cell-cycle arrest (`CDKN1A +0.40`), `NEAT1` (`+0.620, padj = 8.9e-4`), and `BCL2` (`+0.579, padj = 2.2e-62`).
   - Forward *cis* positive control `HOTTIP` CRISPR KO / VP160 activation (`GSE114981`) bidirectionally shifts adjacent `HOXA11` (`-1.86` / `+2.68`) and `HOXA13` (`-1.01` / `+0.65`), whereas 70% `NEAT1` ASO knockdown (`GSE309556`) and `GAS5` siRNA knockdown (`GSE129624`) have zero effect on `NPM1`, `TP53`, `MYC`, `BCL2`, `MCL1`, `RUNX1`, or `CBFB`.
   - Forward `HOXA10-AS` overexpression in primary human CD34+ HSPCs (`GSE123694`, Al-Kershi et al., *Blood Adv* 2019) leaves all AML driver mRNAs unchanged (`CBFB -0.11, p = 0.31`; `MYH11 +0.13, p = 0.38`; `RUNX1 -0.04`; `NPM1 -0.26`) while directly inducing NF-κB/anti-apoptotic & quiescence genes (`BIRC3 +1.67, p = 0.0019`; `RELB +0.43, p = 0.010`; `CDKN1A +0.54`) and repressing mitotic spindle/G2M regulators (`CCNB2 -0.72, p = 0.00064`; `SPDL1 -0.83, p = 0.0018`; `CENPE -0.79, p = 0.0019`; `KIF14 -0.64, p = 0.0078`).
3. **Two High-Impact Clinical & Translational Discoveries Beyond Linear Driver Regulation**:
   - **Therapy-Context Reversal of `NEAT1`**: Single-cell CITE-seq surface proteomics confirms `NEAT1` marks a non-cycling `C3AR+ / CD117-` stress/differentiation state (replicated in two independent scRNA-seq cohorts, `p = 6.1e-7`). Formal pan-AML cohort-stratified Cox interaction modeling confirms a highly significant `NEAT1 × Therapy` reversal between 3 adult RNA-seq chemotherapy-era cohorts (`n = 933`, `HR = 1.060`; `NPM1`-mut `HR = 1.219, p = 0.0128`; BeatAML2 HMA monotherapy without Venetoclax `n = 76, HR = 1.05, p = 0.72`) and real-world clinical Venetoclax + HMA (`Finland_VENHMA, n = 74`, response `AUC = 0.742, p = 0.0045`, OS `HR = 0.481, p = 4.80e-6`, Log-rank `p = 6.53e-5`): **interaction `HR = 0.454` (95% CI `0.328–0.628`, `LRT p = 9.77e-7`; multivariate-adjusted `LRT p = 2.23e-5`)**, while negative controls `NPM1` (`LRT p = 0.21`) and `BCL2` (`LRT p = 0.54`) show zero therapy interaction. Independent BeatAML 2.0 real-world Venetoclax-treated patients (`n = 23`, `HR = 0.707`; strict `VEN+HMA` combo `n = 20`, `HR = 0.763`) mirror the same protective direction (`2-cohort pooled VEN+HMA n = 94` interaction `LRT p = 1.84e-6`), and `NEAT1` survives all 16 technical, genomic, and transcriptomic multivariate/subgroup audits (`full-adjusted HR = 0.454, p = 6.74e-4`).
   - **Multi-Drug-Resistant `HOXA10-AS+` `CBFB-MYH11` (`inv(16)`) Subgroup**: `HOXA10-AS` robustly stratifies adult `CBFB-MYH11` OS across two primary adult cohorts (`BeatAML 2.0 n = 40` + `GSE6891 n = 33`, `meta-HR = 1.964, p = 2.82e-5, FDR = 4.79e-4`) and strengthens across all 4 non-overlapping adult cohorts (`n = 90`, 28 deaths: stratified pooled `HR = 2.03, p = 3.50e-6`; `HOXA9`-adjusted `HR = 2.02, p = 2.29e-5`), independent of age, `KIT`/`RAS` co-mutations, `MYH11`/`CBFB`, and `HOXA9` (`BeatAML full-adjusted HR = 3.054, p = 0.0012`; `GSE6891 HOXA9-adjusted HR = 1.749, p = 0.0081`), accompanied by ex vivo multi-drug resistance across **11 FDR < 0.05** mitotic and kinase inhibitors (Volasertib, Entospletinib, Tozasertib, TG100-115, NVP-ADW742, CYT387, MLN120B, Idelalisib, SGX-523, Alisertib, JNJ-38877605).

## Reusable Python Toolkit (`ncrna_firewall`)

Starting in **`v1.1.0`**, the core Seven-Layer Confounding Firewall and PGPI engine is packaged as a standalone, cancer-agnostic Python module and CLI (`ncrna_firewall/`) for auditing any bulk RNA-seq and paired proteomics dataset:

```bash
# 1. Compute Pan-Gene Promiscuity Index (PGPI) for candidate ncRNAs
python -m ncrna_firewall pgpi --expr expr_matrix.csv --coding coding_genes.txt --ncrna candidate_ncrnas.txt --out pgpi_scores.csv

# 2. Run Bulk Layers F1-F4 Confounding Firewall + PGPI screening for a target driver mRNA
python -m ncrna_firewall audit --expr subtype_expr.csv --target NPM1 --ncrna candidate_ncrnas.txt \
  --coding coding_genes.txt --pgpi-ref pancohort_expr.csv --cov-f3 state_covs.csv --cov-f4 master_programs.csv --out firewall_audit.csv

# 3. Run Layer F7 Quantitative Proteome Decoupling Audit
python -m ncrna_firewall proteome --rna rna_matrix.csv --prot protein_matrix.csv --target NPM1 --ncrna candidate_ncrnas.txt --out f7_proteome.csv

# 4. Run end-to-end verification tests
python scripts/22_test_ncrna_firewall_cli.py
```

## Repository Structure

```text
├── ncrna_firewall/                                        # Reusable standalone Python package & CLI (F1-F4, PGPI, F7)
│   ├── __init__.py
│   ├── firewall.py
│   └── __main__.py
├── scripts/
│   ├── 01_prepare_bulk_cohorts.py                         # Harmonize BeatAML2, TCGA-LAML, St. Jude RNA-seq & signaling
│   ├── 01b_prepare_gse146173.py                           # Harmonize GSE146173 (AMLCG) RNA-seq & clinical metadata
│   ├── 02_bulk_driver_ncrna_screen.py                     # Core 4-driver bulk ncRNA screens & pseudogene audit
│   ├── 02b_select_candidates_and_stress.py                # MYC/Ribosome master-program stress tests
│   ├── 03_sc_aml_validation.R                             # Zeng 2025 single-cell compartment & metacell audit
│   ├── 04_survival_and_mediation.R                        # Bulk cohort Cox meta-analysis & driver mediation
│   ├── 05_integrate_and_audit.py                          # Phase 1 integration & classification
│   ├── 08_expanded_bulk_6layer_audit.py                   # Full 12-target (8 AML driver archetypes) F1-F4 bulk audit
│   ├── 09_expanded_sc_6layer_audit.R                      # Full 12-target single-cell audit (306,230 blasts)
│   ├── 10_deepdive_npm1_drug_venhma_and_promiscuity.py    # PGPI, BeatAML2 ex vivo drug screen & VEN+HMA prep
│   ├── 10b_fimm_and_venhma_raw.py                         # FIMM_AML validation & Finland VEN+HMA raw Salmon lncRNAs
│   ├── 10c_venhma_raw_lncrna_and_drug_partial.py          # BeatAML2 Venetoclax state-confounding partial correlations
│   ├── 11_deepdive_cbf_adult_survival.py                  # GSE6891 & GSE37642 probe mapping & harmonisation
│   ├── 11b_adult_6cohort_meta_survival.R                  # 6-cohort adult CBF-AML & NPM1 meta-OS + Finland VEN+HMA OS
│   ├── 12_integrate_12drivers_and_venhma_mv.py            # Master 12-target firewall integration & clinical covariates
│   ├── 12b_prep_mv_and_expanded_os.py                     # Export BeatAML2 CBF & expanded-6 adult driver OS tables
│   ├── 12c_venhma_cbf_multivariate_and_12os.R             # 16-model VEN+HMA & CBFB-MYH11 multivariate Cox audits
│   ├── 12d_finalize_12driver_master_table.py              # Finalize 3-cohort expanded OS inputs
│   ├── 12e_update_13a_table.py                            # Finalize 12-target Six-Layer Master Attrition Table
│   ├── 13a–13g_*perturb*.py                               # Fetch & analyze 7 bidirectional GEO perturbation RNA-seq studies
│   ├── 14_generate_final_fused_figures.R                  # Render publication-grade Figures 1–5 (PNG + vector PDF)
│   ├── 15j_statespace_npm1_citeseq_and_class_validation.R # Independent AML StateSpace 2025 CITE-seq + NPM1 genotyping
│   ├── 15l_ccle_proteome_decoupling_and_npm1_class.py     # Layer F7 CCLE TMT mass-spec proteome decoupling & NPM1 Class I/II
│   ├── 16_generate_fig6_multiomics.R                      # Render publication-grade Figure 6 (PNG + vector PDF)
│   ├── 20a_pan_aml_neat1_interaction_and_cbf_prep.py      # Harmonize pan-AML chemo, HMA-mono & real-world VEN cohorts
│   ├── 20b_pan_aml_neat1_interaction_and_cbf_os.R         # Formal NEAT1 x Therapy interaction Cox & 4-cohort CBF sensitivity
│   ├── 21_gse123694_hoxa10as_hspc_perturbation.py         # 8th perturbation benchmark: CD34+ HSPC HOXA10-AS OE (GSE123694)
│   └── 22_test_ncrna_firewall_cli.py                      # End-to-end verification tests for ncrna_firewall package & CLI
├── results/
│   ├── figures/                                           # Publication-grade Figures 1–6 (300 DPI PNG + vector PDF)
│   ├── tables/                                            # Complete statistical audit & validation CSV tables
│   └── Fused_AML_ncRNA_Driver_Final_Report.md             # Technical synthesis report
├── requirements.txt                                       # Python 3.12 dependencies
├── R_packages.txt                                         # R 4.4.2 dependencies
├── CITATION.cff                                           # Machine-readable citation metadata
└── LICENSE                                                # MIT License
```

## Public Data Sources

Large raw and processed expression matrices are excluded from version control (`.gitignore`) and can be retrieved directly from their public primary repositories:

| Layer | Cohort / Dataset | Public Accession / Source |
| :--- | :--- | :--- |
| Bulk RNA-seq | BeatAML 2.0 (`n = 602`), GSE146173 (`n = 246`), TCGA-LAML (`n = 151`), St. Jude Pediatric AML 2024 (`n = 887`) | Vizome / `biodev/beataml2.0_data`, GEO `GSE146173`, GDC `TCGA-LAML`, St. Jude Cloud / cBioPortal |
| Adult Microarray | GSE6891 (`n = 521`), GSE37642 GPL96 (`n = 422`) & GPL570 (`n = 140`) | GEO `GSE6891`, `GSE37642` |
| Single-Cell & CITE-seq | Zeng et al. 2025 AML 21-Cohort Atlas (`306,230` blasts); AML StateSpace 2025 CITE-seq (`44,891` `NPM1`-mutated blasts) | BoneMarrowMap / Zeng 2025; *Nature Communications* 2025 (`41467_2025_66546`) |
| Ex Vivo Drug & Clinical VEN+HMA | BeatAML 2.0 Inhibitor Screen (`n = 465`), FIMM_AML Malani 2022 (`n = 132`), Finland VEN+HMA (`n = 74`) | BeatAML 2.0, FIMM AML, Kuusanmäki / Finnish VEN+HMA RNA-seq |
| Quantitative Proteomics (F7) | CCLE Quantitative TMT Mass-Spec Proteomics (Nusinow et al., *Cell* 2020) + CCLE 2019 RNA-seq TPM (`n = 371` paired) | Gygi Lab Harvard (`protein_quant_current_normalized.csv.gz`) & Broad CCLE |
| Bidirectional Perturbations | `GSE153264` (`RUNX1-RUNX1T1` dTAG), `GSE196477` (`NPM1c` dTAG/Selinexor), `GSE127506` (Menin-i `VTP50469`), `GSE114981` (`HOTTIP` KO/VP160), `GSE309556` (`NEAT1` ASO), `GSE129624` (`GAS5` siRNA), `GSE168444` (`HOXA-AS3` siRNA), `GSE123694` (CD34+ HSPC `HOXA10-AS` OE) | NCBI GEO |

## Reproducibility

- **Python**: `3.12.1` (`pip install -r requirements.txt`)
- **R**: `4.4.2` (install CRAN/Bioconductor packages listed in `R_packages.txt`)
- Figures 1–6 can be regenerated directly from the included summary CSV tables in `results/tables/` by running:
  ```bash
  Rscript scripts/14_generate_final_fused_figures.R
  Rscript scripts/16_generate_fig6_multiomics.R
  ```

## License

Released under the [MIT License](LICENSE).
