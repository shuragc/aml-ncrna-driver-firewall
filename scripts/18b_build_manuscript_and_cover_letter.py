import json
import re
from pathlib import Path
import pandas as pd
import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn, nsdecls

ROOT = Path(r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA")
REF_JSON = ROOT / "results" / "tables" / "17_verified_references.json"
TAB_13A = ROOT / "results" / "tables" / "13a_all12_drivers_6layer_attrition_master.csv"
PKG_DIR = ROOT / "submission_package"
FIG_DIR = PKG_DIR / "Figures"
PKG_DIR.mkdir(parents=True, exist_ok=True)

refs_db = json.loads(REF_JSON.read_text(encoding="utf-8"))

# ------------------------------------------------------------------
# Deterministic Sequential Citation Manager (guarantees 1-to-1 match)
# ------------------------------------------------------------------
class CitationManager:
    def __init__(self, db):
        self.db = db
        self.order = []
        self.key_to_num = {}

    def cite(self, *keys):
        nums = []
        for k in keys:
            if k not in self.db:
                raise KeyError(f"Unverified reference key: {k}")
            if k not in self.key_to_num:
                self.order.append(k)
                self.key_to_num[k] = len(self.order)
            nums.append(self.key_to_num[k])
        nums = sorted(set(nums))
        # Compress contiguous ranges e.g. [1,2,3] -> [1-3]
        ranges = []
        start = prev = nums[0]
        for n in nums[1:]:
            if n == prev + 1:
                prev = n
            else:
                ranges.append(f"{start}" if start == prev else (f"{start},{prev}" if prev == start + 1 else f"{start}-{prev}"))
                start = prev = n
        ranges.append(f"{start}" if start == prev else (f"{start},{prev}" if prev == start + 1 else f"{start}-{prev}"))
        return "[" + ",".join(ranges) + "]"

    def format_reference(self, idx, key):
        r = self.db[key]
        authors = r["authors"]
        if r["n_authors"] > 6:
            au_str = ", ".join(authors[:6]) + " et al."
        else:
            au_str = ", ".join(authors) + "."
        vol_issue = r["volume"]
        if r["issue"]:
            vol_issue = f"{vol_issue}({r['issue']})" if vol_issue else ""
        pages = f":{r['pages']}" if r["pages"] else ""
        title_clean = r["title"].rstrip(".")
        title_end = "" if title_clean.endswith(("?", "!")) else "."
        doi_part = f" https://doi.org/{r['doi']}" if r["doi"] else ""
        pmid_part = f" (PMID: {r['pmid']})" if r["pmid"] else ""
        return f"[{idx}] {au_str} {title_clean}{title_end} {r['journal']} {r['year']};{vol_issue}{pages}.{doi_part}{pmid_part}"

    def all_formatted(self):
        return [self.format_reference(i + 1, k) for i, k in enumerate(self.order)]


cm = CitationManager(refs_db)
C = cm.cite

# ------------------------------------------------------------------
# Compose Full Publication-Ready English Manuscript Content
# ------------------------------------------------------------------
TITLE = (
    "A Seven-Layer Multi-Omics Confounding Firewall and Bidirectional Perturbation Audit "
    "Dismantle Bulk ncRNA-to-Driver Regulation in AML While Uncovering Therapy-Context "
    "Reversal of NEAT1 and a Multi-Drug-Resistant HOXA10-AS+ inv(16) Subgroup"
)
RUNNING_TITLE = "Multi-Omics Audit of ncRNA-Driver Regulation in AML"
AUTHORS = "Chao Guo1,*"
AFFILIATIONS = (
    "1Department of Hematology and Computational Oncology Research Group "
    "(Correspondence: chao.guo@example.org; ORCID / institutional address to be finalized prior to submission)."
)
KEYWORDS = (
    "Acute myeloid leukemia; Long non-coding RNA; Confounding firewall; Single-cell RNA-seq; "
    "CITE-seq; Quantitative proteomics; Perturbation RNA-seq; NEAT1; Venetoclax; CBFB-MYH11; HOXA10-AS"
)

ABSTRACT = (
    "Bulk co-expression analyses routinely infer linear regulatory axes in which long non-coding RNAs (lncRNAs) "
    "modulate oncogenic driver mRNAs to govern signaling and survival in acute myeloid leukemia (AML). Here, we audit "
    "this paradigm across 12 AML driver targets (eight genetic archetypes) by integrating 1,886 full-transcriptome "
    "RNA-seq profiles, 1,083 independent adult microarrays, 351,121 malignant blasts across two non-overlapping "
    "single-cell/CITE-seq atlases with direct single-cell NPM1 genotyping, paired quantitative TMT proteomics (n = 371), "
    "7 bidirectional perturbation studies (17 contrasts), two ex vivo drug screens (n = 597), and a real-world "
    "Venetoclax plus hypomethylating agent (VEN+HMA) clinical cohort (n = 74). Across our Seven-Layer Confounding "
    "Firewall, 4,807 pseudogene artifacts and 9,675 raw bulk pairs collapse: only 38/454 (8.4%) program-adjusted "
    "candidates survive within-state single-cell testing, 0/12 driver mRNAs predict subtype-specific overall survival "
    "(all P >= 0.11), and post-transcriptional buffering decouples ncRNA correlations from driver proteins. Our Pan-Gene "
    "Promiscuity Index (PGPI) shows recurrent bulk trans hits correlate with 25%-30% of the coding genome yet collapse "
    "to r ~ 0 in single cells, while bidirectional perturbations confirm reverse causality, cis specificity, and trans "
    "nullity. Removing spurious driver mediation uncovers two clinical discoveries: NEAT1 marks a quiescent C3AR+/CD117- "
    "state whose prognostic polarity reverses from adverse under chemotherapy (HR = 1.22, P = 0.0128) to protective "
    "under real-world VEN+HMA (HR = 0.481, P = 4.80e-6; 16-model adjusted HR = 0.454, P = 6.74e-4), and cis HOXA10-AS "
    "defines a replicated, KIT/RAS- and HOXA9-independent high-risk adult CBFB-MYH11 subgroup (meta-HR = 1.964, "
    "P = 2.82e-5) resistant to 11 mitotic/kinase inhibitors (FDR < 0.05)."
)

SECTIONS = [
    ("Introduction", [
        (
            f"Acute myeloid leukemia (AML) is a genetically heterogeneous hematologic malignancy classified by recurrent "
            f"driver mutations and chromosomal rearrangements—including NPM1, TP53, FLT3-ITD, DNMT3A, IDH1/2, KMT2A "
            f"rearrangements (KMT2A-r), and core-binding factor (CBF) fusions CBFB-MYH11 [inv(16)/t(16;16)] and "
            f"RUNX1-RUNX1T1 [t(8;21)] {C('Dohner2022_ELN', 'Papaemmanuil2016_NEJM', 'TCGA2013_LAML', 'Tyner2018_BeatAML', 'Bottomly2022_BeatAML2', 'Umeda2024_StJude')}. "
            f"Even within genetically uniform subtypes defined by the European LeukemiaNet (ELN) 2022 framework {C('Dohner2022_ELN')}, "
            f"patients exhibit wide variation in therapeutic response and survival. Over the past decade, hundreds of bulk "
            f"transcriptomic studies have proposed that long non-coding RNAs (lncRNAs) explain this clinical heterogeneity "
            f"by directly regulating driver or oncogene mRNA abundance—often invoking competing endogenous RNA (ceRNA) "
            f"networks or trans-acting transcriptional axes {C('Salmena2011_ceRNA', 'Garzon2014_PNAS', 'Schwarzer2017_NatComm', 'Mattick2023_NRMCB')}."
        ),
        (
            f"Yet fundamental quantitative and biological doubts challenge the generality of bulk-inferred ncRNA-to-mRNA "
            f"regulation. Stoichiometric experiments demonstrated that physiological lncRNA abundances rarely reach the "
            f"copy-number threshold required to derepress target mRNAs via microRNA titration {C('Denzler2014_ceRNA', 'Bosson2014_ceRNA')}. "
            f"Simultaneously, single-cell RNA sequencing (scRNA-seq) and multi-modal CITE-seq atlases revealed that bulk AML "
            f"transcriptomes represent composite mixtures of normal immune infiltrates and malignant blasts arrayed along "
            f"developmental hierarchies ranging from primitive hematopoietic stem/progenitor-like cells to mature monocytic "
            f"and inflammatory states {C('vanGalen2019_Cell', 'Zeng2022_NatMed', 'Zeng2025_BoneMarrowMap', 'Lasry2023_NatCancer', 'BeneytoCalabuig2023_CSC', 'Mumme2023_NatComm', 'RodriguezMeira2023_NG', 'AML_StateSpace_2025')}. "
            f"Furthermore, quantitative proteogenomic studies across cancer cell lines and primary AML cohorts demonstrated "
            f"extensive post-transcriptional buffering that frequently uncouples steady-state mRNA abundance from functional "
            f"protein levels {C('Liu2016_ProteomeBuffer', 'Nusinow2020_CCLEProt', 'Jayavelu2022_CancerCell')}. These layers of "
            f"confounding—pseudogene read cross-mapping, global library or nuclear-retention variation, immune/blast "
            f"composition, shared MYC/ribosomal master transcriptional programs, reverse causality from oncogenic drivers, "
            f"and mRNA-protein decoupling—have never been systematically audited together across the AML driver spectrum."
        ),
        (
            f"Two high-priority clinical questions exemplify this gap. First, in NPM1- and TP53-mutated AML, do ncRNAs "
            f"modulate mutant driver mRNA abundance to alter downstream oncogenic signaling, Venetoclax sensitivity "
            f"{C('DiNardo2020_VIALEA', 'Pei2020_MonocyticVEN', 'Kuusanmaki2023_Blood')}, and overall survival (OS), or do "
            f"apparent ncRNA-driver links reflect latent differentiation and proliferative states? Second, within favorable-risk "
            f"CBF-AML—where 30%-40% of adult patients still relapse despite intensive chemotherapy and KIT mutations only "
            f"partially explain poor prognosis {C('Paschka2006_CBF_KIT', 'Dohner2022_ELN')}—do ncRNAs tune CBFB-MYH11 or "
            f"RUNX1-RUNX1T1 transcript dosage, or do driver-independent chromatin programs define resistant subgroups? "
            f"A rigorous multi-omics audit also allows transparent re-examination of earlier bulk-inferred prognostic lncRNAs, "
            f"such as LINC00649, whose bulk underexpression was previously linked to adverse AML survival and HOXA expression "
            f"{C('Guo2020_LINC00649')}."
        ),
        (
            f"Here, we establish a Seven-Layer Multi-Omics Confounding Firewall coupled with a Pan-Gene Promiscuity Index "
            f"(PGPI) and a 7-study bidirectional experimental perturbation benchmark across all eight major AML driver "
            f"archetypes (12 driver targets). Integrating 2,969 bulk AML transcriptomes (1,886 RNA-seq plus 1,083 independent "
            f"adult microarrays), 351,121 malignant single cells across two non-overlapping single-cell/CITE-seq cohorts "
            f"{C('Zeng2025_BoneMarrowMap', 'AML_StateSpace_2025')}, paired quantitative tandem mass tag (TMT) mass-spectrometry "
            f"proteomics {C('Nusinow2020_CCLEProt', 'Ghandi2019_CCLE')}, two ex vivo drug screens {C('Bottomly2022_BeatAML2', 'Malani2022_FIMM')}, "
            f"and a real-world clinical Venetoclax plus hypomethylating agent (VEN+HMA) cohort {C('Vanttinen2026_VENHMA')}, "
            f"we demonstrate that the linear bulk ncRNA -> driver mRNA -> prognosis paradigm overwhelmingly collapses under "
            f"rigorous confounding and causal control. Crucially, stripping away spurious driver-mRNA mediation uncovers two "
            f"replicated, clinically actionable discoveries: a complete therapy-context reversal of the paraspeckle lncRNA NEAT1 "
            f"under real-world VEN+HMA therapy and a KIT/RAS- and HOXA9-independent, multi-drug-resistant HOXA10-AS+ subgroup "
            f"within adult CBFB-MYH11 AML."
        ),
    ]),

    ("Results", [
        ("SUBHEAD", "A Seven-Layer Confounding Firewall dismantles bulk-inferred ncRNA-driver regulation across 12 AML targets"),
        (
            f"To test whether bulk co-expression identifies bona fide ncRNA regulators of AML driver genes, we assembled "
            f"four full-transcriptome bulk RNA-seq cohorts totaling 1,886 patients (BeatAML 2.0, n = 602 {C('Bottomly2022_BeatAML2')}; "
            f"GSE146173/AMLCG, n = 246 {C('Bamopoulos2020_AMLCG')}; TCGA-LAML, n = 151 {C('TCGA2013_LAML')}; and St. Jude "
            f"Pediatric AML 2024, n = 887 {C('Umeda2024_StJude')}), three non-overlapping adult microarray survival cohorts "
            f"totaling 1,083 patients (GSE6891, n = 521 {C('Verhaak2009_GSE6891')}; GSE37642 GPL96, n = 422 and GPL570, "
            f"n = 140 {C('Li2013_GSE37642')}; excluding GSE10358 due to 197/304 patient overlap with TCGA-LAML), and 306,230 "
            f"malignant blasts across nine core scRNA-seq cohorts from the BoneMarrowMap AML atlas {C('Zeng2025_BoneMarrowMap')} "
            f"(Supplementary Table S1). We evaluated 12 driver target genes within their exact mutated or rearranged genetic "
            f"contexts: NPM1 (5q35), TP53 (17p13), MYH11 (16p13) and CBFB (16q22) in CBFB-MYH11, RUNX1T1 (8q21) and RUNX1 "
            f"(21q22) in RUNX1-RUNX1T1, FLT3 (13q12) in FLT3-ITD, DNMT3A (2p23), IDH1 (2q34), IDH2 (15q26), and HOXA9 (7p15) "
            f"and MEIS1 (2p14) in KMT2A-r AML."
        ),
        (
            f"Passing all candidate ncRNA-driver pairs sequentially through Layers F1 to F6 revealed massive, systematic "
            f"attrition across every AML genotype (Fig. 1a, Table 1, and Supplementary Table S2). First, at Layer F1 "
            f"(pseudogene cross-mapping exclusion), 4,807 pseudogene-driver pairs exhibited strong bulk correlations "
            f"(|rho| >= 0.4 in BeatAML 2.0), led by NPM1 (1,044 pseudogenes, topped by NPM1P27 at rho = 0.943), IDH1 (1,007), "
            f"DNMT3A (794), and MYH11 (413). Second, among true annotated non-coding RNAs tested at Layer F2 (raw bulk "
            f"meta-analysis across 3-4 RNA-seq cohorts), 9,675 pairs passed meta-FDR < 0.05 with |meta-rho| >= 0.25. "
            f"Adjusting for hematopoietic differentiation scores, blast/immune purity proxies, and locus-level genomic covariates "
            f"(Layer F3) reduced surviving associations to 4,562 pairs, and further conditioning on MYC targets, E2F proliferation, "
            f"and nucleolar/ribosome biogenesis master programs {C('Liberzon2015_Hallmark', 'Schubert2018_PROGENy')} (Layer F4) "
            f"yielded 3,966 bulk survivors—of which only 21 resided on the same chromosomal cytoband (cis) as the target driver "
            f"(Table 1 and Supplementary Table S2)."
        ),
        (
            f"To diagnose why thousands of trans lncRNAs repeatedly surface across unrelated driver screens in bulk RNA-seq, "
            f"we developed the Pan-Gene Promiscuity Index (PGPI), defined as the percentage of all 15,886 protein-coding genes "
            f"in BeatAML 2.0 (n = 602) correlating with a given ncRNA at |rho| >= 0.4 (Fig. 1b and Supplementary Table S3). "
            f"PGPI exposed a 100- to 500-fold specificity chasm: recurrent bulk trans hits across multiple AML genotypes—"
            f"including CKMT2-AS1 (PGPI = 29.9%, 4,751 coding genes), NNT-AS1 (29.7%, 4,714 genes), HCG18 (29.5%, 4,681 genes), "
            f"MCM3AP-AS1 (29.1%, 4,628 genes), OIP5-AS1 (28.9%, 4,588 genes), ENTPD1-AS1 (27.9%, 4,436 genes), DHRS4-AS1 "
            f"(26.9%, 4,277 genes), and MAST4-AS1 (25.1%, 3,991 genes)—correlate globally with one-quarter to nearly one-third "
            f"of the human protein-coding transcriptome. By contrast, canonical cis-locus benchmarks exhibited sharp genomic "
            f"specificity: MEIS1-AS3 (0.06%, 9 genes), HOTTIP (0.12%, 19 genes), LINC00649 (0.24%, 38 genes), HOTAIRM1 (0.60%, "
            f"96 genes), HOXA-AS3 (1.35%, 215 genes), HOXA-AS2 (1.69%, 269 genes), and HOXA10-AS (2.30%, 365 genes), alongside "
            f"nuclear architectural lncRNAs NEAT1 (1.79%, 284 genes) and MALAT1 (1.32%, 210 genes) (Fig. 1b and Supplementary "
            f"Table S3)."
        ),
        (
            f"At Layer F5 (single-cell within-patient, within-differentiation-state metacell validation across 306,230 malignant "
            f"blasts in Zeng et al. 2025 {C('Zeng2025_BoneMarrowMap')}), only 38 of 454 (8.4%) driver-specific F4 bulk survivors "
            f"expressed in single cells retained concordant, statistically significant within-state correlations (Table 1 and "
            f"Supplementary Table S4). Survival rates were 0/19 (0.0%) in CBFB-MYH11 (0/3 for MYH11, 0/16 for CBFB), 1/30 (3.3%) "
            f"in TP53-mutated AML (solely promiscuous ENTPD1-AS1, PGPI = 27.9%, median r = +0.08), 1/69 (1.4%) in IDH1-mutated "
            f"AML, 1/34 (2.9%) for MEIS1 in KMT2A-r, and 3/56 (5.4%) for HOXA9 in KMT2A-r—where positive cis control HOXA10-AS "
            f"(median r = +0.077, P = 0.0305) replicated alongside coding cis controls HOXA10 (+0.210, P = 6.9e-5), HOXA7 "
            f"(+0.138), HOXA5 (+0.137), and MEIS1 (+0.103), ruling out scRNA-seq sparsity as a blanket explanation for failure. "
            f"Most decisively, at Layer F6 (adult multi-cohort meta-Cox OS audit), 0 of 12 (0.0%) AML driver genes predicted "
            f"OS via their own mRNA abundance within their respective mutated or rearranged subtypes (NPM1, n = 409, HR = 1.026, "
            f"P = 0.698; TP53, n = 82, HR = 0.881, P = 0.271; MYH11, n = 40, HR = 0.913, P = 0.743; CBFB, n = 83, HR = 1.370, "
            f"P = 0.110; RUNX1T1, n = 92, HR = 1.367, P = 0.160; RUNX1, n = 34, HR = 1.159, P = 0.646; FLT3, n = 218, HR = 1.029, "
            f"P = 0.760; DNMT3A, n = 227, HR = 1.043, P = 0.619; IDH1, n = 73, HR = 1.137, P = 0.399; IDH2, n = 114, HR = 1.031, "
            f"P = 0.791; KMT2A-r HOXA9, n = 49, HR = 0.910, P = 0.650; MEIS1, n = 49, HR = 0.783, P = 0.204; Fig. 1c and Table 1). "
            f"Thus, the downstream link required by linear driver-mRNA mediation models (driver mRNA -> OS) fails across all 12 targets."
        ),

        ("SUBHEAD", "Master transcriptional programs, cell-of-origin pollution, and genomic structure explain the bulk-to-single-cell collapse"),
        (
            f"Direct comparison of bulk meta-correlations against single-cell within-state metacell correlations exposed three "
            f"mechanistic confounders driving bulk false positives (Fig. 2a-c and Supplementary Table S4). First, high-PGPI "
            f"bulk trans hitchhikers such as CKMT2-AS1, HCG18, NNT-AS1, MCM3AP-AS1, and PROSER2-AS1 (which achieved raw bulk "
            f"meta-rho = +0.609 with RUNX1T1 in t(8;21)) collapsed to near-zero within-state correlations in malignant blasts "
            f"(e.g., PROSER2-AS1 single-cell median r = +0.042, P = 0.26; Fig. 2a). Second, in NPM1-mutated AML, the strongest "
            f"bulk positive correlates of NPM1—GAS5 (raw meta-rho = +0.832; BeatAML +0.809), ZFAS1 (+0.723), SNHG8 (+0.714), "
            f"SNHG6 (+0.692), KTN1-AS1 (+0.688), SNHG16 (+0.677), DANCR (+0.658), SNHG3 (+0.616), and SNHG1 (+0.608)—are "
            f"5'-terminal oligopyrimidine (5'-TOP) snoRNA-host genes co-transcribed with ribosomal proteins {C('Meyuhas2015_5TOP')}. "
            f"Conditioning on HALLMARK_MYC_TARGETS_V1 and SIG_Ribosome_Nucleolar at Layer F4 completely eliminated DANCR "
            f"(+0.658 -> -0.121) and KTN1-AS1 (+0.688 -> +0.107), collapsed SNHG1/3/6/8 to 0.13-0.29, and halved GAS5 and ZFAS1 "
            f"(Fig. 2b and Supplementary Table S4). Although six 5'-TOP lncRNAs retained modest within-state single-cell "
            f"co-variation with NPM1 (r = +0.18 to +0.27; Table 1), this reflects residual nucleolar co-transcription rather "
            f"than directional regulation."
        ),
        (
            f"Third, genomic structural variation and normal immune-cell contamination severely distorted bulk correlations "
            f"(Fig. 2c). In TP53-mutated AML, truncating/splice nonsense-mediated decay (NMD) mutations and del(17p) reduced "
            f"TP53 mRNA abundance approximately two-fold relative to missense mutations (log2 expression 4.0-4.7 vs 5.76), "
            f"inflating spurious correlations with differentiation-linked transcripts {C('RodriguezMeira2023_NG')}. Single-cell "
            f"malignant-versus-normal compartment deconvolution further demonstrated that LINC-PINT—frequently cited as a direct "
            f"p53-activated lncRNA—was expressed 3.1-fold higher in normal marrow immune cells than in TP53-mutant blasts "
            f"(log2FC = -1.63; Fig. 2c). Strikingly, single-cell deconvolution also resolved the apparent bulk link between "
            f"LINC00649 underexpression, HOXA activation, and poor AML prognosis previously reported by our group {C('Guo2020_LINC00649')}: "
            f"in NPM1-mutated AML, LINC00649 was 3.8-fold enriched in normal immune cells relative to malignant blasts "
            f"(14.5 vs 3.8 CPM, log2FC = -1.81) and showed zero correlation with HOXA9 inside KMT2A-r blasts (r = -0.030, P = 0.507; "
            f"Fig. 2c). Conversely, in t(8;21) RUNX1-RUNX1T1 AML, LINC00649—which resides at cytoband 21q22.11 directly "
            f"adjacent to RUNX1—was genuinely enriched in malignant blasts (28.6 CPM, log2FC = +0.48) and validated within-state "
            f"against RUNX1T1 (r = +0.176, P = 0.0091), illustrating a rare, subtype-restricted cis 21q22 chromatin co-activation "
            f"rather than a pan-AML trans-repressive axis."
        ),

        ("SUBHEAD", "Seven bidirectional perturbation studies resolve reverse causality, cis specificity, and trans nullity"),
        (
            f"Because even within-state single-cell correlations cannot distinguish forward causality (ncRNA -> driver mRNA), "
            f"reverse causality (driver oncoprotein -> ncRNA), and shared upstream transcription, we compiled a 7-study "
            f"bidirectional perturbation RNA-seq benchmark encompassing 17 experimental contrasts (Fig. 3a-c and Supplementary "
            f"Table S5). Three acute oncogenic-driver loss-of-function datasets directly tested reverse causality. In Kasumi-1 "
            f"t(8;21) cells undergoing acute RUNX1-RUNX1T1 dTAG protein degradation (GSE153264 {C('Stengel2021_MolCell')}), "
            f"canonical direct target MYC dropped within 2 h (log2FC = -0.789, q = 0.0041) and 4 h (-0.622, q = 0.0015). "
            f"Simultaneously, bulk top-ranked candidate PROSER2-AS1 plummeted within 4 h (log2FC = -0.595, q = 0.0061), 8 h "
            f"(-0.929, q = 0.0013), and 24 h (-0.703, q = 0.0013), proving that PROSER2-AS1 is a direct downstream target of "
            f"the fusion oncoprotein rather than its upstream regulator (Fig. 3a,c). By contrast, single-cell Tier-A t(8;21) "
            f"survivors FTX, ENTPD1-AS1, and KCNQ1OT1 remained unchanged across 2-24 h of fusion degradation (all q > 0.76)."
        ),
        (
            f"Similarly, in OCI-AML3 NPM1-mutated cells subjected to acute NPM1c dTAG degradation (GSE196477 {C('Uckelmann2023_NPM1c')}; "
            f"corroborating chromatin-hub hijacking by mutant NPM1 {C('Wang2023_NPM1c', 'Brunetti2018_NPM1c')}), 3 h of NPM1c "
            f"depletion immediately extinguished the entire cis HOXA coding and non-coding locus—HOXA11 (-1.829, padj = 3.9e-188), "
            f"HOXA13 (-1.716, padj = 8.7e-281), HOXA9 (-1.708, padj = 2.1e-234), HOXA10 (-1.407, padj = 1.3e-180), HOXA10-AS "
            f"(-1.307, padj = 7.1e-124), HOTTIP (-0.877, padj = 6.7e-39), and MEIS1 (-0.856, padj = 1.8e-32)—an acute response "
            f"fully replicated by 6 h nuclear export inhibition with Selinexor (HOXA10-AS -0.686, HOTTIP -1.040; Fig. 3a). "
            f"Crucially, NEAT1, BCL2, CD14, and LYZ were completely unchanged at 3 h (padj = 1.0), but at 24 h post-degradation "
            f"the onset of myeloid differentiation (LYZ +1.504, MPO +1.413, CD14 +0.807) and cell-cycle arrest (CDKN1A +0.401) "
            f"co-induced both NEAT1 (+0.620, padj = 8.91e-4) and BCL2 (+0.579, padj = 2.22e-62), while GAS5 (+0.133) rose "
            f"slightly rather than tracking HOXA shutdown (Fig. 3a,c). In MOLM13 KMT2A-AF9 cells treated with the Menin inhibitor "
            f"VTP50469 (GSE127506 {C('Krivtsov2019_Menin')}), MEIS1 (-2.500 at day 2; -3.052 at day 7, P = 0.0071) and HOXA10 "
            f"(-0.221, P = 0.036) were suppressed alongside HOTTIP (-1.003 at day 2), whereas differentiation-associated HOTAIRM1 "
            f"increased (+0.71, P = 0.016)."
        ),
        (
            f"We next contrasted four forward ncRNA perturbation datasets to establish assay sensitivity and test forward "
            f"trans causality (Fig. 3b,c and Supplementary Table S5). As a forward cis positive control in MOLM13 AML cells "
            f"(GSE114981 {C('Luo2019_HOTTIP')}), CRISPR knockout of HOTTIP (-2.67, P = 9.9e-4) robustly decreased adjacent "
            f"cis targets HOXA11 (-1.86, P = 0.016) and HOXA13 (-1.01, P = 0.0028), whereas CRISPRa activation (HOTTIP-VP160) "
            f"bidirectionally induced HOXA11 (+2.68, P = 0.0068) and HOXA13 (+0.65) without perturbing trans drivers CBFB "
            f"(-0.04) or MEIS1 (-0.16). By stark contrast, 70% Gapmer antisense oligonucleotide (ASO) knockdown of NEAT1 "
            f"(GSE309556, log2FC = -1.668, P = 0.0019) produced zero transcriptional change in NPM1 (-0.085, P = 0.628), "
            f"GAS5 (+0.005, P = 0.923), BCL2 (-0.011, P = 0.982), MCL1 (-0.080, P = 0.557), MYC (+0.049), TP53 (+0.175), "
            f"RUNX1 (-0.046), or CBFB (-0.102) (Fig. 3b). Likewise, siRNA knockdown of GAS5 (GSE129624) exerted zero effect "
            f"on NPM1 (+0.101, padj = 1.0), MYC (-0.106), TP53 (-0.217), or CBFB (-0.113), and HOXA-AS3 siRNA knockdown "
            f"(GSE168444) mildly attenuated local HOTTIP (-0.721, P = 0.018) without altering trans AML drivers (Supplementary "
            f"Table S5). Together, these bidirectional perturbation experiments falsify forward NEAT1 -> NPM1 and GAS5 -> NPM1 "
            f"trans regulation while confirming cis chromatin regulation and oncogenic reverse causality."
        ),

        ("SUBHEAD", "Ex vivo Venetoclax state confounding and real-world VEN+HMA therapy-context reversal of NEAT1"),
        (
            f"Having falsified direct NEAT1 -> NPM1 regulation, we investigated what biological and clinical state the strong "
            f"single-cell anti-correlation between NEAT1 and NPM1/GAS5 actually encodes. Across 43 NPM1-mutated patients "
            f"(122,032 malignant blasts) in Zeng et al. 2025 {C('Zeng2025_BoneMarrowMap')}, NEAT1 and NPM1/GAS5 mapped cleanly "
            f"onto opposing developmental and cell-cycle poles: along the differentiation continuum from primitive progenitors "
            f"(HSC_MPP/LMPP/GMP) to mature monocytic blasts (ProMono/Monocyte), NEAT1 rose from 2.07 in GMP to 3.62 in Monocyte "
            f"blasts, whereas NPM1 dropped from 2.64 to 1.13 and GAS5 fell from 2.26 to 0.74 (Fig. 4a). Crucially, even within "
            f"every fixed differentiation state, NEAT1 negatively tracked the leukemic stem/progenitor cell-cycle program "
            f"(LSPC_Cycle, r = -0.20 to -0.31), whereas NPM1 tracked active proliferation (r = +0.34 to +0.46). Thus, NEAT1—an "
            f"essential architectural scaffold of nuclear paraspeckles induced by p53 and replication stress "
            f"{C('Clemson2009_NEAT1', 'Adriaens2016_NEAT1p53')}—marks a quiescent, stress-primed, differentiated blast axis "
            f"orthogonal to nucleolar ribosome biogenesis."
        ),
        (
            f"This cellular-state confounding directly impacts pharmacogenomic biomarker discovery. In BeatAML 2.0 NPM1-mutated "
            f"patients assayed ex vivo for Venetoclax area under the dose-response curve (AUC, n = 95 {C('Bottomly2022_BeatAML2')}), "
            f"unadjusted analyses nominated GAS5 (Spearman rho = -0.658, P = 4.31e-13), NPM1 (-0.637, P = 4.06e-12), SNHG6 "
            f"(-0.522, P = 5.79e-8), ZFAS1 (-0.485, P = 6.37e-7), and SNHG8 (-0.451, P = 4.43e-6) as apparent predictors of "
            f"Venetoclax sensitivity (Fig. 4b and Supplementary Table S8). However, mature myeloid/monocytic differentiation "
            f"(SIG_Myeloid_Mature)—a known driver of ex vivo Venetoclax resistance {C('Pei2020_MonocyticVEN', 'Kuusanmaki2023_Blood')}—"
            f"correlated with Venetoclax AUC at rho = +0.857 (P = 1.82e-28), replicating in the independent FIMM_AML ex vivo "
            f"drug screen (n = 98-132 {C('Malani2022_FIMM')}; Monocytic_Score vs Venetoclax sDSS rho = -0.484 and Navitoclax "
            f"rho = -0.644; Supplementary Table S8). Upon partial-correlation adjustment for SIG_Myeloid_Mature, GAS5 (partial "
            f"rho = +0.057, P = 0.585), NPM1 (+0.016, P = 0.876), SNHG6 (+0.008, P = 0.942), ZFAS1 (+0.184, P = 0.074), and "
            f"SNHG8 (+0.145, P = 0.160) all evaporated completely, leaving solely the direct pharmacological target BCL2 "
            f"(partial rho = -0.227, P = 0.0268; Fig. 4b and Supplementary Table S8)."
        ),
        (
            f"Prompted by our observation that NPM1c degradation co-induces NEAT1 and BCL2 (Fig. 3a), we next contrasted the "
            f"prognostic behavior of NEAT1 between intensive chemotherapy-era adult AML cohorts and a real-world clinical "
            f"Venetoclax plus HMA (VEN+HMA) cohort {C('DiNardo2020_VIALEA', 'Vanttinen2026_VENHMA')} (Finland_VENHMA, n = 74, "
            f"50 deaths; full lncRNA expression quantified directly from raw Salmon gene-level TPMs). Under intensive "
            f"chemotherapy, higher NEAT1 predicted significantly worse OS across three full-transcriptome adult NPM1-mutated "
            f"RNA-seq cohorts (n = 270, 148 deaths, meta-HR = 1.219, 95% CI 1.043-1.425, P = 0.0128; 4-cohort adult meta-HR "
            f"including GSE6891 = 1.122, P = 0.0753; Fig. 4c and Supplementary Table S7). Strikingly, under real-world VEN+HMA "
            f"therapy, NEAT1 underwent a complete prognostic reversal: high NEAT1 predicted superior clinical remission "
            f"(responders vs refractory, AUC = 0.742, Mann-Whitney P = 0.0045, outperforming BCL2 at AUC = 0.718, P = 0.0105; "
            f"within NPM1-mutated VEN+HMA patients, 12 responders vs 3 refractory separated with AUC = 1.00, P = 0.0044) and "
            f"markedly prolonged OS (per 1-SD NEAT1, HR = 0.481, 95% CI 0.352-0.658, Cox P = 4.80e-6; median-split log-rank "
            f"P = 6.53e-5; corroborated by MALAT1, HR = 0.596, P = 0.0012, whereas NPM1 mRNA was null at HR = 1.099, P = 0.508; "
            f"Fig. 4c,d and Supplementary Table S6)."
        ),
        (
            f"To eliminate technical or genomic confounding in Finland_VENHMA—where IDH2-mutated cases exhibited higher baseline "
            f"NEAT1 (P = 5.5e-5)—we performed a comprehensive 16-model multivariate and stratified Cox audit (Fig. 4d and "
            f"Supplementary Table S6). The protective association of NEAT1 strengthened after adjusting for RNASeq_Batch "
            f"(HR = 0.449, P = 4.65e-6) and magnetic cell enrichment (CD34+/CD117+, HR = 0.433, P = 3.27e-6), and remained "
            f"highly significant after joint adjustment for batch, cell sorting, IDH2, TP53, NPM1, and complex karyotype "
            f"(HR = 0.462, P = 2.80e-4), additional adjustment for BCL2, MCL1, Monocytic_Score, and NPM1 mRNA (HR = 0.454, "
            f"95% CI 0.287-0.715, P = 6.74e-4), and further adjustment for bone-marrow blast percentage (n = 71, HR = 0.447, "
            f"P = 1.14e-4). Importantly, NEAT1 stratified OS independently inside every single subgroup: IDH2-wild-type only "
            f"(n = 49, batch/TP53-adjusted HR = 0.519, P = 0.0033; clinical response OR = 2.624, P = 0.0303), IDH2-mutated "
            f"only (n = 25, HR = 0.419, P = 0.0104), NPM1-mutated only (n = 15, HR = 0.283, P = 0.0261), TP53-wild-type "
            f"(HR = 0.497, P = 8.20e-4), RNASeq Batch 1 alone (HR = 0.480, P = 0.0022), Batch 2 alone (HR = 0.413, P = 6.32e-4), "
            f"and exclusively clinically treated patients excluding 6 ex vivo-resistant cases (n = 68, fully adjusted HR = 0.487, "
            f"P = 9.00e-4; Fig. 4d and Supplementary Table S6)."
        ),

        ("SUBHEAD", "A replicated, multi-drug-resistant HOXA10-AS+ subgroup drives adult CBFB-MYH11 heterogeneity independently of fusion abundance"),
        (
            f"We next addressed whether ncRNAs explain internal clinical heterogeneity within adult CBF-AML across six "
            f"non-overlapping cohorts totaling 83 adult CBFB-MYH11 [inv(16)] and 92 adult RUNX1-RUNX1T1 [t(8;21)] patients "
            f"(Fig. 5a and Supplementary Table S7). Consistent with Layer F6, none of the fusion-partner mRNAs predicted OS "
            f"(MYH11 HR = 0.913, P = 0.743; CBFB HR = 1.370, P = 0.110; RUNX1T1 HR = 1.367, P = 0.160; RUNX1 HR = 1.159, "
            f"P = 0.646). Instead, within adult CBFB-MYH11 AML, the cis 7p15 lncRNA HOXA10-AS emerged as the single strongest "
            f"adverse prognostic biomarker across all tested features, replicating cleanly in both BeatAML 2.0 (n = 40, 12 deaths; "
            f"HR = 2.277, P = 9.95e-4) and GSE6891 (n = 33, 13 deaths; HR = 1.768, P = 0.0069; combined adult meta-HR = 1.964, "
            f"95% CI 1.432-2.694, P = 2.82e-5, FDR = 4.79e-4; Fig. 5a,b and Supplementary Table S7). Concordant adverse "
            f"directionality was shared by HALLMARK_PI3K_AKT_MTOR_SIGNALING (n = 83, HR = 1.669, P = 0.0173, 3/3 cohorts), "
            f"FGD5-AS1 (HR = 1.612, P = 0.0125, 3/3 cohorts), HOXA9 (HR = 1.471, P = 0.0477), and PROGENy_TGFb (HR = 1.440, "
            f"P = 0.0572). In adult RUNX1-RUNX1T1 AML, HOTTIP reached nominal adverse significance across all four testable "
            f"cohorts (n = 62, 25 deaths, meta-HR = 1.590, P = 0.0178, 4/4 concordant; Fig. 5a)."
        ),
        (
            f"Crucially, HOXA10-AS expression in BeatAML 2.0 CBFB-MYH11 patients (n = 41) tracked a primitive LSC/HOXA-PI3K "
            f"state (HOXA9 rho = +0.940; HOXA10 +0.910; SIG_LSC_Primitive +0.730, P = 6.0e-8; PI3K-AKT-mTOR +0.315, P = 0.045; "
            f"TGFb +0.327, P = 0.037) while remaining completely orthogonal to secondary signaling mutations known to affect "
            f"CBF-AML prognosis {C('Paschka2006_CBF_KIT')}, including KIT (P = 0.768), NRAS (P = 0.969), KRAS (P = 0.802), "
            f"and FLT3 (P = 0.756). Multivariate Cox models confirmed full clinical and molecular independence in both cohorts: "
            f"in BeatAML 2.0, HOXA10-AS survived adjustment for age (HR = 1.904, P = 0.0226), age plus sex and relapse status "
            f"(HR = 2.449, P = 0.0082), KIT/RAS co-mutations (HR = 2.510, P = 9.67e-4), MYH11/CBFB expression (HR = 2.519, "
            f"P = 0.0010), LSC primitive score (HR = 3.718, P = 0.0027), PI3K-mTOR signaling (HR = 2.347, P = 0.0016), and the "
            f"full combined model (age + KIT + MYH11 + CBFB: HR = 3.054, 95% CI 1.552-6.009, P = 0.0012; Supplementary Table S7). "
            f"In independent GSE6891, HOXA10-AS remained independently prognostic after adjusting for age (HR = 1.768, P = 0.0105), "
            f"CBFB (HR = 1.998, P = 0.0035), and notably adjacent coding gene HOXA9 (HR = 1.749, 95% CI 1.157-2.644, P = 0.0081; "
            f"Supplementary Table S7). Single-cell CBFB-MYH11 dissection confirmed that this transcriptional module is confined "
            f"to a discrete subset of inv(16) patients whose primitive HSC_MPP/LMPP/EoBasoMast blasts co-activate HOXA10-AS, "
            f"HOXA9, and MEIS1, whereas other inv(16) cases remain transcriptionally silent."
        ),
        (
            f"Functional ex vivo inhibitor profiling in BeatAML 2.0 CBFB-MYH11 patients (n = 31 {C('Bottomly2022_BeatAML2')}) "
            f"revealed a striking pharmacological correlate of poor survival: high HOXA10-AS conferred broad, statistically "
            f"significant resistance (higher AUC) across 11 small-molecule mitotic and kinase inhibitors passing FDR < 0.05 "
            f"(all FDR = 0.024-0.031; Fig. 5c and Supplementary Table S8), led by the PLK1 inhibitor Volasertib (rho = +0.650, "
            f"FDR = 0.024), SYK inhibitor Entospletinib (+0.637, FDR = 0.031), Aurora kinase inhibitors Tozasertib (+0.604, "
            f"FDR = 0.024) and Alisertib (+0.542, FDR = 0.031), PI3K inhibitors TG100-115 (+0.603, FDR = 0.024) and Idelalisib "
            f"(+0.562, FDR = 0.027), IGF1R inhibitor NVP-ADW742 (+0.590, FDR = 0.024), JAK inhibitor CYT387 (+0.579, FDR = 0.024), "
            f"IKKbeta inhibitor MLN120B (+0.576, FDR = 0.024), and MET inhibitors SGX-523 (+0.545, FDR = 0.031) and "
            f"JNJ-38877605 (+0.526, FDR = 0.031). In contrast to CBFB-MYH11 (0/19 single-cell driver survivors), single-cell "
            f"RUNX1-RUNX1T1 dissection across 7 patients (17,785 blasts) identified five Tier-A within-state lncRNAs—FTX "
            f"(RUNX1 r = +0.209, P = 0.0018; RUNX1T1 r = +0.243, P = 0.0038), MIR181A1HG (+0.154/+0.243), cis 21q22 LINC00649 "
            f"(+0.176, P = 0.0091), ENTPD1-AS1 (+0.153), and KCNQ1OT1 (+0.123)—which co-peaked with RUNX1/RUNX1T1 in primitive "
            f"HSC_MPP/LMPP/EoBasoMast progenitors before declining in monocytes and erythroid cells (Fig. 5d and Supplementary "
            f"Table S4), cleanly distinguishing fusion-independent chromatin co-expression from the acute reverse-causal target "
            f"PROSER2-AS1."
        ),

        ("SUBHEAD", "Independent CITE-seq, single-cell NPM1 genotyping, and Layer F7 quantitative proteomics validate state coupling and post-transcriptional decoupling"),
        (
            f"To confirm that neither our confounding firewall nor our translational conclusions depended on a single "
            f"single-cell atlas or mRNA-only proxies, we performed two orthogonal multi-modal validations (Fig. 6a-d and "
            f"Supplementary Tables S9-S10). First, we analyzed the independent AML StateSpace 2025 CITE-seq cohort "
            f"(Lilljebjorn et al., 2025 {C('AML_StateSpace_2025')}), comprising 12 NPM1-mutated patients (44,891 malignant "
            f"cells, zero patient overlap with Zeng et al. 2025) with simultaneous transcriptome, 14-antibody surface proteome "
            f"(ADT), and direct single-cell NPM1 mutation genotyping. Within-patient, within-state correlations across 54 "
            f"patient-state units precisely replicated our firewall hierarchy (Fig. 6a and Supplementary Table S9): NEAT1 "
            f"(median r = -0.203, P = 6.05e-7; negative in 88.9% of units) and MALAT1 (-0.185, P = 3.24e-8) strongly opposed "
            f"NPM1, whereas 5'-TOP/ribosomal genes ZFAS1 (+0.141, P = 6.01e-5), SNHG8 (+0.145, P = 0.0030), RPS6 (+0.263, "
            f"P = 2.98e-9), and RPL5 (+0.335, P = 4.53e-9) positively co-varied with NPM1; meanwhile, high-PGPI bulk "
            f"hitchhikers CKMT2-AS1 (P = 0.484), HCG18 (P = 0.284), NNT-AS1 (P = 0.573), and MCM3AP-AS1 (P = 0.603) again "
            f"collapsed completely to null."
        ),
        (
            f"Direct single-cell NPM1 mutation genotyping within the same bone-marrow aspirates (NPM1_Mut vs NPM1_WT cells "
            f"across 12 paired patients) provided genetic proof of cell-of-origin localization (Fig. 6b and Supplementary "
            f"Table S9): HOXA10-AS (mean 0.199 vs 0.079, paired Wilcoxon P = 4.88e-4; malignant-vs-immune log2FC = +3.74), "
            f"HOXA9 (0.835 vs 0.302, P = 4.88e-4), NPM1 (P = 4.88e-4), ZFAS1 (P = 4.88e-4), and SNHG8 (P = 4.88e-4) were "
            f"strictly enriched inside genetically confirmed NPM1_Mut leukemic clones. In sharp contrast, LINC00649 was "
            f"approximately 10-fold higher in genetically wild-type NPM1_WT marrow cells than in paired NPM1_Mut blasts "
            f"(0.029 vs 0.003, paired P = 0.0122; malignant-vs-immune log2FC = -1.99), tracking T-cell marker CD3D "
            f"(log2FC = -8.45) and definitively resolving the bulk immune-infiltration confounding underlying Guo et al. 2020 "
            f"{C('Guo2020_LINC00649')}. Simultaneous CITE-seq surface proteomics confirmed exact mirror-image protein polarity "
            f"within malignant blasts (Fig. 6c and Supplementary Table S9): primitive receptor CD117 (c-KIT) positively tracked "
            f"NPM1 (median r = +0.350, P = 0.0078), ZFAS1 (+0.235, P = 0.0039), SNHG8 (+0.171, P = 0.0117), and BCL2 (+0.111, "
            f"P = 0.0039) while negatively tracking NEAT1 (-0.227, P = 0.0078); conversely, mature myeloid stress receptor C3AR "
            f"positively tracked NEAT1 (+0.234, P = 0.0156) and MCL1 (+0.109, P = 0.0156) while opposing NPM1 (-0.276, "
            f"P = 0.0156), HOXA9 (-0.180, P = 0.0234), and ZFAS1 (-0.175, P = 0.0156). Consistently, mapping the NPM1 Class I "
            f"(primitive) versus Class II (monocytic/immune-evasive) signature {C('AML_StateSpace_2025')} onto bulk BeatAML 2.0 "
            f"NPM1-mutated patients (n = 42 vs 60) confirmed significantly elevated NEAT1 in Class II (+0.34, P = 0.026) versus "
            f"elevated HOXA9 (P = 4.56e-4), MEIS1 (P = 4.71e-5), MALAT1 (P = 0.0036), and LINC00649 (P = 0.0019) in Class I "
            f"(Supplementary Table S9)."
        ),
        (
            f"Finally, we added Layer F7 (quantitative proteome decoupling) by pairing Broad CCLE 2019 full-ncRNA RNA-seq "
            f"{C('Ghandi2019_CCLE')} with Gygi Lab quantitative TMT mass-spectrometry proteomics {C('Nusinow2020_CCLEProt')} "
            f"across 371 pan-cancer, 40 hematopoietic, and 14 myeloid/AML cell lines (Fig. 6d and Supplementary Table S10). "
            f"Consistent with stoichiometric complex buffering {C('Liu2016_ProteomeBuffer', 'Jayavelu2022_CancerCell')}, "
            f"mRNA-to-protein coupling was weak or absent for NPM1 (hematopoietic rho = 0.303, P = 0.058; pan-cancer rho = 0.328), "
            f"TP53 (hematopoietic rho = 0.319), MYH11 (rho = 0.053), RPS6 (rho = 0.022), and RPL5 (pan-cancer rho = 0.085), "
            f"in contrast to strongly coupled controls RUNX1 (hematopoietic rho = 0.786, P = 1.8e-9), FLT3 (rho = 0.901), and "
            f"IDH2 (rho = 0.795). Consequently, almost all bulk or single-cell ncRNA-to-driver-mRNA associations evaporated at "
            f"the quantitative driver protein level (Fig. 6d and Supplementary Table S10): GAS5 -> NPM1 dropped from hematopoietic "
            f"mRNA rho = +0.298 to protein rho = +0.031 (P = 0.850; attenuation delta = 0.267); SNHG6 -> NPM1 fell from pan-cancer "
            f"mRNA +0.194 to protein +0.008 (P = 0.883); GAS5 -> RPL5 fell from +0.445 to +0.080 (P = 0.123); FGD5-AS1 -> CBFB "
            f"fell from +0.246 to -0.006 (P = 0.908); HCG18 -> CBFB fell from +0.225 to +0.075 (P = 0.149); LINC-PINT -> TP53 "
            f"fell from -0.224 to -0.075 (P = 0.152); and ENTPD1-AS1 -> TP53 fell from hematopoietic mRNA +0.295 to protein "
            f"+0.023 (P = 0.886). Notably, the sole driver target retaining direct ncRNA-to-protein coupling was RUNX1, where "
            f"t(8;21) single-cell Tier-A MIR181A1HG (hematopoietic mRNA +0.406 -> protein +0.556, P = 1.98e-4; pan-cancer "
            f"protein +0.212, P = 3.7e-5) and cis 21q22 LINC00649 (pan-cancer mRNA +0.147 -> protein +0.209, P = 4.8e-5) "
            f"maintained significant positive coupling to RUNX1 protein abundance (Fig. 6d)."
        ),
    ]),

    ("Discussion", [
        (
            f"Our multi-omics audit delivers both a methodological corrective for the non-coding RNA field and two clinically "
            f"grounded translational findings in AML. Across 12 AML driver targets spanning eight genetic archetypes, the "
            f"standard bulk bioinformatic pipeline—correlating lncRNAs with a driver mRNA, nominating co-expressed signaling "
            f"pathways, and linking the lncRNA to OS—fails at virtually every biological checkpoint. Even after removing "
            f"4,807 pseudogene cross-mapping artifacts and adjusting bulk profiles for differentiation, genomic lesions, and "
            f"MYC/ribosomal programs, more than 91% of remaining candidates collapse inside genetically matched, state-matched "
            f"malignant single cells; 100% (12/12) of driver mRNAs lack intrinsic prognostic power within their own subtypes; "
            f"quantitative TMT mass spectrometry reveals post-transcriptional decoupling at the protein layer; and bidirectional "
            f"perturbation experiments prove that prominent bulk hits represent either reverse-causal downstream targets "
            f"(PROSER2-AS1, HOXA10-AS/HOTTIP) or passive co-transcribed hitchhikers (NEAT1, GAS5, SNHG family) rather than "
            f"trans-acting upstream regulators of AML driver mRNAs."
        ),
        (
            f"As a practical standard for future ncRNA studies across hematologic and solid malignancies, we propose adopting "
            f"our Seven-Layer Confounding Firewall together with the Pan-Gene Promiscuity Index (PGPI). Computing PGPI requires "
            f"only a reference bulk cohort yet immediately flags promiscuous trans lncRNAs (PGPI > 15%-30%, such as CKMT2-AS1, "
            f"HCG18, NNT-AS1, MCM3AP-AS1, OIP5-AS1, and ENTPD1-AS1) that mirror global nuclear-retention, splicing, or library "
            f"structure factors and recur across hundreds of unrelated published ceRNA papers. Requiring a candidate specific "
            f"regulator to exhibit low PGPI (e.g., < 5%), within-state single-cell persistence, concordant protein-level "
            f"coupling, and directional perturbation support will prevent widespread false-positive claims and redirect "
            f"experimental effort toward genuine cis-regulatory loci (such as HOTTIP-HOXA11/13 and 21q22 LINC00649-RUNX1) and "
            f"bona fide cell-state biomarkers {C('Mattick2023_NRMCB', 'Luo2019_HOTTIP')}."
        ),
        (
            f"Our findings also demonstrate the value of transparent single-cell re-evaluation of prior bulk discoveries. "
            f"Previously, our group reported that low bulk LINC00649 expression predicts adverse AML OS and inversely tracks "
            f"HOXA expression {C('Guo2020_LINC00649')}. By applying direct single-cell NPM1 genotyping (Lilljebjorn et al. "
            f"2025 {C('AML_StateSpace_2025')}) and pan-subtype single-cell deconvolution {C('Zeng2025_BoneMarrowMap')}, we "
            f"now establish that in NPM1-mutated AML, LINC00649 is ~10-fold higher in normal NPM1_WT immune cells than in "
            f"malignant blasts—meaning bulk LINC00649 primarily reflects normal immune preservation and favorable cytogenetic "
            f"composition (specifically t(8;21) AML, where cis 21q22 LINC00649 genuinely co-activates with RUNX1 protein). "
            f"Reinterpreting LINC00649 through single-cell genetics illustrates how rigorous cell-of-origin deconvolution "
            f"sharpens, rather than diminishes, biological understanding."
        ),
        (
            f"Beyond methodological critique, removing the distorted lens of driver-mRNA mediation uncovers two major "
            f"translational insights rooted in cell-state biology. First, NEAT1 exemplifies therapy-context reversal of a "
            f"non-coding cell-state biomarker. Because intensive cytarabine/anthracycline chemotherapy depends on active "
            f"DNA replication, quiescent, paraspeckle-active, C3AR+/CD117- NEAT1-high blasts exhibit relative chemoresistance "
            f"and inferior OS under conventional chemotherapy {C('Adriaens2016_NEAT1p53')}. Under clinical VEN+HMA therapy "
            f"{C('DiNardo2020_VIALEA', 'Vanttinen2026_VENHMA')}, however, HMA-induced epigenetic/viral-mimicry stress "
            f"synergizes with BCL2 inhibition, and our NPM1c degron time-course demonstrates that entering the post-mitotic "
            f"NEAT1-high state simultaneously elevates BCL2 and CDKN1A. Crucially, NEAT1's strong protective effect in "
            f"Finland_VENHMA (HR = 0.481 univariate; HR = 0.454 fully adjusted across 16 models) operates independently of "
            f"IDH2 mutations, BCL2/MCL1 mRNA, and monocytic score—and highlights a critical pitfall of ex vivo short-term "
            f"monotherapy Venetoclax screens (BeatAML 2.0 and FIMM_AML), where rapid monocytic resistance masks in vivo "
            f"VEN+HMA synergy and inflates false associations for ribosomal lncRNAs such as GAS5 and ZFAS1."
        ),
        (
            f"Second, within CBF-AML, adult CBFB-MYH11 [inv(16)] patients are uniformly categorized as ELN 2022 favorable risk "
            f"{C('Dohner2022_ELN')}, yet roughly one-third still suffer relapse or death. We show that cis 7p15 HOXA10-AS "
            f"robustly identifies a high-risk adult inv(16) molecular subgroup across BeatAML 2.0 and GSE6891 (meta-HR = 1.964, "
            f"P = 2.82e-5, FDR = 4.79e-4), completely independent of age, KIT/NRAS/KRAS/FLT3 mutations, fusion-partner "
            f"expression, and even adjacent HOXA9. That this subgroup exhibits ex vivo cross-resistance to 11 FDR < 0.05 "
            f"mitotic (PLK1, Aurora) and signaling (SYK, PI3K, IGF1R, JAK, IKKbeta, MET) inhibitors provides a direct "
            f"functional explanation for treatment failure and nominates HOXA10-AS as a practical risk-stratification biomarker "
            f"for testing intensified or alternative targeted regimens (such as Menin- or apoptosis-based combinations) in "
            f"high-risk inv(16) AML."
        ),
        (
            f"Several limitations warrant consideration. First, our study is a comprehensive computational synthesis of public "
            f"multi-omics and perturbation datasets; prospective validation of NEAT1 in multicenter randomized VEN+HMA trials "
            f"and of HOXA10-AS in uniformly treated adult inv(16) cohorts will be required prior to clinical deployment. "
            f"Second, our Layer F7 quantitative proteome audit utilized paired CCLE cell lines (n = 371 pan-cancer, n = 40 "
            f"hematopoietic) because large primary AML proteogenomic cohorts with complete raw non-coding RNA quantification "
            f"remain scarce; future paired primary AML proteo-transcriptomic datasets retaining full lncRNA annotation will "
            f"further refine primary-blast protein coupling. Third, while HOTTIP, NEAT1, GAS5, and HOXA-AS3 perturbations "
            f"firmly anchored our causal benchmark, dedicated CRISPRi/dCas13 perturbation of HOXA10-AS inside inv(16) patient "
            f"models will be needed to determine whether HOXA10-AS directly drives the PI3K/LSC multi-drug-resistant state "
            f"or serves purely as an ultra-sensitive transcriptional readout of aberrant 7p15 chromatin activation. Nevertheless, "
            f"by unifying confounding control, single-cell CITE-seq/genotyping, TMT proteomics, bidirectional perturbations, "
            f"and real-world clinical cohorts, our work replaces fragile bulk ncRNA-driver narratives with a rigorous framework "
            f"for discovering genuinely actionable non-coding RNA biology in leukemia."
        ),
    ]),

    ("Methods", [
        ("SUBHEAD", "Bulk RNA-seq and microarray cohort harmonization"),
        (
            f"Four full-transcriptome bulk RNA-seq AML cohorts totaling 1,886 patients were harmonized from primary public "
            f"repositories without patient overlap (Supplementary Table S1): BeatAML 2.0 (n = 602, log2[CPM+1] with full "
            f"GENCODE non-coding RNA retention and matched ex vivo AUC drug sensitivity for n = 465 {C('Bottomly2022_BeatAML2')}), "
            f"GSE146173/AMLCG (n = 246 {C('Bamopoulos2020_AMLCG')}), TCGA-LAML (n = 151 {C('TCGA2013_LAML')}), and St. Jude "
            f"Pediatric AML 2024 (n = 887 {C('Umeda2024_StJude')}). To expand statistical power for adult survival validation "
            f"of CBF-AML and NPM1-mutated subtypes, three independent adult Affymetrix microarray cohorts totaling 1,083 "
            f"patients were processed—GSE6891 (n = 521, GPL570 {C('Verhaak2009_GSE6891')}) and GSE37642 (GPL96 n = 422 and "
            f"GPL570 n = 140 {C('Li2013_GSE37642')})—using exact probe-to-symbol disambiguation prioritizing unique, "
            f"highest-variance probesets for NEAT1, HOXA10-AS, HOTTIP, FTX, RUNX1, RUNX1T1, CBFB, and MYH11. GSE10358 was "
            f"explicitly excluded because 197 of its 304 samples overlap TCGA-LAML. Pathway and cell-state scores were "
            f"computed per cohort via z-scored single-sample gene-set means covering MSigDB Hallmarks (MYC_TARGETS_V1, "
            f"E2F_TARGETS, PI3K_AKT_MTOR_SIGNALING, APOPTOSIS {C('Liberzon2015_Hallmark')}), PROGENy signaling footprints "
            f"(MAPK, TGFb, PI3K, p53, NFkB {C('Schubert2018_PROGENy')}), SIG_LSC_Primitive, SIG_Myeloid_Mature, "
            f"SIG_Ribosome_Nucleolar, and SIG_HOXA_MEIS1."
        ),

        ("SUBHEAD", "Seven-Layer Confounding Firewall and Pan-Gene Promiscuity Index (PGPI)"),
        (
            f"Each of the 12 AML driver targets was audited strictly inside its mutated or rearranged patient subset across "
            f"seven sequential layers: (F1) Exclusion of pseudogenes (GENCODE pseudogene biotypes and *P\\d+ cross-mapping "
            f"homologs), quantifying removed artifacts at BeatAML 2.0 |rho| >= 0.4; (F2) Cross-cohort random/fixed-effects "
            f"Fisher-z meta-analysis of raw Spearman correlations across 3-4 full-ncRNA RNA-seq cohorts (Benjamini-Hochberg "
            f"meta-FDR < 0.05 and |meta-rho| >= 0.25), accompanied by Pan-Gene Promiscuity Index (PGPI) computation defined as "
            f"the percentage of all 15,886 protein-coding genes in BeatAML 2.0 (n = 602) exhibiting |Spearman rho| >= 0.4 "
            f"with the candidate ncRNA; (F3) Partial-correlation meta-analysis conditioning on differentiation scores "
            f"(SIG_LSC_Primitive, SIG_Myeloid_Mature), immune/purity proxies, and subtype-specific genomic covariates "
            f"(e.g., TP53 truncating/NMD vs missense class and del(17p) copy-number status); (F4) Master-program partial-"
            f"correlation meta-analysis additionally conditioning on HALLMARK_MYC_TARGETS_V1, HALLMARK_E2F_TARGETS, and "
            f"SIG_Ribosome_Nucleolar (retaining meta-FDR < 0.05 and concordant sign); (F5) Single-cell within-patient, "
            f"within-state metacell validation in malignant blasts; (F6) Adult multi-cohort Cox OS meta-analysis of the "
            f"driver gene's own mRNA abundance within its mutated/rearranged subtype; and (F7) Quantitative mass-spectrometry "
            f"proteome coupling audit comparing ncRNA-to-mRNA versus ncRNA-to-protein correlations."
        ),

        ("SUBHEAD", "Single-cell atlas validation, CITE-seq ADT proteomics, and single-cell NPM1 genotyping"),
        (
            f"Discovery single-cell auditing utilized nine core Seurat cohorts from the Zeng et al. 2025 BoneMarrowMap AML "
            f"atlas {C('Zeng2025_BoneMarrowMap')} encompassing 306,230 malignant blasts plus paired normal immune cells "
            f"(NPM1-mut n = 43 patients, TP53-mut n = 18, FLT3-ITD n = 15, IDH2-mut n = 15, DNMT3A-mut n = 14, KMT2A-r n = 13, "
            f"t(8;21) n = 7, inv(16) n = 4, IDH1-mut n = 4). To eliminate zero-inflation sparsity and inter-patient or "
            f"inter-state confounding, malignant cells within each patient and BoneMarrowMap differentiation state were "
            f"aggregated into rank-matched metacells (minimum 20 cells per unit) and evaluated by Spearman correlation "
            f"(supplemented by library-size-adjusted single-cell Pearson correlations), aggregating patient-state units via "
            f"two-sided Wilcoxon signed-rank tests against zero (F5 survival criteria: concordant sign with F4, Wilcoxon "
            f"P < 0.05, and |median metacell r| >= 0.05). Cell-of-origin enrichment compared pseudobulk CPM between malignant "
            f"blasts and paired normal marrow immune cells. Independent replication leveraged the AML StateSpace 2025 "
            f"CITE-seq dataset {C('AML_StateSpace_2025')} (12 independent NPM1-mutated patients, 44,891 malignant cells, "
            f"54 patient-state units), quantifying within-state RNA metacell correlations, paired Wilcoxon comparisons between "
            f"genetically confirmed NPM1_Mut and NPM1_WT cells within the same patient marrow (n = 12 paired patients), and "
            f"within-patient correlations between lncRNA/driver transcripts and 14 CLR-normalized surface ADT proteins "
            f"(CD117, C3AR, CD33, CD123, CD34, CD38, CD45RA, CD45RO, CD47, CD70, CD90, CD366, IL1RAP, SLAMF6). Bulk NPM1 "
            f"Class I versus Class II subtype assignments in BeatAML 2.0 (n = 102) and TCGA-LAML (n = 23) followed the "
            f"published StateSpace signature centroids."
        ),

        ("SUBHEAD", "Layer F7 quantitative TMT proteomics and bidirectional perturbation benchmarks"),
        (
            f"For Layer F7, Broad CCLE 2019 full-transcriptome RNA-seq TPM profiles {C('Ghandi2019_CCLE')} were paired by "
            f"stripped DepMap cell-line identifiers with Gygi Lab normalized quantitative TMT mass-spectrometry protein "
            f"abundances {C('Nusinow2020_CCLEProt')}, yielding n = 371 pan-cancer, n = 40 hematopoietic, and n = 14 myeloid/AML "
            f"paired cell lines. Spearman correlations were computed for self driver mRNA versus driver protein and for "
            f"sentinel ncRNAs against both driver mRNA and driver protein, quantifying attenuation delta as "
            f"|rho(ncRNA, mRNA)| - |rho(ncRNA, protein)|. For causal benchmarking, seven independent GEO perturbation RNA-seq "
            f"datasets (GSE153264 {C('Stengel2021_MolCell')}, GSE196477 {C('Uckelmann2023_NPM1c')}, GSE127506 "
            f"{C('Krivtsov2019_Menin')}, GSE114981 {C('Luo2019_HOTTIP')}, GSE309556, GSE129624, and GSE168444) were "
            f"processed from official author-deposited expression matrices or differential expression tables across all 17 "
            f"contrasts and harmonized to official HGNC gene symbols across the 35-gene benchmark panel (Supplementary Table S5)."
        ),

        ("SUBHEAD", "Ex vivo drug response confounding, real-world VEN+HMA survival, and adult CBF-AML meta-Cox models"),
        (
            f"Ex vivo drug associations in BeatAML 2.0 (AUC; lower AUC indicates higher sensitivity; NPM1-mut n = 95, "
            f"CBFB-MYH11 n = 31 {C('Bottomly2022_BeatAML2')}) and FIMM_AML (sDSS; higher sDSS indicates higher sensitivity; "
            f"n = 98-132 {C('Malani2022_FIMM')}) were assessed via two-sided Spearman correlation with Benjamini-Hochberg FDR "
            f"correction. State-adjusted Venetoclax associations in BeatAML 2.0 NPM1-mutated AML used rank-based partial "
            f"Spearman correlation conditioning on SIG_Myeloid_Mature. In the real-world clinical Finland_VENHMA cohort "
            f"(n = 74, 50 deaths; 53 responders, 15 clinical non-responders, 6 ex vivo resistant {C('Vanttinen2026_VENHMA')}), "
            f"complete non-coding RNA abundance (log2[TPM+1]) was extracted directly from raw sample-level Salmon "
            f"quant.genes.sf files prior to clinical modeling. Clinical remission discrimination was quantified by receiver "
            f"operating characteristic AUC (two-sided Mann-Whitney U test) and logistic regression odds ratios (OR) per 1-SD "
            f"z-scored expression. Survival was evaluated using Kaplan-Meier curves (log-rank test) and Cox proportional "
            f"hazards models per 1-SD expression across 16 pre-specified multivariate and stratified models controlling for "
            f"RNASeq_Batch, Enriched_cells_RNA (CD34+/CD117+ sorting), IDH2, TP53, NPM1, complex karyotype, bone-marrow "
            f"blasts, BCL2, MCL1, Monocytic_Score, and NPM1 mRNA. Adult multi-cohort OS meta-analyses combined cohort-specific "
            f"log-hazard ratios via inverse-variance fixed-effects pooling with Benjamini-Hochberg FDR correction. All "
            f"analyses were conducted in Python 3.12.1 and R 4.4.2; all statistical tests were two-sided."
        ),
    ]),

    ("Data availability", [
        (
            "All primary datasets analyzed in this study are publicly available under their original accessions "
            "(detailed in Supplementary Table S1): BeatAML 2.0 RNA-seq, clinical, and ex vivo inhibitor datasets "
            "(Vizome / GitHub biodev/beataml2.0_data); GSE146173, GSE6891, GSE37642, and all seven perturbation "
            "RNA-seq datasets (GSE153264, GSE196477, GSE127506, GSE114981, GSE309556, GSE129624, and GSE168444) "
            "from NCBI Gene Expression Omnibus (GEO); TCGA-LAML from the NCI Genomic Data Commons (GDC); St. Jude "
            "Pediatric AML 2024 from St. Jude Cloud; the Zeng et al. 2025 AML single-cell atlas from BoneMarrowMap; "
            "the AML StateSpace 2025 CITE-seq and single-cell genotyping cohort from Nature Communications "
            "(https://doi.org/10.1038/s41467-025-66546-6); FIMM_AML from Malani et al. (2022); the Finnish clinical "
            "VEN+HMA RNA-seq cohort from Vanttinen et al. (2026); Broad CCLE 2019 RNA-seq TPM from DepMap/Broad "
            "Institute; and quantitative TMT mass-spectrometry proteomics from the Gygi Lab CCLE portal. All derived "
            "statistical audit tables and source data supporting Figs. 1-6 and Table 1 are archived permanently on "
            "Zenodo under DOI 10.5281/zenodo.25288336 (https://doi.org/10.5281/zenodo.25288336; concept DOI "
            "10.5281/zenodo.25288335)."
        ),
    ]),

    ("Code availability", [
        (
            "The complete, reproducible computational pipeline—including Python 3.12.1 and R 4.4.2 scripts for the "
            "Seven-Layer Confounding Firewall, PGPI computation, single-cell metacell and CITE-seq ADT/genotyping "
            "audits, Layer F7 TMT proteomics analysis, bidirectional GEO perturbation harmonization, multivariate Cox "
            "audits, and publication figure generation—is publicly available on GitHub at "
            "https://github.com/shuragc/aml-ncrna-driver-firewall (Release v1.0.0) under the MIT License and permanently "
            "archived on Zenodo at https://doi.org/10.5281/zenodo.25288336."
        ),
    ]),

    ("Acknowledgements & Author Contributions", [
        (
            "Author contributions: C.G. conceived and designed the study, performed all multi-omics data harmonization, "
            "statistical modeling, single-cell/CITE-seq, proteomic, and perturbation analyses, generated all figures and "
            "tables, packaged the open-source reproducibility archive, and wrote the manuscript. "
            "Competing interests: The authors declare no competing financial or non-financial interests. "
            "Ethics statement: All analyses were performed exclusively on de-identified, publicly available human genomics "
            "and cell-line datasets generated under institutional review board approval in their respective primary studies; "
            "no new human subjects or animal experiments were conducted."
        ),
    ]),
]

FIGURE_LEGENDS = [
    (
        "Fig. 1",
        "Fig1_SevenLayer_Firewall_PGPI_F6Null.png",
        "Systematic attrition of bulk-inferred ncRNA-driver regulation across the Seven-Layer Confounding Firewall, "
        "Pan-Gene Promiscuity Index (PGPI), and Layer F6 adult driver mRNA survival nullity. "
        "a, Heatmap of log10-scaled surviving ncRNA-driver associations across Layers F1 (BeatAML 2.0 pseudogene "
        "cross-mapping artifacts, |rho| >= 0.4; total 4,807), F2 (raw multi-cohort bulk RNA-seq meta-FDR < 0.05, "
        "|meta-rho| >= 0.25; total 9,675), F3 (cell-state, purity, and genomic covariate adjustment; 4,562), "
        "F4 (MYC/E2F/ribosome master-program adjustment; 3,966), and F5 (single-cell within-patient, within-state "
        "metacell validation in 306,230 malignant blasts; 38/454 own-F4 survivors, 8.4%) across 12 AML driver targets "
        "spanning eight genetic archetypes (full counts in Table 1 and Supplementary Table S2). "
        "b, Pan-Gene Promiscuity Index (PGPI, percentage of 15,886 protein-coding genes in BeatAML 2.0 with |rho| >= 0.4) "
        "contrasting recurrent bulk trans hitchhikers (25%-30% genome-wide promiscuity, collapsing to r ~ 0 in single "
        "cells) against specific cis-locus benchmarks (0.06%-2.30%) and nuclear state-axis lncRNAs NEAT1 (1.79%) and "
        "MALAT1 (1.32%) (Supplementary Table S3). "
        "c, Layer F6 forest plot of adult multi-cohort inverse-variance meta-Cox overall survival (OS) hazard ratios (HRs "
        "with 95% confidence intervals per 1-SD mRNA expression) for all 12 driver genes evaluated inside their own "
        "mutated or rearranged AML subtype, showing 0/12 significant associations (all two-sided P >= 0.11)."
    ),
    (
        "Fig. 2",
        "Fig2_Bulk_vs_SC_F4Collapse_CellSource.png",
        "Bulk-to-single-cell collapse, MYC/ribosome master-program confounding, and malignant-versus-immune cell-of-origin "
        "deconvolution. "
        "a, Direct comparison of bulk RNA-seq meta-correlations versus single-cell within-patient, within-state metacell "
        "correlations across sentinel candidates, demonstrating collapse of high-PGPI bulk trans hitchhikers (CKMT2-AS1, "
        "HCG18, NNT-AS1, MCM3AP-AS1) and reverse-causal PROSER2-AS1 toward r ~ 0 inside malignant blasts while retaining "
        "cis positive controls (HOXA10-AS in KMT2A-r, 21q22 LINC00649 in t(8;21)) and the NEAT1/5'-TOP NPM1 state axis "
        "(Supplementary Table S4). "
        "b, Layer F4 attenuation of NPM1-correlated 5'-TOP snoRNA-host lncRNAs (GAS5, ZFAS1, SNHG1/3/6/8, DANCR, "
        "KTN1-AS1) upon conditioning on HALLMARK_MYC_TARGETS_V1 and SIG_Ribosome_Nucleolar in NPM1-mutated AML. "
        "c, Single-cell malignant-blast versus normal-marrow immune-cell log2 fold-change deconvolution showing immune-cell "
        "enrichment of LINC-PINT in TP53-mutated AML (-1.63) and LINC00649 in NPM1-mutated AML (-1.81), contrasted with "
        "malignant enrichment of cis 21q22 LINC00649 (+0.48) in RUNX1-RUNX1T1 AML and HOXA10-AS in NPM1-mutated/KMT2A-r blasts."
    ),
    (
        "Fig. 3",
        "Fig3_Bidirectional_Causal_Perturbation_Benchmark.png",
        "Seven-study bidirectional experimental perturbation RNA-seq benchmark resolving reverse causality, cis "
        "specificity, and trans nullity. "
        "a, Reverse-causality acute driver perturbations: RUNX1-RUNX1T1 dTAG degradation in Kasumi-1 (GSE153264, 2-24 h) "
        "rapidly depletes direct target MYC and bulk #1 candidate PROSER2-AS1 (-0.595 at 4 h, q = 0.0061; -0.703 at 24 h, "
        "q = 0.0013) without perturbing single-cell Tier-A FTX/ENTPD1-AS1/KCNQ1OT1; NPM1c dTAG degradation in OCI-AML3 "
        "(GSE196477, 3 h and 24 h; replicated by 6 h Selinexor) acutely shuts down cis HOXA10-AS (-1.307, padj = 7.1e-124) "
        "and HOTTIP (-0.877, padj = 6.7e-39) at 3 h before co-inducing differentiation (LYZ/MPO/CD14), CDKN1A, NEAT1 "
        "(+0.620, padj = 8.9e-4), and BCL2 (+0.579, padj = 2.2e-62) at 24 h; Menin inhibition (GSE127506, VTP50469) "
        "suppresses MEIS1 and HOXA10 while elevating differentiation-linked HOTAIRM1. "
        "b, Forward ncRNA perturbations: cis positive control HOTTIP CRISPR KO and VP160 activation in MOLM13 (GSE114981) "
        "bidirectionally shift adjacent HOXA11 (-1.86/+2.68) and HOXA13 (-1.01/+0.65) with zero effect on trans drivers "
        "CBFB/MEIS1, whereas 70% NEAT1 Gapmer ASO knockdown (GSE309556) and GAS5 siRNA knockdown (GSE129624) produce "
        "zero shift in NPM1, TP53, MYC, BCL2, MCL1, RUNX1, or CBFB (Supplementary Table S5). "
        "c, Mechanistic summary diagram classifying bulk co-expression into reverse-causal driver targets, cis chromatin "
        "regulators, and passive trans/cell-state co-expression."
    ),
    (
        "Fig. 4",
        "Fig4_NPM1_NEAT1_Axis_and_VENHMA_Reversal.png",
        "Opposing NEAT1/nucleolar single-cell state axis, ex vivo Venetoclax state-confounding collapse, and real-world "
        "VEN+HMA therapy-context reversal of NEAT1. "
        "a, Single-cell developmental trajectory across 122,032 NPM1-mutated blasts (43 patients, Zeng et al. 2025) "
        "showing monotonic rise of NEAT1 (2.07 in GMP to 3.62 in Monocyte) opposing the decline of NPM1 (2.64 to 1.13) "
        "and GAS5 (2.26 to 0.74), alongside opposing within-state correlations with LSPC_Cycle. "
        "b, BeatAML 2.0 NPM1-mutated ex vivo Venetoclax AUC correlations (n = 95) before and after partial-correlation "
        "adjustment for mature myeloid state (SIG_Myeloid_Mature, raw rho = +0.857, P = 1.8e-28): GAS5, NPM1, SNHG6, "
        "ZFAS1, and SNHG8 collapse completely (P = 0.07-0.94), leaving only direct target BCL2 (partial rho = -0.227, "
        "P = 0.0268; Supplementary Table S8). "
        "c, Kaplan-Meier OS curve in the real-world clinical Finland_VENHMA cohort (n = 74, 50 deaths; log-rank "
        "P = 6.53e-5, Cox HR = 0.481, P = 4.80e-6) demonstrating strong survival benefit of high NEAT1 under VEN+HMA. "
        "d, Therapy-context reversal forest plot contrasting adverse NEAT1 OS under intensive chemotherapy (3 adult "
        "RNA-seq cohorts meta-HR = 1.219, P = 0.0128) against protective NEAT1 OS across all 16 multivariate and "
        "stratified Finland_VENHMA models controlling for RNASeq_Batch, cell sorting, IDH2, TP53, NPM1, complex karyotype, "
        "bone-marrow blasts, BCL2, MCL1, Monocytic_Score, and NPM1 mRNA (fully adjusted HR = 0.454, P = 6.74e-4; "
        "Supplementary Table S6)."
    ),
    (
        "Fig. 5",
        "Fig5_CBF_AML_HOXA10AS_DrugRes_and_t821_SC.png",
        "Six-cohort adult CBF-AML survival meta-analysis, replicated high-risk multi-drug-resistant HOXA10-AS+ CBFB-MYH11 "
        "subgroup, and t(8;21) single-cell Tier-A architecture. "
        "a, Adult multi-cohort meta-Cox OS forest plot across CBFB-MYH11 (n = 40-83) and RUNX1-RUNX1T1 (n = 34-92) "
        "showing null prognosis for all fusion-partner mRNAs (MYH11, CBFB, RUNX1T1, RUNX1; all P >= 0.11) contrasted "
        "with strongly adverse HOXA10-AS in CBFB-MYH11 (meta-HR = 1.964, P = 2.82e-5, FDR = 4.79e-4) alongside PI3K-mTOR "
        "signaling and FGD5-AS1, and nominal HOTTIP risk in RUNX1-RUNX1T1 (HR = 1.590, P = 0.0178; Supplementary Table S7). "
        "b, Independent Kaplan-Meier replication of adverse OS for high HOXA10-AS in adult CBFB-MYH11 AML across BeatAML "
        "2.0 (n = 40, HR = 2.277, P = 9.95e-4; age/KIT/MYH11/CBFB-adjusted HR = 3.054, P = 0.0012) and GSE6891 (n = 33, "
        "HR = 1.768, P = 0.0069; HOXA9-adjusted HR = 1.749, P = 0.0081). "
        "c, BeatAML 2.0 CBFB-MYH11 ex vivo inhibitor resistance profile (n = 31) displaying all 11 small-molecule mitotic "
        "and kinase inhibitors significantly associated with HOXA10-AS resistance at FDR < 0.05 (rho = +0.53 to +0.65, "
        "FDR = 0.024-0.031; Supplementary Table S8). "
        "d, Single-cell developmental expression trajectory of t(8;21) Tier-A validated lncRNAs (FTX, MIR181A1HG, cis "
        "21q22 LINC00649, ENTPD1-AS1, KCNQ1OT1) co-peaking with RUNX1/RUNX1T1 in primitive progenitors across 17,785 blasts."
    ),
    (
        "Fig. 6",
        "Fig6_MultiOmics_CITEseq_Genotyping_Proteome_F7.png",
        "Independent multi-modal CITE-seq replication, direct single-cell NPM1 genotyping, surface protein polarity, and "
        "Layer F7 quantitative TMT mass-spectrometry proteome decoupling. "
        "a, Within-patient, within-state RNA replication in the independent AML StateSpace 2025 CITE-seq cohort (12 "
        "NPM1-mutated patients, 44,891 malignant cells, 54 patient-state units; zero overlap with Zeng et al. 2025), "
        "confirming negative NPM1 coupling for NEAT1 (-0.203, P = 6.05e-7) and MALAT1 (-0.185, P = 3.24e-8), positive "
        "ribosomal co-variation for ZFAS1/SNHG8/RPS6/RPL5, and complete null collapse of high-PGPI bulk hitchhikers "
        "CKMT2-AS1, HCG18, NNT-AS1, and MCM3AP-AS1 (P = 0.28-0.60; Supplementary Table S9). "
        "b, Direct single-cell NPM1 genotyping (NPM1_Mut vs NPM1_WT cells inside the same 12 patient marrows) proving "
        "clonal enrichment of HOXA10-AS/HOXA9/NPM1/ZFAS1/SNHG8 in NPM1_Mut blasts (paired P = 4.88e-4) versus ~10-fold "
        "enrichment of LINC00649 in normal NPM1_WT cells (0.029 vs 0.003, paired P = 0.0122; log2FC = -1.99), directly "
        "reconciling Guo et al. 2020. "
        "c, CITE-seq surface protein (ADT) correlation heatmap demonstrating mirror-image protein polarity inside "
        "malignant blasts: primitive CD117 tracks NPM1 (+0.350) and ZFAS1 (+0.235) while opposing NEAT1 (-0.227, "
        "P = 0.0078), whereas myeloid stress receptor C3AR tracks NEAT1 (+0.234, P = 0.0156) while opposing NPM1 (-0.276) "
        "and ZFAS1 (-0.175). "
        "d, Layer F7 quantitative TMT mass-spectrometry proteomics audit across CCLE paired cell lines (Nusinow et al. "
        "2020; n = 371 pan-cancer, n = 40 hematopoietic): weak mRNA-to-protein coupling for NPM1/TP53/MYH11/RPL5/RPS6 "
        "decouples bulk/single-cell ncRNA-to-mRNA hits from driver protein abundance (GAS5 -> NPM1 +0.298 -> +0.031, "
        "P = 0.85; SNHG6 -> NPM1 +0.194 -> +0.008; FGD5-AS1 -> CBFB +0.246 -> -0.006; LINC-PINT -> TP53 -0.224 -> -0.075), "
        "whereas t(8;21) MIR181A1HG (+0.556, P = 1.98e-4) and cis 21q22 LINC00649 (+0.209, P = 4.8e-5) retain direct "
        "coupling to RUNX1 protein (Supplementary Table S10)."
    ),
]

SUPP_CAPTIONS = [
    ("Supplementary Table S1", "Summary of all 19 multi-omics bulk RNA-seq, adult microarray, single-cell/CITE-seq, quantitative proteomics, ex vivo drug, real-world clinical VEN+HMA, and bidirectional GEO perturbation cohorts (Sheet: Table_S1_Cohort_Summary)."),
    ("Supplementary Table S2", "Complete Seven-Layer Confounding Firewall attrition counts, median PGPI, single-cell within-state survival rates, and adult Layer F6 driver mRNA meta-OS statistics across all 12 AML driver targets (Sheet: Table_S2_12Driver_Firewall)."),
    ("Supplementary Table S3", "Pan-Gene Promiscuity Index (PGPI) benchmark across 28 sentinel lncRNAs evaluated against all 15,886 protein-coding genes in BeatAML 2.0 (n = 602) (Sheet: Table_S3_PGPI_Benchmark)."),
    ("Supplementary Table S4", "Curated bulk-to-single-cell candidate audit across all 12 AML driver targets, including all Tier-A single-cell survivors and top bulk-collapsed benchmarks with cytoband, PGPI, and malignant-vs-immune log2FC metrics (Sheet: Table_S4_Candidate_Audit)."),
    ("Supplementary Table S5", "Complete 7-study bidirectional causal perturbation RNA-seq benchmark across 17 experimental contrasts and 35 core driver, ncRNA, and differentiation benchmark genes (Sheet: Table_S5_Perturbation_Bench)."),
    ("Supplementary Table S6", "Real-world clinical Finland_VENHMA cohort (n = 74) univariate biomarker OS Cox regressions and 16-model technical, genomic, and transcriptomic multivariate/stratified OS and response audit for NEAT1 (Sheet: Table_S6_VENHMA_Multivar)."),
    ("Supplementary Table S7", "Adult 6-cohort meta-OS summary for CBFB-MYH11, RUNX1-RUNX1T1, and NPM1-mutated AML, together with BeatAML 2.0 and GSE6891 multivariate Cox validation models for HOXA10-AS in CBFB-MYH11 AML (Sheet: Table_S7_CBF_MetaOS_Multivar)."),
    ("Supplementary Table S8", "BeatAML 2.0 NPM1-mutated ex vivo Venetoclax state-confounding partial correlations, all 11 FDR < 0.05 CBFB-MYH11 HOXA10-AS multi-drug-resistance hits, and FIMM_AML ex vivo sDSS replication (Sheet: Table_S8_Drug_Confound_Res)."),
    ("Supplementary Table S9", "Independent AML StateSpace 2025 CITE-seq validation (12 NPM1-mutated patients, 44,891 malignant blasts): within-state RNA replication, direct single-cell NPM1_Mut vs NPM1_WT genotyping, surface ADT protein correlations, and bulk NPM1 Class I vs Class II comparisons (Sheet: Table_S9_StateSpace_CITEseq)."),
    ("Supplementary Table S10", "Layer F7 quantitative TMT mass-spectrometry proteomics audit in paired CCLE cell lines (n = 371 pan-cancer, n = 40 hematopoietic, n = 14 myeloid/AML): driver mRNA-to-protein coupling and ncRNA-to-mRNA versus ncRNA-to-protein decoupling (Sheet: Table_S10_Proteome_F7)."),
]

# ------------------------------------------------------------------
# Helper utilities for clean python-docx styling (ZERO white text!)
# ------------------------------------------------------------------
NAVY = RGBColor(0x1B, 0x36, 0x5D)
DARK = RGBColor(0x11, 0x18, 0x27)
SLATE = RGBColor(0x33, 0x41, 0x55)

def set_cell_shading(cell, hex_fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_fill}"/>')
    tcPr.append(shd)

def set_table_borders(table, border_color="94A3B8", outer_color="1B365D"):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="12" w:space="0" w:color="{outer_color}"/>'
        f'<w:bottom w:val="single" w:sz="12" w:space="0" w:color="{outer_color}"/>'
        f'<w:insideH w:val="single" w:sz="4" w:space="0" w:color="{border_color}"/>'
        f'<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        f'</w:tblBorders>'
    )
    tblPr.append(borders)

def add_styled_paragraph(doc, text, font_size=10.5, bold=False, italic=False, color=DARK, space_before=0, space_after=6, align=WD_ALIGN_PARAGRAPH.LEFT, line_spacing=1.15):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    run = p.add_run(text)
    run.font.name = "Calibri"
    run.font.size = Pt(font_size)
    run.bold = bold
    run.italic = italic
    run.font.color.rgb = color
    return p

# ------------------------------------------------------------------
# 1. Build Manuscript.docx
# ------------------------------------------------------------------
doc = Document()
for sec in doc.sections:
    sec.top_margin = Inches(0.85)
    sec.bottom_margin = Inches(0.85)
    sec.left_margin = Inches(0.85)
    sec.right_margin = Inches(0.85)

# Title Page Block
add_styled_paragraph(doc, TITLE, font_size=15, bold=True, color=NAVY, space_after=8, line_spacing=1.15)
add_styled_paragraph(doc, f"Running title: {RUNNING_TITLE}", font_size=10, italic=True, color=SLATE, space_after=4)
add_styled_paragraph(doc, AUTHORS, font_size=11, bold=True, color=DARK, space_after=2)
add_styled_paragraph(doc, AFFILIATIONS, font_size=9.5, color=SLATE, space_after=4)
add_styled_paragraph(doc, f"Keywords: {KEYWORDS}", font_size=9.5, italic=True, color=SLATE, space_after=10)

# Abstract
add_styled_paragraph(doc, "Abstract", font_size=12.5, bold=True, color=NAVY, space_before=6, space_after=4)
add_styled_paragraph(doc, ABSTRACT, font_size=10.5, color=DARK, space_after=10, align=WD_ALIGN_PARAGRAPH.JUSTIFY)

# Main Sections
for sec_title, items in SECTIONS:
    add_styled_paragraph(doc, sec_title, font_size=12.5, bold=True, color=NAVY, space_before=10, space_after=4)
    for item in items:
        if isinstance(item, tuple) and item[0] == "SUBHEAD":
            add_styled_paragraph(doc, item[1], font_size=11, bold=True, color=NAVY, space_before=8, space_after=3)
        else:
            add_styled_paragraph(doc, item, font_size=10.5, color=DARK, space_after=6, align=WD_ALIGN_PARAGRAPH.JUSTIFY)

# Main Table 1 (strictly dark navy text on pale-blue header fill -> ZERO white text!)
doc.add_page_break()
TABLE1_TITLE = (
    "Table 1. Systematic attrition of bulk-inferred ncRNA-driver associations across the Seven-Layer Confounding "
    "Firewall for 12 AML driver targets spanning eight genetic archetypes."
)
add_styled_paragraph(doc, TABLE1_TITLE, font_size=10.5, bold=True, color=NAVY, space_before=4, space_after=6)

df13 = pd.read_csv(TAB_13A)
t1_headers = [
    "Subtype", "Driver (Band)", "Bulk N", "F1 Pseudo (|r|>=0.4)", "F2 Bulk Raw (FDR<0.05)",
    "F3 State/Genom", "F4 Master Prog (cis)", "F5 SC Own-F4 (%)", "F6 Adult Driver OS HR (P)"
]
tbl = doc.add_table(rows=1, cols=len(t1_headers))
tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
set_table_borders(tbl)

hdr_cells = tbl.rows[0].cells
for i, h in enumerate(t1_headers):
    set_cell_shading(hdr_cells[i], "DCE6F1")
    hdr_cells[i].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    p = hdr_cells[i].paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run(h)
    r.font.name = "Calibri"
    r.font.size = Pt(8.5)
    r.bold = True
    r.font.color.rgb = NAVY

tot_f1 = tot_f2 = tot_f3 = tot_f4 = tot_f4_cis = tot_f5_t = tot_f5_s = 0
for idx_r, row in df13.iterrows():
    tot_f1 += int(row["F1_pseudogenes_r04"])
    tot_f2 += int(row["F2_bulk_raw_FDR05_r25"])
    tot_f3 += int(row["F3_cellstate_genomic_adj"])
    tot_f4 += int(row["F4_master_program_adj"])
    tot_f4_cis += int(row["F4_same_band_cis"])
    tot_f5_t += int(row["F5_sc_tested_own_F4"])
    tot_f5_s += int(row["F5_sc_survivors_own_F4"])
    vals = [
        str(row["subtype"]).replace("_", "-"),
        f"{row['driver_gene']} ({row['driver_band']})",
        f"{int(row['bulk_total_n'])}",
        f"{int(row['F1_pseudogenes_r04']):,}",
        f"{int(row['F2_bulk_raw_FDR05_r25']):,}",
        f"{int(row['F3_cellstate_genomic_adj']):,}",
        f"{int(row['F4_master_program_adj']):,} ({int(row['F4_same_band_cis'])})",
        f"{int(row['F5_sc_survivors_own_F4'])}/{int(row['F5_sc_tested_own_F4'])} ({row['F5_own_F4_survival_rate_pct']:.1f}%)",
        f"{row['F6_driver_OS_HR']:.3f} ({row['F6_driver_OS_p']:.3f})",
    ]
    rcells = tbl.add_row().cells
    bg = "F8FAFC" if idx_r % 2 == 1 else "FFFFFF"
    for ci, v in enumerate(vals):
        if bg != "FFFFFF":
            set_cell_shading(rcells[ci], bg)
        rcells[ci].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        p = rcells[ci].paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if ci <= 1 else WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run(v)
        r.font.name = "Calibri"
        r.font.size = Pt(8.5)
        r.font.color.rgb = DARK

# Total summary row
tot_vals = [
    "Total (12 targets)", "8 archetypes", "1,886*",
    f"{tot_f1:,}", f"{tot_f2:,}", f"{tot_f3:,}",
    f"{tot_f4:,} ({tot_f4_cis})",
    f"{tot_f5_s}/{tot_f5_t} ({100.0 * tot_f5_s / tot_f5_t:.1f}%)",
    "0/12 sig (0.0%)",
]
tcells = tbl.add_row().cells
for ci, v in enumerate(tot_vals):
    set_cell_shading(tcells[ci], "EEF3F8")
    tcells[ci].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    p = tcells[ci].paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT if ci <= 1 else WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run(v)
    r.font.name = "Calibri"
    r.font.size = Pt(8.5)
    r.bold = True
    r.font.color.rgb = NAVY

add_styled_paragraph(
    doc,
    "*Total unique patients across the four full-transcriptome bulk RNA-seq discovery/validation cohorts (BeatAML 2.0, "
    "GSE146173, TCGA-LAML, and St. Jude Pediatric AML 2024); subtype-specific subset sizes are listed per row. "
    "F1 counts BeatAML 2.0 pseudogenes with |Spearman rho| >= 0.4; F2-F4 report multi-cohort bulk meta-analysis counts "
    "(FDR < 0.05; parenthetical numbers under F4 indicate same-cytoband cis pairs); F5 reports single-cell within-patient, "
    "within-state metacell validation among each driver's own F4 bulk survivors detected in Zeng et al. 2025 (306,230 blasts); "
    "F6 reports adult inverse-variance meta-Cox OS HR and two-sided P value per 1-SD driver mRNA inside each subtype. "
    "Layer F7 quantitative TMT proteomics decoupling is detailed in Fig. 6d and Supplementary Table S10.",
    font_size=8.5, italic=True, color=SLATE, space_before=4, space_after=10
)

# References Section (100% PubMed-verified, exact sequential 1-to-N matching!)
doc.add_page_break()
add_styled_paragraph(doc, "References", font_size=12.5, bold=True, color=NAVY, space_before=4, space_after=6)
ref_lines = cm.all_formatted()
for rline in ref_lines:
    add_styled_paragraph(doc, rline, font_size=9.0, color=DARK, space_after=3, line_spacing=1.08)

# Figure Legends + Embedded High-Res Preview Figures
doc.add_page_break()
add_styled_paragraph(doc, "Figure Legends", font_size=12.5, bold=True, color=NAVY, space_before=4, space_after=6)
for fig_label, fig_file, legend_text in FIGURE_LEGENDS:
    fig_path = FIG_DIR / fig_file
    assert fig_path.exists(), f"Missing embedded figure: {fig_path}"
    p_img = doc.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(6)
    p_img.paragraph_format.space_after = Pt(3)
    p_img.add_run().add_picture(str(fig_path), width=Inches(6.4))

    p_leg = doc.add_paragraph()
    p_leg.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p_leg.paragraph_format.space_before = Pt(2)
    p_leg.paragraph_format.space_after = Pt(12)
    p_leg.paragraph_format.line_spacing = 1.12
    r_lbl = p_leg.add_run(f"{fig_label} | ")
    r_lbl.font.name = "Calibri"
    r_lbl.font.size = Pt(9.5)
    r_lbl.bold = True
    r_lbl.font.color.rgb = NAVY
    r_txt = p_leg.add_run(legend_text)
    r_txt.font.name = "Calibri"
    r_txt.font.size = Pt(9.5)
    r_txt.font.color.rgb = DARK

# Supplementary Table Captions
add_styled_paragraph(doc, "Supplementary Table Captions (Supplementary_Tables.xlsx)", font_size=12.5, bold=True, color=NAVY, space_before=10, space_after=6)
for st_label, st_cap in SUPP_CAPTIONS:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.12
    rl = p.add_run(f"{st_label}. ")
    rl.font.name = "Calibri"
    rl.font.size = Pt(9.5)
    rl.bold = True
    rl.font.color.rgb = NAVY
    rt = p.add_run(st_cap)
    rt.font.name = "Calibri"
    rt.font.size = Pt(9.5)
    rt.font.color.rgb = DARK

manuscript_docx = PKG_DIR / "Manuscript.docx"
doc.save(manuscript_docx)
print(f"Saved Manuscript.docx -> {manuscript_docx} ({manuscript_docx.stat().st_size / 1024:.1f} KB, {len(ref_lines)} verified references)")

# ------------------------------------------------------------------
# 2. Build Clean Markdown Mirror (Manuscript.md)
# ------------------------------------------------------------------
md_lines = [
    f"# {TITLE}",
    "",
    f"**Running title:** {RUNNING_TITLE}  ",
    f"**Authors:** {AUTHORS}  ",
    f"**Affiliation:** {AFFILIATIONS}  ",
    f"**Keywords:** {KEYWORDS}",
    "",
    "---",
    "",
    "## Abstract",
    "",
    ABSTRACT,
    "",
]
for sec_title, items in SECTIONS:
    md_lines.append(f"## {sec_title}")
    md_lines.append("")
    for item in items:
        if isinstance(item, tuple) and item[0] == "SUBHEAD":
            md_lines.append(f"### {item[1]}")
            md_lines.append("")
        else:
            md_lines.append(item)
            md_lines.append("")

md_lines.extend(["## Main Table", "", f"**{TABLE1_TITLE}**", ""])
md_lines.append("| " + " | ".join(t1_headers) + " |")
md_lines.append("| " + " | ".join(["---"] * len(t1_headers)) + " |")
for _, row in df13.iterrows():
    vals = [
        str(row["subtype"]).replace("_", "-"),
        f"{row['driver_gene']} ({row['driver_band']})",
        f"{int(row['bulk_total_n'])}",
        f"{int(row['F1_pseudogenes_r04']):,}",
        f"{int(row['F2_bulk_raw_FDR05_r25']):,}",
        f"{int(row['F3_cellstate_genomic_adj']):,}",
        f"{int(row['F4_master_program_adj']):,} ({int(row['F4_same_band_cis'])})",
        f"{int(row['F5_sc_survivors_own_F4'])}/{int(row['F5_sc_tested_own_F4'])} ({row['F5_own_F4_survival_rate_pct']:.1f}%)",
        f"{row['F6_driver_OS_HR']:.3f} ({row['F6_driver_OS_p']:.3f})",
    ]
    md_lines.append("| " + " | ".join(vals) + " |")
md_lines.append("| " + " | ".join(f"**{v}**" for v in tot_vals) + " |")
md_lines.append("")

md_lines.extend(["## References", ""])
for rline in ref_lines:
    md_lines.append(rline)
    md_lines.append("")

md_lines.extend(["## Figure Legends", ""])
for fig_label, fig_file, legend_text in FIGURE_LEGENDS:
    md_lines.append(f"![{fig_label}](Figures/{fig_file})")
    md_lines.append("")
    md_lines.append(f"**{fig_label} |** {legend_text}")
    md_lines.append("")

md_lines.extend(["## Supplementary Table Captions (`Supplementary_Tables.xlsx`)", ""])
for st_label, st_cap in SUPP_CAPTIONS:
    md_lines.append(f"- **{st_label}.** {st_cap}")
md_lines.append("")

manuscript_md = PKG_DIR / "Manuscript.md"
manuscript_md.write_text("\n".join(md_lines), encoding="utf-8")
print(f"Saved Manuscript.md -> {manuscript_md} ({manuscript_md.stat().st_size / 1024:.1f} KB)")

# ------------------------------------------------------------------
# 3. Build Editorial Cover_Letter.docx (ZERO white/hidden text!)
# ------------------------------------------------------------------
cl = Document()
for sec in cl.sections:
    sec.top_margin = Inches(0.95)
    sec.bottom_margin = Inches(0.95)
    sec.left_margin = Inches(1.0)
    sec.right_margin = Inches(1.0)

add_styled_paragraph(cl, "Editorial Submission Cover Letter", font_size=13, bold=True, color=NAVY, space_after=8)
add_styled_paragraph(cl, "To the Editors of Nature Communications,", font_size=10.5, bold=True, color=DARK, space_after=8)

cl_paras = [
    (
        f'We are pleased to submit our manuscript entitled "{TITLE}" for consideration as an original Research Article '
        f"in Nature Communications."
    ),
    (
        "Over the past decade, hundreds of bulk transcriptomic studies in acute myeloid leukemia (AML) and solid cancers "
        "have proposed that long non-coding RNAs (lncRNAs) directly regulate oncogenic driver mRNAs to govern downstream "
        "signaling and patient survival. Yet whether these linear bulk-inferred ncRNA -> driver mRNA -> prognosis axes "
        "survive rigorous multi-omics confounding control, causal perturbation, and real-world therapeutic testing has "
        "remained unresolved."
    ),
    (
        "In this study, we assemble one of the most comprehensive multi-omics AML audit frameworks to date—integrating "
        "2,969 bulk patient transcriptomes (1,886 full-ncRNA RNA-seq + 1,083 independent adult microarrays), 351,121 "
        "malignant blasts across two independent single-cell RNA-seq and CITE-seq atlases with direct single-cell NPM1 "
        "genotyping, paired quantitative TMT mass-spectrometry proteomics (n = 371 cell lines), 7 bidirectional "
        "experimental perturbation RNA-seq studies (17 contrasts), two ex vivo drug screens (n = 597), and a real-world "
        "clinical Venetoclax plus hypomethylating agent (VEN+HMA) cohort (n = 74)—and introduce a Seven-Layer Confounding "
        "Firewall alongside the Pan-Gene Promiscuity Index (PGPI). Our work delivers three broad advances of high interest "
        "to the Nature Communications readership:"
    ),
    (
        "1. Systematic dismantling of bulk ncRNA-to-driver regulatory artifacts across 12 AML targets (8 genotypes): "
        "We show that 4,807 pseudogene cross-mapping hits and 9,675 raw bulk associations collapse across differentiation, "
        "master-program, single-cell within-state (only 38/454 [8.4%] surviving; 0/19 in CBFB-MYH11; 1/30 in TP53-mut), "
        "adult clinical survival (0/12 driver mRNAs predicting OS within their own subtype, all P >= 0.11), and Layer F7 "
        "TMT proteome layers. PGPI exposes recurrent bulk trans hits correlating with 25%-30% of the human coding genome "
        "yet collapsing to r ~ 0 in single cells, while bidirectional degron and knockdown benchmarks prove reverse "
        "causality (RUNX1-RUNX1T1 -> PROSER2-AS1; NPM1c -> HOXA10-AS/HOTTIP), cis-restricted forward control (HOTTIP -> "
        "HOXA11/13), and trans nullity (NEAT1 and GAS5 knockdowns)."
    ),
    (
        "2. Therapy-context reversal of NEAT1 in real-world clinical VEN+HMA AML: Moving beyond spurious driver mediation, "
        "we show via CITE-seq surface proteomics that NEAT1 marks a quiescent C3AR+/CD117- stress state whose prognostic "
        "polarity flips completely from adverse under intensive chemotherapy (meta-HR = 1.22, P = 0.0128) to strongly "
        "protective under real-world clinical VEN+HMA (HR = 0.481, P = 4.80e-6; response AUC = 0.742), surviving all 16 "
        "multivariate and subgroup audits adjusting for sequencing batch, cell sorting, IDH2, TP53, NPM1, complex "
        "karyotype, blasts, BCL2, MCL1, monocytic score, and NPM1 mRNA (fully adjusted HR = 0.454, P = 6.74e-4)—while "
        "also revealing how monocytic differentiation severely confounds ex vivo Venetoclax screens."
    ),
    (
        "3. A replicated, multi-drug-resistant HOXA10-AS+ subgroup in adult CBFB-MYH11 AML: Across two independent adult "
        "cohorts (BeatAML 2.0 and GSE6891, n = 73), cis 7p15 HOXA10-AS identifies a high-risk inv(16) subgroup "
        "(meta-HR = 1.964, P = 2.82e-5, FDR = 4.79e-4) completely independent of age, KIT/RAS mutations, MYH11/CBFB "
        "expression, and adjacent HOXA9, linked functionally to broad ex vivo resistance across 11 FDR < 0.05 mitotic "
        "and kinase inhibitors (including Volasertib, Entospletinib, Tozasertib, Alisertib, and PI3K/JAK/MET inhibitors)."
    ),
    (
        "To guarantee full transparency and computational reproducibility, the entire Python and R codebase, summary "
        "audit tables, and figure-generation scripts are openly available on GitHub "
        "(https://github.com/shuragc/aml-ncrna-driver-firewall, Release v1.0.0) and permanently archived on Zenodo "
        "(DOI: 10.5281/zenodo.25288336). All authors have approved the manuscript, confirm that it has not been published "
        "or submitted elsewhere, and declare no competing interests. We believe this combined methodological paradigm "
        "shift and translational biomarker discovery is an ideal fit for Nature Communications."
    ),
    "Sincerely,",
    "Chao Guo, MD/PhD (on behalf of all authors)",
]

for ptxt in cl_paras:
    add_styled_paragraph(cl, ptxt, font_size=10.5, color=DARK, space_after=6, align=WD_ALIGN_PARAGRAPH.JUSTIFY)

cover_docx = PKG_DIR / "Cover_Letter.docx"
cl.save(cover_docx)
print(f"Saved Cover_Letter.docx -> {cover_docx} ({cover_docx.stat().st_size / 1024:.1f} KB)")
