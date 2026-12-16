# 重新审视急性髓系白血病中 ncRNA→mRNA 调控范式：从六层混杂防火墙、双向因果扰动到临床治疗情境反转与亚型精准分层

（本文件为工作区备份版，内嵌图表指向相对路径 `figures/`；完整交互式阅读请参见 Artifact 报告 `fused_aml_ncrna_driver_final_report.md`。）

## 一、核心结论摘要

1. **六层混杂防火墙（8 大 AML 驱动原型 / 12 个驱动靶点，4 套全转录组 bulk RNA-seq `n = 1,886` + 3 套成人芯片 `n = 1,083` + 9 套 scRNA-seq `306,230` 恶性母细胞）**：
   - F1 剥离 `4,807` 对 BeatAML2 假基因伪信号；F2 筛选出 `9,675` 对 bulk 原始显著 ncRNA–驱动基因关联，并提出 **泛基因混杂指数（PGPI）**，揭示 bulk *trans* 常见“明星分子”（`CKMT2-AS1` 29.9%、`NNT-AS1` 29.7%、`HCG18` 29.5%、`MCM3AP-AS1` 29.1%、`OIP5-AS1` 28.9%、`ENTPD1-AS1` 27.9%）与全人类 25%–30% 编码基因强相关，而在单细胞内崩溃至 `r ≈ 0`（顺式基准如 `MEIS1-AS3` 0.06%、`HOTTIP` 0.12%、`LINC00649` 0.24%、`HOXA10-AS` 2.30% 与 `NEAT1` 1.79% 高度特异）。
   - F5 单细胞同患者同分化状态元细胞验证中，仅 **38 / 454 (8.4%)** 自身 F4 候选分子幸存（`CBFB-MYH11` 为 `0/19`，`TP53` 突变仅 `1/30` 且为高混杂 `ENTPD1-AS1`）。
   - F6 成人大样本多队列生存荟萃证实：**0 / 12 (0.0%)** 驱动基因自身 mRNA 水平可预测各自突变/重排亚型内部的 OS（全部 $p \ge 0.11$）。
2. **7 套双向因果扰动基准（全部归档至 `D:\onedrive\03-仓储\09_大件`）**：
   - **反向因果**：`RUNX1-RUNX1T1` dTAG（`GSE153264`）4h 立即压低 bulk 头号 `PROSER2-AS1`（`-0.595, q = 0.0061`；24h `-0.703, q = 0.0013`）；`NPM1c` dTAG（`GSE196477`）3h 直接关闭顺式 `HOXA10-AS`（`-1.31, padj = 7.1e-124`）/`HOTTIP`（`-0.88, padj = 6.7e-39`），24h 随分化周期阻滞同步推高 `NEAT1`（`+0.620, padj = 8.9e-4`）与 `BCL2`（`+0.579, padj = 2.2e-62`）。
   - **正向顺式阳性基准 vs 反式零效应**：MOLM13 `HOTTIP` KO/VP160（`GSE114981`）双向调控顺式 `HOXA11`（`-1.86` / `+2.68`）与 `HOXA13`（`-1.01` / `+0.65`）；但 ASO 敲低 `NEAT1` 70%（`GSE309556`）或 siRNA 敲低 `GAS5`（`GSE129624`）对 `NPM1`（`-0.085, p = 0.628`；`+0.101, padj = 1.0`）、`TP53`、`MYC`、`BCL2`、`MCL1`、`RUNX1`、`CBFB` 均无显著影响。
3. **转化深挖一（`NPM1` 突变与全 AML `NEAT1` 治疗情境反转）**：
   - 离体 BeatAML2 `NPM1`-mut（`n = 95`）维奈克拉敏感性预测中，`GAS5`/`NPM1`/`SNHG6`/`ZFAS1` 在校正单核分化后全部蒸发（$p = 0.07–0.94$），仅直接靶点 `BCL2` 幸存（$-0.227, p = 0.0268$）。
   - 真实世界 VEN+HMA 临床队列（`Finland_VENHMA`, `n = 74`, 50 例死亡）中，`NEAT1` 从化疗时代不利因子（3 RNA-seq 队列 `HR = 1.219, p = 0.0128`）彻底反转为极强保护因子（单因素 `HR = 0.481, p = 4.80e-6`，Log-rank `p = 6.53e-5`，临床缓解 AUC `0.742, p = 0.0045`），且在校正 `RNASeq_Batch`、细胞分选、`IDH2`、`TP53`、`NPM1`、复杂核型、`BCL2`、`MCL1`、`Monocytic_Score`、`NPM1` mRNA 及骨髓原始细胞后均独立显著（全校正 `HR = 0.454, p = 6.74e-4`；`IDH2-WT` `p = 0.0033`；`IDH2-mut` `p = 0.0104`；`NPM1-mut` `p = 0.0261`）。
4. **转化深挖二（CBF-AML 内部异质性：`CBFB-MYH11` `HOXA10-AS` 高危耐药亚群）**：
   - `HOXA10-AS` 在两套独立成人 `CBFB-MYH11` 队列（BeatAML2 `n = 40` + GSE6891 `n = 33`，总计 `n = 73`）中高度复现不良 OS（荟萃 `HR = 1.964, p = 2.82e-5, FDR = 4.79e-4`），独立于年龄、`KIT`/`NRAS`/`KRAS` 突变、`MYH11`/`CBFB` 及邻近 `HOXA9`（BeatAML2 全校正 `HR = 3.054, p = 0.0012`；GSE6891 校正 `HOXA9` `HR = 1.749, p = 0.0081`）。
   - 在 BeatAML2 离体药敏（`n = 31`）中伴随 **11 种 FDR < 0.05** 有丝分裂/激酶抑制剂广泛耐药（Volasertib `+0.65`, Entospletinib `+0.64`, Tozasertib `+0.60`, TG100-115 `+0.60`, NVP-ADW742 `+0.59`, CYT387 `+0.58`, MLN120B `+0.58`, Idelalisib `+0.56`, SGX-523 `+0.55`, Alisertib `+0.54`, JNJ-38877605 `+0.53`）。

## 二、图表与数据表索引

- ![Fig 1](figures/Fig1_Fused_SixLayer_Firewall_PGPI_and_F6Null.png)
- ![Fig 2](figures/Fig2_Fused_Bulk_vs_SC_F4Collapse_and_CellSource.png)
- ![Fig 3](figures/Fig3_Fused_Bidirectional_Causal_Perturbation_Benchmark.png)
- ![Fig 4](figures/Fig4_Fused_NPM1_NEAT1_Axis_and_VENHMA_Reversal.png)
- ![Fig 5](figures/Fig5_Fused_CBF_AML_HOXA10AS_DrugRes_and_t821_SC.png)

核心统计表位于 `results/tables/`：`13a_all12_drivers_6layer_attrition_master.csv`、`13b_all12_drivers_candidate_master.csv`、`11a_ncrna_pangene_promiscuity_audit.csv`、`14_causal_perturbation_benchmark.csv`、`12d_finland_venhma_multivariate_audit.csv`、`12b_adult_6cohort_meta_os_summary.csv`、`12e_cbfb_myh11_hoxa10as_multivariate.csv`、`11b_beataml2_exvivo_drug_associations.csv`、`11e_npm1_venetoclax_state_confounding.csv`。
