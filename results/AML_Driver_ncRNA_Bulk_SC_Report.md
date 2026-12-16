# AML 驱动基因受 ncRNA 调控的 Bulk × 单细胞 × 预后探索与初步验证报告

（完整图文版报告与全部数据表已归档至本工作区 `results/tables/` 与 `results/figures/`，可复现脚本见 `scripts/01_prepare_bulk_cohorts.py` 至 `scripts/06_generate_figures.R`。）

## 核心结论摘要

1. **总体裁决**：在 4 个 Bulk RNA-seq 队列（1,886 例 AML）+ 9 套单细胞图谱（204,681 个恶性细胞 + 41,618 个正常免疫细胞，73 例患者）+ 3 个成人临床生存队列中，**“ncRNA 调控突变/融合驱动基因 mRNA 表达量 → 改变胞内信号 → 决定预后”的经典假说总体并不成立**。
2. **第一道断点（预后链断裂）**：`NPM1`（$n=270$, Meta-HR = 1.033, $p=0.693$）、`TP53`（$n=82$, Meta-HR = 0.881, $p=0.271$）、`MYH11`（$n=57$, Meta-HR = 0.913, $p=0.743$）、`CBFB`（Meta-HR = 1.489, $p=0.144$）、`RUNX1`（$n=27$, Meta-HR = 1.017, $p=0.976$）的表达量本身均不显著预测 OS。
3. **第二道断点（四大混杂导致 Bulk ncRNA 筛选大量假阳性）**：
   - 假基因跨比对伪影（如 BeatAML2 `NPM1`-mut 中 1,044 个假基因，首位 `NPM1P27`, $\rho=0.943$）；
   - 基因组突变类型与拷贝数混杂（`TP53` 截短/剪接 NMD 与 `del(17p)` 使 `TP53` mRNA 下降 ~2 倍；`TP53` 全部 28 个 Bulk 稳健候选在单细胞同态内存活数为 **0**）；
   - 上游主程序共转录（`NPM1`-mut 中 `GAS5`/`ZFAS1`/`SNHG6`/`SNHG8`/`DANCR` 控制 `MYC_TARGETS_V1` + `Ribosome` 后相关性大面积坍塌，`DANCR` 从 $+0.658$ 反转至 $-0.121$）；
   - 正常免疫细胞污染（如 `LINC00649` 在 `NPM1`-mut 正常免疫细胞比恶性细胞高 3.8 倍；`LINC-PINT` 在 `TP53`-mut 正常免疫细胞高 3.1 倍）。
4. **单细胞同态真正存活的少数信号与非驱动中介预后轴**：
   - `NPM1`-mut：`NEAT1` 在 43 例患者 191 个同态单元中与 `NPM1` 强负相关（$\rho_{\text{MC}} = -0.330, p=5.4\times 10^{-19}$）且跨 3 队列预测不良 OS（Meta-HR = 1.219, $p=0.0128$），但校正 `NPM1` mRNA 后 HR 不衰减（1.261），反映的是核旁斑应激/静息态与核仁增殖态的拮抗；
   - `RUNX1-RUNX1T1`：`FTX`（`RUNX1` & `RUNX1T1` 双向成立）、`MIR181A1HG`、`ENTPD1-AS1`、`KCNQ1OT1` 及 21q22 顺式邻域基因 `LINC00649` 在 Bulk 和单细胞同态内共同存活（而 Bulk 首位 `PROSER2-AS1` 在单细胞坍塌）；
   - `CBFB-MYH11`：驱动融合代理 `MYH11` 与 OS 无关（$p=0.318$），但异常重激活的 `HOXA10-AS`（Meta-HR = 2.309, $p=0.0008, \text{FDR}=0.048$；BeatAML2 Log-rank $p=0.0040$）与 `PI3K/AKT/mTOR`、`SIG_HOXA_MEIS1`、`TGFb` 显著区分预后，且完全不依赖 `CBFB`/`MYH11` 表达量中介。

## 图表清单

- [Fig1_Driver_Specificity_and_Signaling.png](figures/Fig1_Driver_Specificity_and_Signaling.png)
- [Fig2_Bulk_to_SC_Attrition_and_Confounders.png](figures/Fig2_Bulk_to_SC_Attrition_and_Confounders.png)
- [Fig3_SingleCell_CellSource_and_LINC00649_Case.png](figures/Fig3_SingleCell_CellSource_and_LINC00649_Case.png)
- [Fig4_Survival_Forest_and_Mediation.png](figures/Fig4_Survival_Forest_and_Mediation.png)
- 总表：[08_master_integrated_bulk_sc_survival.csv](tables/08_master_integrated_bulk_sc_survival.csv)
