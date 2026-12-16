from pathlib import Path
import pandas as pd

BASE = Path(r"D:\onedrive\03-仓储\09_大件")
PROC = Path("data/processed")

zeng_xl = BASE / "Zeng_2025_AML_21cohorts" / "非测序数据" / "原文及配套资料" / "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"
s7 = pd.read_excel(zeng_xl, sheet_name="S7 - scAML Patient Annotations")
s7["NPM1_mut"] = (s7["NPM1"].astype(str) == "MUT").astype(int)
s7["TP53_mut"] = (s7["TP53"].astype(str) == "MUT").astype(int)
s7["CBFB_MYH11"] = (s7["Key_Fusions"].astype(str) == "CBFB-MYH11").astype(int)
s7["RUNX1_RUNX1T1"] = (s7["Key_Fusions"].astype(str) == "RUNX1-RUNX1T1").astype(int)
s7["FLT3_ITD"] = (s7["FLT3_ITD"].astype(str) == "MUT").astype(int)
s7["DNMT3A_mut"] = (s7["DNMT3A"].astype(str) == "MUT").astype(int)
s7["IDH1_mut"] = (s7["IDH1"].astype(str) == "MUT").astype(int)
s7["IDH2_mut"] = (s7["IDH2"].astype(str) == "MUT").astype(int)
s7["KMT2A_r"] = (s7["Key_Fusions"].astype(str) == "MLL-r").astype(int)

keep = [
    "custombatch", "Study", "Sample_ID", "patientID", "Timepoint", "AgeGroup",
    "Differentiation_Pattern", "Hierarchy_Class", "Fusion", "Key_Fusions", "Key_Mutations", "del17_17p",
    "NPM1_mut", "TP53_mut", "CBFB_MYH11", "RUNX1_RUNX1T1",
    "FLT3_ITD", "DNMT3A_mut", "IDH1_mut", "IDH2_mut", "KMT2A_r"
]
s7[keep].to_csv(PROC / "zeng_sc_patient_annotations_expanded.csv", index=False)
print("Exported zeng_sc_patient_annotations_expanded.csv:", s7.shape)
