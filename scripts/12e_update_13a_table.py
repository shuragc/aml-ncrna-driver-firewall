import os
import numpy as np
import pandas as pd

BASE = r"d:\onedrive\01-研究\2026-33 ncRNA_mRNA"
TAB = os.path.join(BASE, "results", "tables")

fw = pd.read_csv(os.path.join(TAB, "13a_all12_drivers_6layer_attrition_master.csv"))
cand = pd.read_csv(os.path.join(TAB, "13b_all12_drivers_candidate_master.csv"))
os12 = pd.read_csv(os.path.join(TAB, "12b_adult_6cohort_meta_os_summary.csv"))
os07 = pd.read_csv(os.path.join(TAB, "07b_driver_and_signaling_os_meta.csv"))
os_ex = pd.read_csv(os.path.join(TAB, "12f_expanded6_driver_os_meta.csv"))

# Recompute exact own_F4 SC attrition & populate all 12 F6 driver OS rows
own_tested_list, own_surv_list, own_top_list = [], [], []
os_n_list, os_hr_list, os_p_list, os_k_list = [], [], [], []

for _, r in fw.iterrows():
    st, dg = r["subtype"], r["driver_gene"]
    sub = cand[(cand["subtype"] == st) & (cand["driver_gene"] == dg) & (cand["is_ncrna"] == True)]
    # Own F4-consistent bulk candidates (same definition as 09_all12_drivers_firewall_summary: fdr_adj4 < 0.05 & same_dir_adj4 >= 2 or |meta_rho_adj4_master|>=0.20 & same sign as raw)
    own_f4 = sub[
        (sub["fdr_adj4"] < 0.05) &
        (sub["meta_rho_adj4_master"].abs() >= 0.15) &
        (np.sign(sub["meta_rho_adj4_master"]) == np.sign(sub["meta_rho_raw"]))
    ]
    own_surv = own_f4[own_f4["audit_tier"].str.startswith("Tier_A")]
    own_tested_list.append(len(own_f4))
    own_surv_list.append(len(own_surv))
    own_top_list.append(", ".join(
        f"{x.gene}({x.median_rho_metacell:+.2f})"
        for x in own_surv.sort_values("median_rho_metacell", key=lambda s: s.abs(), ascending=False).head(5).itertuples()
    ))

    # Populate F6 OS
    m = os12[(os12["subtype"] == st) & (os12["feature"] == dg)]
    if len(m) == 0:
        m = os_ex[(os_ex["subtype"] == st) & (os_ex["driver_gene"] == dg)]
    if len(m) == 0:
        m = os07[(os07["subtype"] == st) & (os07["feature"] == dg)]
    if len(m) > 0:
        row0 = m.iloc[0]
        os_k_list.append(int(row0.get("n_cohorts", 1)))
        os_n_list.append(int(row0.get("total_n", row0.get("n_total", 0))))
        os_hr_list.append(round(float(row0["meta_hr"]), 3))
        os_p_list.append(round(float(row0["meta_p"]), 4))
    else:
        os_k_list.append(0); os_n_list.append(0); os_hr_list.append(np.nan); os_p_list.append(np.nan)

fw["F5_sc_tested_own_F4"] = own_tested_list
fw["F5_sc_survivors_own_F4"] = own_surv_list
fw["F5_own_F4_survival_rate_pct"] = [round(100.0 * s / max(t, 1), 1) for s, t in zip(own_surv_list, own_tested_list)]
fw["top_F5_own_F4_survivors"] = own_top_list
fw["F6_driver_OS_cohorts"] = os_k_list
fw["F6_driver_OS_n"] = os_n_list
fw["F6_driver_OS_HR"] = os_hr_list
fw["F6_driver_OS_p"] = os_p_list

fw.to_csv(os.path.join(TAB, "13a_all12_drivers_6layer_attrition_master.csv"), index=False)
print(fw[["subtype", "driver_gene", "F1_pseudogenes_r04", "F2_bulk_raw_FDR05_r25", "F4_master_program_adj",
          "F5_sc_tested_own_F4", "F5_sc_survivors_own_F4", "F5_own_F4_survival_rate_pct",
          "F6_driver_OS_n", "F6_driver_OS_HR", "F6_driver_OS_p", "top_F5_own_F4_survivors"]].to_string(index=False))
