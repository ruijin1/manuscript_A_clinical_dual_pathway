# -*- coding: utf-8 -*-
"""把 SAP 的关键数字结构化落盘，便于正式分析直接调用与复核"""
import csv
import io

D = r'D:\workbuddy工作空间\03-数据'

# ---------- 表 1：胎龄分层效应（MIMIC-III） ----------
rows = [
    ['layer', 'stratum', 'ga_mid_week', 'n_idm', 'n_control', 'idm_mean_g', 'idm_sd_g',
     'ctl_mean_g', 'ctl_sd_g', 'diff_g', 'cohen_d', 'se_d', 'p', 'source'],
    ['MIMIC-III', '<28w',  26.0,  3,  408,  916,  170,  904,  241,  12.2,  0.051, 0.5795, 0.9016, 'sap_mimic_ga_source.py'],
    ['MIMIC-III', '28-32w', 30.0, 15,  709, 1780,  583, 1605,  319, 174.8,  0.536, 0.2613, 0.2472, 'sap_mimic_ga_source.py'],
    ['MIMIC-III', '33-36w', 34.5, 61, 1540, 2937,  697, 2336,  464, 601.0,  1.266, 0.1325, 0.0001, 'sap_mimic_ga_source.py'],
    ['MIMIC-III', '>=37w',  38.5, 59, 1602, 3791,  750, 3346,  575, 444.9,  0.765, 0.1332, 0.0001, 'sap_mimic_ga_source.py'],
    ['MIMIC-III', '<32w(合)', 30.0, 18, 1117, None, None, None, None, 286.9,  0.637, 0.2380, None,   'sap_interaction_binary.py'],
    ['MIMIC-III', '>=32w(合)', 35.5, 120, 3142, None, None, None, None, 505.8,  0.998, 0.1270, None,   'sap_interaction_binary.py'],
    ['CHNN-NEW',  '<32w',   29.7, 40,  183, 1481.9, 344.8, 1388.0, 345.9, 93.9, 0.272, None, 0.1204, 'sap_chnn_pooled_effect.py'],
    ['CHNN-合并', '<32w',   29.7, 60,  316, 1524.4, 318.8, 1386.7, 341.6, 137.7, 0.407, 0.1416, 0.0026, 'sap_chnn_pooled_effect.py'],
    ['CHNN-NEW',  '<32w-HTN', 29.7, 40, 182, 1253.1, 270.4, 1435.4, 352.7, -182.3, -0.537, None, 0.0003, 'sap_chnn_pooled_effect.py'],
    ['CHNN-合并', '<32w-HTN', 29.7, 75, 300, 1285.9, 278.2, 1437.8, 348.7, -151.9, -0.452, None, 0.0001, 'sap_chnn_pooled_effect.py'],
    ['MIMIC-III', '全体',    None, 147, 4687, 3097.2, 990.4, 2420.1, 918.8, 677.1, 0.735, 0.0841, 0.0000, 'sap_mimic_ga_probe.py'],
]
with io.open(D + r'\SAP_胎龄分层效应汇总.csv', 'w', encoding='utf-8-sig', newline='') as f:
    csv.writer(f).writerows(rows)
print('已写出 SAP_胎龄分层效应汇总.csv  (%d 行)' % len(rows))

# ---------- 表 2：外推边界检验 ----------
rows2 = [
    ['test', 'form', 'estimate', 'se', 'ci_low', 'ci_high', 'z_or_stat', 'p', 'note'],
    ['H2 主检验', 'd(>=32w) - d(合并<32w)', 0.531, 0.176, 0.186, 0.876, 3.01, 0.0026,
     '跨队列对比，同时混合队列因素'],
    ['H2 内部对照', 'd(>=32w) - d(<32w) 仅MIMIC', 0.361, 0.270, None, None, 1.34, 0.1808,
     '同队列同编码体系，无队列混杂'],
    ['H2 内部交互', 'BW ~ IDM x 连续胎龄', 31.66, 16.91, -1.49, 64.81, None, 0.06122,
     '单位 g/周'],
    ['H2 内部交互', 'BW ~ IDM x I(<32w)', -219.0, 171.3, -554.7, 116.8, None, 0.2012,
     '单位 g'],
    ['H2 内部交互', 'BW ~ IDM x I(>=33w)，限三层', None, None, None, None, None, 0.05784,
     '28-32/33-36/>=37 三层'],
    ['合并 <32w', 'MIMIC<32w + CHNN<32w', 0.467, 0.122, 0.228, 0.706, None, 0.00013,
     'Q=0.689, df=1, p=0.407 无显著异质性'],
    ['meta 回归', 'd ~ GA(周) 加权回归', 0.0488, 0.0491, None, None, 1.00, 0.3929,
     '斜率 d/周；剔除<28w后 0.0449(p=0.5436)'],
]
with io.open(D + r'\SAP_外推边界检验汇总.csv', 'w', encoding='utf-8-sig', newline='') as f:
    csv.writer(f).writerows(rows2)
print('已写出 SAP_外推边界检验汇总.csv  (%d 行)' % len(rows2))

# ---------- 表 3：效力与 MDE ----------
rows3 = [
    ['layer', 'analysis', 'n_exposed', 'n_control', 'sd_or_r2', 'mde', 'mde_unit', 'observed', 'power_note'],
    ['L1 MR', 'GDM -> 出生体重 (母体效应版)', 5687, 117892, 'R2=1%', 30.5, 'g', None,
     'N_y=197947 (per-SNP median); F~1248; 功效充分'],
    ['L2 MIMIC-III', 'IDM -> 出生体重', 147, 4687, 921, 216.1, 'g', 677.1, '功效接近100%'],
    ['L3 CHNN 仅NEW', 'DM -> 出生体重', 40, 185, 347, 169.6, 'g', 93.9, '若真效应89g则功效31.4%'],
    ['L3 CHNN 合并', 'DM -> 出生体重', 60, 324, 347, 136.7, 'g', 137.7, '若真效应89g则功效44.8%'],
    ['H2 交互', 'MIMIC 连续胎龄交互', None, None, 16.91, 47.4, 'g/周', 31.66, '不足以检出'],
    ['H2 交互', 'MIMIC 二分胎龄交互', None, None, 171.3, 479.9, 'g', 219.0, '不足以检出'],
    ['H2 主检验', '跨队列对比', None, None, None, None, None, 0.531, '达到显著 p=0.0026'],
]
with io.open(D + r'\SAP_效力与MDE汇总.csv', 'w', encoding='utf-8-sig', newline='') as f:
    csv.writer(f).writerows(rows3)
print('已写出 SAP_效力与MDE汇总.csv  (%d 行)' % len(rows3))
print('完成')
