# -*- coding: utf-8 -*-
"""双通路结果 → CSV"""
import csv, io

D = r'D:\workbuddy工作空间\03-数据'
rows = [['层级', '通路', '分析', '组/暴露', 'n', '对照 n', 'BW 均值 (g)', '效应 (g)', '95CI 下限', '95CI 上限',
         'Cohen d', 'p', '备注']]
R = rows.append

# ---- 第三层 CHNN 四组 ----
R(['第三层 CHNN', '双通路', '四组-参照', '两者皆无', 268, None, 1416.5, None, None, None, None, None, 'SD 348.6'])
R(['第三层 CHNN', '↑ 糖尿病', '四组-暴露', '仅糖尿病', 41, 268, 1561.0, 144.5, 37.5, 251.4, 0.419, 0.0085, 'SD 321.7'])
R(['第三层 CHNN', '↓ 高血压/PE', '四组-暴露', '仅高血压/PE', 56, 268, 1231.7, -184.8, -262.1, -107.5, -0.554, 4.10e-06, 'SD 248.4'])
R(['第三层 CHNN', '双通路', '四组-兼有', '两者兼有', 19, 268, 1445.5, 29.0, -114.7, 172.8, 0.084, 0.69,
   '★ 回到参照水平；SD 305.9'])
R(['第三层 CHNN', '双通路', '兼有 vs 仅DM', '两者兼有 vs 仅糖尿病', 19, 41, None, -115.4, -284.6, 53.7, None, 0.186,
   '不可区分（功效限制）'])
R(['第三层 CHNN', '双通路', '兼有 vs 仅HTN', '两者兼有 vs 仅高血压/PE', 19, 56, None, 213.8, 61.7, 366.0, None, 0.007,
   '可区分'])
R(['第三层 CHNN', '双通路', '同时纳入模型', '糖尿病', None, None, None, 146.0, 68.1, 224.0, None, 0.00024, '+批次+性别+胎龄，n=373'])
R(['第三层 CHNN', '双通路', '同时纳入模型', '高血压/PE', None, None, None, -261.5, -333.8, -189.1, None, 1.38e-12, '+批次+性别+胎龄'])
R(['第三层 CHNN', '★ 对比检验', 'HTN − DM', '两通路差', None, None, None, -407.5, -512.1, -302.9, None, 2.29e-14,
   'z=-7.63（主检验之一）'])
R(['第三层 CHNN', '双通路', 'dm × htn 交互', '交互项', None, None, None, 198.5, None, None, None, 0.031,
   'SE 91.8；边缘显著'])
R(['第三层 CHNN', '双通路', '相加性检验', '残差', None, None, None, 69.4, None, None, None, None,
   '相加预期 -40.4 g vs 实测 +29.0 g'])
R(['第三层 CHNN', '↑ 糖尿病', '分层 28-31w', 'Diabetics', 57, 275, None, 95.0, None, None, 0.324, 0.026, ''])
R(['第三层 CHNN', '↓ 高血压/PE', '分层 28-31w', 'HypertensionPreclampsia', 73, 258, None, -234.0, None, None, -0.841, 0.000,
   '★ 同一层内两通路同时显著且方向相反'])
R(['第三层 CHNN', '双通路', '分层 <28w', '两个暴露', 5, None, None, None, None, None, None, None,
   'DM n=3、HTN n=2 → 不可推断'])

# ---- 第二层 MIMIC-III ----
R(['第二层 MIMIC-III', '↑ 糖尿病', '粗（主）', 'ICD-9 775.0', 149, 4799, 3104, 702.1, 541.3, 862.8, 0.758, 0.0000, ''])
R(['第二层 MIMIC-III', '↑ 糖尿病', '+胎龄层+性别+年份', 'ICD-9 775.0', None, None, None, 491.0, 371.8, 610.1, None, 6.68e-16, 'n=4504'])
R(['第二层 MIMIC-III', '↑ 糖尿病', '多重插补 M=20', 'ICD-9 775.0', None, None, None, 480.1, 324.3, 636.0, None, 3.51e-06,
   '完整病例高估 31.6%'])
R(['第二层 MIMIC-III', '↑ 糖尿病', 'IPW', 'ICD-9 775.0', None, None, None, 500.0, 338.2, 661.8, None, None,
   '与 MI 一致'])
R(['第二层 MIMIC-III', '↓ 高血压', '粗', 'ICD-9 760.0', 14, 4934, 1739, -686.6, -978.6, -394.6, -0.735, 4.17e-06, 'MDE 417 g'])
R(['第二层 MIMIC-III', '↓ 高血压', '+胎龄层+性别+年份', 'ICD-9 760.0', None, None, None, -281.8, -738.5, 174.8, None, 0.2264,
   '⚠ 衰减并转为不显著（与 CHNN 相反）'])
R(['第二层 MIMIC-III', '↓ 高血压', '分层 <28w', 'ICD-9 760.0', 2, 451, None, -6.0, None, None, None, None, 'MDE 188 g'])
R(['第二层 MIMIC-III', '↓ 高血压', '分层 33-36w', 'ICD-9 760.0', 3, 1621, None, -508.9, None, None, None, None, 'MDE 1206 g'])
R(['第二层 MIMIC-III', '↓ 高血压', '分层 28-32w / ≥37w', 'ICD-9 760.0', 1, 0, None, None, None, None, None, None,
   '样本为 0–1 例，不可用'])

# ---- 查全率对比 ----
R(['方法学', '查全率', '母亲高血压编码率', 'MIMIC-III 全部 NICU', 7992, None, None, 0.18, None, None, None, None, '14 例'])
R(['方法学', '查全率', '母亲高血压编码率', 'MIMIC-III 有早产编码', 3470, None, None, 0.40, None, None, None, None, '14 例'])
R(['方法学', '查全率', '母亲高血压编码率', 'MIMIC-III BW<1500g', 869, None, None, 0.69, None, None, None, None, '6 例'])
R(['方法学', '查全率', '母亲高血压编码率', 'CHNN（GA<32w 或 BW<1500g）', 384, None, None, 19.50, None, None, None, None,
   '75 例；★ 相差 28 倍'])
R(['方法学', '编码缺失', '642.x 妊娠期高血压', 'MIMIC-III 全库', 44, None, None, None, None, None, None, None,
   '但 NICU 中 0 例（全部记在成人母亲病案，无母子链接）'])

# ---- E 值 ----
R(['内部一致性', 'E 值', '糖尿病 → BW', '', None, None, None, None, None, None, 0.419, None, '近似 RR 1.46 → E = 2.29'])
R(['内部一致性', 'E 值', '高血压/PE → BW', '', None, None, None, None, None, None, 0.554, None, '近似 RR 1.66 → E = 2.70'])
R(['内部一致性', 'E 值', '两通路对比', '', None, None, None, None, None, None, 0.973, None,
   '近似 RR 2.42 → E = 4.28；排除共享混杂，不排除暴露特异混杂'])

with io.open(D + r'\SAP正式运行_双通路结果汇总.csv', 'w', encoding='utf-8-sig', newline='') as f:
    csv.writer(f).writerows(rows)
print('已写出 SAP正式运行_双通路结果汇总.csv（%d 行）' % len(rows))
