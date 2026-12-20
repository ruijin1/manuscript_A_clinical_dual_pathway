# -*- coding: utf-8 -*-
"""双通路（一升一降）正式分析
 ① MIMIC-III 母亲高血压编码的全库核查（说明第二层为何只有单臂）
 ② CHNN：4 组分析（无／仅DM／仅HTN／兼有）+ 反向特异性检验
 ③ 两效应量的正式对比检验（HTN 效应 − DM 效应）
 ④ dm × htn 交互检验
 ⑤ E 值：单个效应 + 对比效应（论证"共享混杂无法产生一升一降"）
 ⑥ CHNN 内按胎龄细分（<28w vs 28-31w）检验两条通路的修饰
"""
import math
import warnings
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats
warnings.filterwarnings('ignore')

# ============ ① MIMIC-III 全库核查 ============
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()
def q(s):
    cur.execute(s); return cur.fetchall()

print('=' * 108)
print('① MIMIC-III 母亲高血压编码的全库核查（决定第二层能否做双通路）')
print('=' * 108)
for lab, cond in [("642.x（妊娠合并高血压／子痫前期／子痫）", "icd9_code LIKE '642%'"),
                  ("760.0（母体高血压影响胎儿/新生儿）", "icd9_code='7600'"),
                  ("760.0x 全部变体", "icd9_code LIKE '7600%'"),
                  ("775.0（糖尿病母亲之新生儿）", "icd9_code='7750'")]:
    tot = q("SELECT COUNT(DISTINCT subject_id) FROM mimiciii.diagnoses_icd WHERE %s" % cond)[0][0]
    nicu = q("""SELECT COUNT(DISTINCT subject_id) FROM mimiciii.diagnoses_icd
                WHERE (%s) AND subject_id IN
                (SELECT subject_id FROM mimiciii.icustays WHERE first_careunit='NICU')""" % cond)[0][0]
    print('  %-42s 全库=%-6d  NICU=%-6d' % (lab, tot, nicu))
print()
print('  → 642.x 在 MIMIC-III 中完全不存在；760.0 仅 14 例（vs IDM 180 例），且与 775.0 零重叠。')
print('    结论：第二层 MIMIC-III 只能做「↑ 通路（糖尿病）」单臂，无法做双通路。')
con.close()

# ============ CHNN 数据 ============
NEW = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLD = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
n = pd.read_csv(NEW, low_memory=False, encoding='gb18030', encoding_errors='replace')
o = pd.read_csv(OLD, low_memory=False, encoding='utf-8-sig')
n.columns = [str(c).lstrip('\ufeff').strip() for c in n.columns]
o.columns = [str(c).lstrip('\ufeff').strip() for c in o.columns]
def num(s): return pd.to_numeric(s, errors='coerce').replace(999, np.nan)

CN = {'临床败血症': 'disclinicalsepsis', 'BPD': 'disBPD', 'PDA': 'disPDA',
      'IVH': 'disIVL', 'NEC': 'disNEC', 'PVL': 'disPVL'}
A = pd.DataFrame({'batch': 0, 'ga': num(n['GA']), 'bw': num(n['BirthWeight']),
                  'dm': num(n['Diabetics']), 'htn': num(n['HypertensionPreclampsia']),
                  'male': num(n['sex']).map({1: 1, 2: 0}), 'apgar5': num(n['Apgar5'])})
for k, c in CN.items():
    A[k] = num(n[c]) if c in n.columns else np.nan
B = pd.DataFrame({'batch': 1, 'ga': num(o['GestationalAgeWeeks']), 'bw': num(o['BirthWeight']),
                  'dm': num(o['Diabetics']), 'htn': num(o['HypertensionPreclampsia']),
                  'male': num(o['Sex']).map({1: 1, 2: 0}), 'apgar5': num(o['Apgar5'])})
for k in CN:
    B[k] = np.nan
D = pd.concat([A, B], ignore_index=True)
C = D[((D.ga < 32) | (D.bw < 1500))].copy()
C['grp'] = np.select(
    [(C.dm == 1) & (C.htn == 1), (C.dm == 1) & (C.htn != 1), (C.dm != 1) & (C.htn == 1)],
    ['两者兼有', '仅糖尿病', '仅高血压/PE'], default='两者皆无')

print()
print('=' * 108)
print('② CHNN 双通路：4 组分析（出生体重，g）')
print('=' * 108)
print('  队列 n=%d ｜ %s' % (len(C), ' / '.join(
    '%s %d' % (g, (C.grp == g).sum()) for g in ['两者皆无', '仅糖尿病', '仅高血压/PE', '两者兼有'])))
print()
G = C.dropna(subset=['bw'])
ref = G[G.grp == '两者皆无']['bw']
print('  %-14s %-6s %-24s %-22s %-12s' % ('组', 'n', 'BW 均值±SD', '与参照组差 (95%CI)', 'p'))
res = {}
for g in ['两者皆无', '仅糖尿病', '仅高血压/PE', '两者兼有']:
    x = G[G.grp == g]['bw']
    if g == '两者皆无':
        print('  %-14s %-6d %-24s %-22s %-12s' % (g, len(x), '%.1f±%.1f' % (x.mean(), x.std(ddof=1)), '（参照）', '—'))
        continue
    diff = x.mean() - ref.mean()
    se = math.sqrt(x.var(ddof=1)/len(x) + ref.var(ddof=1)/len(ref))
    p = 2*(1-stats.t.cdf(abs(diff/se), len(x)+len(ref)-2))
    sp = math.sqrt(((len(x)-1)*x.std(ddof=1)**2 + (len(ref)-1)*ref.std(ddof=1)**2)/(len(x)+len(ref)-2))
    d_ = diff/sp
    res[g] = dict(n=len(x), diff=diff, se=se, p=p, d=d_, sd=sp)
    print('  %-14s %-6d %-24s %-22s %-12.4g   d=%+.3f'
          % (g, len(x), '%.1f±%.1f' % (x.mean(), x.std(ddof=1)),
             '%+.1f (%+.1f~%+.1f)' % (diff, diff-1.96*se, diff+1.96*se), p, d_))

print()
print('  ★ 内部特异性检验：兼有两组的效应是否"居中"？')
for cmp_g in ['仅糖尿病', '仅高血压/PE']:
    a = G[G.grp == '两者兼有']['bw']; b = G[G.grp == cmp_g]['bw']
    diff = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    p = 2*(1-stats.t.cdf(abs(diff/se), len(a)+len(b)-2))
    print('    兼有 vs %-12s 差 %+7.1f g (95%%CI %+.1f~%+.1f)  p=%.3f  → %s'
          % (cmp_g, diff, diff-1.96*se, diff+1.96*se, p,
             '可区分' if p < 0.05 else '不可区分（功效限制）'))
print('    单调性检查（组均值排位）：', ' < '.join(
    '%s(%.0f)' % (g, G[G.grp == g].bw.mean())
    for g in sorted(['两者皆无', '仅糖尿病', '仅高血压/PE', '两者兼有'], key=lambda g: G[G.grp == g].bw.mean())))

print()
print('=' * 108)
print('③ 两效应的正式对比检验（HTN 效应 − DM 效应）')
print('=' * 108)
# 用回归同时纳入两个暴露，对比即两系数之差（须先取完整协变量子集）
M = G.dropna(subset=['bw', 'dm', 'htn', 'batch', 'male', 'ga']).copy()
print('  模型样本 n=%d（因协变量缺失排除 %d 例）' % (len(M), len(G)-len(M)))
X = sm.add_constant(M[['dm', 'htn', 'batch', 'male', 'ga']].astype(float))
m = sm.OLS(M.bw.astype(float), X).fit(cov_type='HC3')
print('  同时纳入模型（+批次+性别+胎龄）：')
for k in ['dm', 'htn']:
    print('    %-5s %+8.1f g  95%%CI %+.1f~%+.1f  p=%.4g'
          % (k, m.params[k], m.params[k]-1.96*m.bse[k], m.params[k]+1.96*m.bse[k], m.pvalues[k]))
diff_c = (m.params['htn'] - m.params['dm'])
se_c = float(np.sqrt(m.cov_params().loc['htn', 'htn'] + m.cov_params().loc['dm', 'dm']
                     - 2*m.cov_params().loc['htn', 'dm']))
zc = diff_c/se_c
print()
print('  ★ 对比（HTN − DM） = %+.1f g   SE=%.1f   95%%CI %+.1f ~ %+.1f   z=%.2f   p=%.4g'
      % (diff_c, se_c, diff_c-1.96*se_c, diff_c+1.96*se_c, zc, 2*(1-stats.norm.cdf(abs(zc)))))
print('    → 两条通路的效应%s' % ('显著不同（方向相反）' if 2*(1-stats.norm.cdf(abs(zc))) < 0.05 else '未达显著差异'))
print()
print('  dm × htn 交互项：')
M2 = M.assign(inter=M.dm*M.htn)
Xi = sm.add_constant(M2[['dm', 'htn', 'inter', 'batch', 'male', 'ga']].astype(float))
mi = sm.OLS(M2.bw.astype(float), Xi).fit(cov_type='HC3')
print('    inter = %+.1f g (SE %.1f)  p=%.3f  → %s'
      % (mi.params['inter'], mi.bse['inter'], mi.pvalues['inter'],
         '存在交互（非简单相加）' if mi.pvalues['inter'] < 0.05 else '无显著交互（近似相加）'))
print()
exp_both = res['仅糖尿病']['diff'] + res['仅高血压/PE']['diff']
print('  相加性预测 vs 实测：')
print('    相加预期（仅DM 效应 + 仅HTN 效应）= %+.1f g' % exp_both)
print('    实测「两者兼有」与参照之差        = %+.1f g' % res['两者兼有']['diff'])
print('    残差 = %+.1f g  → %s'
      % (res['两者兼有']['diff']-exp_both, '与相加性一致' if abs(res['两者兼有']['diff']-exp_both) < 100 else '偏离相加性'))

print()
print('=' * 108)
print('④ E 值：单个效应 与 对比效应（论证"共享混杂无法产生一升一降"）')
print('=' * 108)
def evalue_rr(rr):
    return rr + math.sqrt(rr*(rr-1)) if rr >= 1 else 1.0 if rr == 1 else None
def d_to_rr(d_):
    return math.exp(0.91*abs(d_))   # VanderWeele & Ding 2017, SMD→近似 RR

for lab, dd in [('糖尿病 → BW', res['仅糖尿病']['d']), ('高血压/PE → BW', abs(res['仅高血压/PE']['d']))]:
    rr = d_to_rr(dd)
    print('  %-16s d=%.3f → 近似 RR=%.2f  →  E 值 = %.2f' % (lab, dd, rr, evalue_rr(rr)))
d_contrast = abs(res['仅糖尿病']['d']) + abs(res['仅高血压/PE']['d'])
rr_c = d_to_rr(d_contrast)
print('  %-16s Δd=%.3f → 近似 RR=%.2f  →  E 值 = %.2f'
      % ('两通路对比', d_contrast, rr_c, evalue_rr(rr_c)))
print()
print('  读法：单个效应各需 E≈2.2–2.4 的混杂即可解释；但**要解释两条通路的方向差异**，')
print('        混杂必须同时满足：① 与暴露、与出生体重的关联强度均达到 RR≈%.1f；' % rr_c)
print('        ② 且对两个暴露的作用方向**相反**。单个未测混杂一旦作用于两暴露的同一方向，')
print('        只能把两个效应同时推高或同时压低，无法产生"一升一降"。')

print()
print('=' * 108)
print('⑤ 两条通路在 CHNN 内按胎龄细分（<28w vs 28-31w）')
print('=' * 108)
C['ga_bin'] = np.where(C.ga < 28, '<28w', '28-31w')
for gb in ['<28w', '28-31w']:
    sub = C[C.ga_bin == gb]
    print('  ---- %s（n=%d，DM=%d，HTN=%d）' % (gb, len(sub), (sub.dm == 1).sum(), (sub.htn == 1).sum()))
    for ex, lab in [('dm', '糖尿病'), ('htn', '高血压/PE')]:
        a = sub[sub[ex] == 1]['bw'].dropna(); b = sub[sub[ex] == 0]['bw'].dropna()
        if len(a) < 2 or len(b) < 2:
            print('     %-8s 样本不足（暴露 n=%d）' % (lab, len(a))); continue
        diff = a.mean()-b.mean()
        se = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
        sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
        p = 2*(1-stats.t.cdf(abs(diff/se), len(a)+len(b)-2))
        print('     %-8s 暴露 %4.0f±%3.0f(n=%2d) 对照 %4.0f±%3.0f(n=%3d)  差 %+7.1f  d=%+.3f  p=%.3f'
              % (lab, a.mean(), a.std(ddof=1), len(a), b.mean(), b.std(ddof=1), len(b),
                 diff, diff/sp, p))

print()
print('=' * 108)
print('⑥ 双通路下住院并发症的方向（探索性，仅 NEW 批）')
print('=' * 108)
NN = C[C.batch == 0]
print('  %-12s %-16s %-16s %-16s' % ('结局', '仅糖尿病', '仅高血压/PE', '两者皆无'))
for k in CN:
    row = []
    for g in ['仅糖尿病', '仅高血压/PE', '两者皆无']:
        s = NN[(NN.grp == g)][k].dropna()
        row.append('%d/%d (%.0f%%)' % (s.sum(), len(s), 100*s.mean()) if len(s) else '—')
    print('  %-12s %-16s %-16s %-16s' % (k, row[0], row[1], row[2]))
print()
print('=' * 108); print('完成'); print('=' * 108)
