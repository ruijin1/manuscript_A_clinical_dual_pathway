# -*- coding: utf-8 -*-
"""CHNN NEW+OLD 合并队列（GA<32w 或 BW<1500g）的暴露-结局效应估计"""
import warnings
import math
import pandas as pd
import numpy as np
from scipy import stats
warnings.filterwarnings('ignore')

NEW = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLD = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
n = pd.read_csv(NEW, low_memory=False, encoding='gb18030', encoding_errors='replace')
o = pd.read_csv(OLD, low_memory=False, encoding='utf-8-sig')
n.columns = [str(c).lstrip('\ufeff').strip() for c in n.columns]
o.columns = [str(c).lstrip('\ufeff').strip() for c in o.columns]


def num(s):
    return pd.to_numeric(s, errors='coerce').replace(999, np.nan)


print('=' * 100)
print('OLD 批 GA 两列核对')
print('=' * 100)
for c in ['GA', 'GestationalAgeDays', 'GestationalAgeWeeks']:
    if c in o.columns:
        v = pd.to_numeric(o[c], errors='coerce')
        print('  %-22s min=%-7.1f max=%-7.1f 中位=%-7.1f' % (c, v.min(), v.max(), v.median()))

A = pd.DataFrame({
    'batch': 'NEW', 'ga_w': num(n['GA']), 'bw': num(n['BirthWeight']),
    'dm': num(n['Diabetics']), 'htn': num(n['HypertensionPreclampsia']),
    'male': num(n['sex']).map({1: 1, 2: 0}), 'apgar5': num(n['Apgar5']),
})
ga_old = num(o['GestationalAgeWeeks']) if 'GestationalAgeWeeks' in o.columns else None
if ga_old is None or ga_old.notna().sum() < 50:
    ga_old = num(o['GA']) / 7.0
B = pd.DataFrame({
    'batch': 'OLD', 'ga_w': ga_old, 'bw': num(o['BirthWeight']),
    'dm': num(o['Diabetics']), 'htn': num(o['HypertensionPreclampsia']),
    'male': num(o['Sex']).map({1: 1, 2: 0}), 'apgar5': num(o['Apgar5']),
})
D = pd.concat([A, B], ignore_index=True)
print()
print('  合并前  NEW n=%d  OLD n=%d' % (len(A), len(B)))
M = (D.ga_w < 32) | (D.bw < 1500)
C = D[M].copy()
print('  纳入标准 (GA<32w 或 BW<1500g)：合并队列 n=%d' % len(C))
print('    %-5s n=%-4d  GA %.1f±%.1f 周  BW %.0f±%.0f g  DM=%d  HTN=%d' %
      ('NEW', (C.batch == 'NEW').sum(), C[C.batch == 'NEW'].ga_w.mean(),
       C[C.batch == 'NEW'].ga_w.std(), C[C.batch == 'NEW'].bw.mean(),
       C[C.batch == 'NEW'].bw.std(), (C[C.batch == 'NEW'].dm == 1).sum(),
       (C[C.batch == 'NEW'].htn == 1).sum()))
print('    %-5s n=%-4d  GA %.1f±%.1f 周  BW %.0f±%.0f g  DM=%d  HTN=%d' %
      ('OLD', (C.batch == 'OLD').sum(), C[C.batch == 'OLD'].ga_w.mean(),
       C[C.batch == 'OLD'].ga_w.std(), C[C.batch == 'OLD'].bw.mean(),
       C[C.batch == 'OLD'].bw.std(), (C[C.batch == 'OLD'].dm == 1).sum(),
       (C[C.batch == 'OLD'].htn == 1).sum()))
print('    %-5s n=%-4d  GA %.1f±%.1f 周  BW %.0f±%.0f g  DM=%d  HTN=%d' %
      ('合计', len(C), C.ga_w.mean(), C.ga_w.std(), C.bw.mean(), C.bw.std(),
       (C.dm == 1).sum(), (C.htn == 1).sum()))


def eff(d, expo, out, lab):
    g = d.dropna(subset=[expo, out])
    a = g[g[expo] == 1][out]
    b = g[g[expo] == 0][out]
    if len(a) < 2 or len(b) < 2:
        return
    diff = a.mean() - b.mean()
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    se = math.sqrt(a.std(ddof=1)**2/len(a) + b.std(ddof=1)**2/len(b))
    t = diff/se
    p = 2*(1-stats.t.cdf(abs(t), len(a)+len(b)-2))
    d_ = diff/sp
    sed = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + d_**2/(2*(len(a)+len(b))))
    print('  %-26s 暴露 n=%-3d %8.1f±%.1f   对照 n=%-3d %8.1f±%.1f   差 %+8.1f  d=%+.3f  p=%.4f'
          % (lab, len(a), a.mean(), a.std(ddof=1), len(b), b.mean(), b.std(ddof=1),
             diff, d_, p))
    return diff, se, d_, sed, len(a), len(b)


print()
print('=' * 100)
print('一、小批量与合并队列对照（出生体重 g）')
print('=' * 100)
print('  ---- 仅 NEW 批（前几轮口径）')
NEW_ONLY = C[C.batch == 'NEW']
r_new = eff(NEW_ONLY, 'dm', 'bw', '母亲糖尿病 -> 出生体重')
eff(NEW_ONLY, 'htn', 'bw', '母亲高血压/PE -> 出生体重')
print('  ---- NEW + OLD 合并（本 SAP 口径）')
r_all = eff(C, 'dm', 'bw', '母亲糖尿病 -> 出生体重')
r_htn = eff(C, 'htn', 'bw', '母亲高血压/PE -> 出生体重')

print()
print('=' * 100)
print('二、合并队列（出生体重）与 MIMIC-III <32w 层的跨队列合并')
print('=' * 100)
d_m, se_dm = 0.637, 0.238                     # MIMIC-III <32w
print('  MIMIC-III <32w      : d=%+.3f (SE %.3f)  [n_IDM=18]' % (d_m, se_dm))
if r_all:
    _, _, d_c, se_dc, na, nb = r_all
    print('  CHNN 合并队列       : d=%+.3f (SE %.3f)  [n_DM=%d, n_非=%d]' % (d_c, se_dc, na, nb))
    w1, w2 = 1/se_dm**2, 1/se_dc**2
    dp = (d_m*w1 + d_c*w2)/(w1+w2)
    sep = 1/math.sqrt(w1+w2)
    Q = w1*(d_m-dp)**2 + w2*(d_c-dp)**2
    print('  → 固定效应合并      : d=%+.3f (SE %.3f)  95%%CI %+.3f ~ %+.3f  p=%.4f'
          % (dp, sep, dp-1.96*sep, dp+1.96*sep, 2*(1-stats.norm.cdf(abs(dp/sep)))))
    print('    Cochran Q=%.3f (df=1) p=%.3f -> %s'
          % (Q, 1-stats.chi2.cdf(Q, 1), '存在异质性' if Q > 3.84 else '无显著异质性'))

print()
print('=' * 100)
print('三、合并队列的功效改善（出生体重，80% power）')
print('=' * 100)
K = 1.95996 + 0.84162
for tag, n1, n2, sd in [('仅 NEW', 40, 185, 347.0), ('NEW+OLD', 60, 324, 347.0)]:
    mde = K*sd*math.sqrt(1/n1 + 1/n2)
    print('  %-10s 暴露 n=%-3d 对照 n=%-3d  SD=%.0f g  ->  MDE = %.1f g' % (tag, n1, n2, sd, mde))
print('  实测 CHNN 差值：%s' % ('%.1f g' % r_all[0] if r_all else '-'))
print('  MIMIC-III ' + '>=32w 层实测：+505.8 g')
print()
print('=' * 100)
print('四、合并队列的胎龄效应（母亲糖尿病对胎龄）')
print('=' * 100)
eff(C, 'dm', 'ga_w', '母亲糖尿病 -> 胎龄(周)')
eff(C, 'htn', 'ga_w', '母亲高血压/PE -> 胎龄(周)')
print()
print('=' * 100); print('完成'); print('=' * 100)
