# -*- coding: utf-8 -*-
"""按 SAP 冻结口径正式运行【第三层】CHNN
 Model 3A 粗 / 3B +批次 / 3C +批次+性别+胎龄 / 3D 胎龄作结局
 敏感性：仅 NEW 批；批次效应量对比
 并发症（仅 NEW 批）：logistic，全部 6 个结局
"""
import math
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm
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


CN = {'临床败血症': 'disclinicalsepsis', 'BPD': 'disBPD', 'PDA': 'disPDA',
      'IVH': 'disIVL', 'NEC': 'disNEC', 'PVL': 'disPVL'}

A = pd.DataFrame({'batch': 0, 'ga_w': num(n['GA']), 'bw': num(n['BirthWeight']),
                  'dm': num(n['Diabetics']), 'htn': num(n['HypertensionPreclampsia']),
                  'male': num(n['sex']).map({1: 1, 2: 0}), 'apgar5': num(n['Apgar5'])})
for k, c in CN.items():
    A[k] = num(n[c]) if c in n.columns else np.nan
B = pd.DataFrame({'batch': 1, 'ga_w': num(o['GestationalAgeWeeks']), 'bw': num(o['BirthWeight']),
                  'dm': num(o['Diabetics']), 'htn': num(o['HypertensionPreclampsia']),
                  'male': num(o['Sex']).map({1: 1, 2: 0}), 'apgar5': num(o['Apgar5'])})
for k in CN:
    B[k] = np.nan
D = pd.concat([A, B], ignore_index=True)
C = D[(D.ga_w < 32) | (D.bw < 1500)].copy()

print('=' * 104)
print('【第三层】CHNN  按 SAP v1.0 冻结口径（NEW + OLD 合并队列）')
print('=' * 104)
print('  纳入 (GA<32w 或 BW<1500g)：n=%d（NEW %d / OLD %d）'
      % (len(C), (C.batch == 0).sum(), (C.batch == 1).sum()))
print('  母亲糖尿病 %d ；母亲高血压/PE %d ；两者重叠 %d'
      % ((C.dm == 1).sum(), (C.htn == 1).sum(), ((C.dm == 1) & (C.htn == 1)).sum()))
print('  出生体重缺失 %d ；胎龄缺失 %d' % (C.bw.isna().sum(), C.ga_w.isna().sum()))


def desc(df, x, y, lab):
    g = df.dropna(subset=[x, y])
    a = g[g[x] == 1][y]; b = g[g[x] == 0][y]
    diff = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    dd = diff/sp
    sed = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + dd**2/(2*(len(a)+len(b))))
    p = 2*(1-stats.t.cdf(abs(diff/se), len(a)+len(b)-2))
    print('  %-30s 暴露 %7.1f±%5.1f(n=%2d)  对照 %7.1f±%5.1f(n=%3d)  '
          '差 %+7.1f (95%%CI %+.1f~%+.1f)  d=%+.3f  p=%.4g'
          % (lab, a.mean(), a.std(ddof=1), len(a), b.mean(), b.std(ddof=1), len(b),
             diff, diff-1.96*se, diff+1.96*se, dd, p))
    return dict(diff=diff, se=se, dd=dd, sed=sed, p=p, n1=len(a), n0=len(b))


def ols(df, x, y, covs, lab):
    g = df.dropna(subset=[x, y] + covs).copy()
    X = sm.add_constant(g[[x] + covs].astype(float))
    m = sm.OLS(g[y].astype(float), X).fit(cov_type='HC3')
    b, se = m.params[x], m.bse[x]
    print('  %-30s %+7.1f  95%%CI %+.1f~%+.1f  p=%.4g   n=%d  （R²=%.3f）'
          % (lab, b, b-1.96*se, b+1.96*se, m.pvalues[x], len(g), m.rsquared))
    return m


def run(expo, tag):
    print()
    print('--- %s -----------------------------------------------------------' % tag)
    desc(C, expo, 'bw', 'Model 3A 粗（BW, g）')
    ols(C, expo, 'bw', ['batch'], 'Model 3B  +批次')
    ols(C, expo, 'bw', ['batch', 'male', 'ga_w'], 'Model 3C  +批次+性别+胎龄')
    print('  批次效应检查（Model 3B 中 batch 系数）：')
    m = ols(C, expo, 'bw', ['batch'], '   [参照]')
    print('     batch 系数 = %+.1f g (95%%CI %+.1f ~ %+.1f) p=%.3f'
          % (m.params['batch'], m.params['batch']-1.96*m.bse['batch'],
             m.params['batch']+1.96*m.bse['batch'], m.pvalues['batch']))
    print('  平行分析：胎龄作结局')
    desc(C, expo, 'ga_w', '  %s -> 胎龄(周)' % tag.split(' ')[0])


run('dm', '母亲糖尿病 (Diabetics)  n=60')
run('htn', '母亲高血压/子痫前期 (HypertensionPreclampsia)  n=75')

print()
print('--- 敏感性：仅 NEW 批（n=%d）-----------------------------------------' % (C.batch == 0).sum())
NN = C[C.batch == 0]
for expo, tag in [('dm', '母亲糖尿病'), ('htn', '母亲高血压/PE')]:
    desc(NN, expo, 'bw', '%s -> BW (仅NEW)' % tag)

print()
print('--- 两个暴露同时纳入（敏感性）----------------------------------------')
g = C.dropna(subset=['bw', 'dm', 'htn'])
X = sm.add_constant(g[['dm', 'htn']].astype(float))
m = sm.OLS(g.bw.astype(float), X).fit(cov_type='HC3')
for k in ['dm', 'htn']:
    print('  %-6s %+7.1f g  95%%CI %+.1f~%+.1f  p=%.4g'
          % (k, m.params[k], m.params[k]-1.96*m.bse[k], m.params[k]+1.96*m.bse[k], m.pvalues[k]))

print()
print('=' * 104)
print('住院并发症（S3，仅 NEW 批，logistic；Bonferroni 阈值 0.05/6 = 0.0083）')
print('=' * 104)
print('  %-12s %-20s %-20s %-10s %-8s' % ('结局', '糖尿病组', '非糖尿病组', 'p', 'OR'))
for k in CN:
    if k not in NN.columns:
        continue
    g = NN.dropna(subset=[k, 'dm'])
    if g[k].sum() < 3:
        print('  %-12s 事件过少(=%d)，跳过' % (k, int(g[k].sum()))); continue
    X = sm.add_constant(g['dm'].astype(float))
    try:
        m = sm.Logit(g[k].astype(float), X).fit(disp=0)
        a, b = g[g.dm == 1], g[g.dm == 0]
        print('  %-12s %-20s %-20s %-10.4f %-8.2f'
              % (k, '%d/%d (%.1f%%)' % (a[k].sum(), len(a), 100*a[k].mean()),
                 '%d/%d (%.1f%%)' % (b[k].sum(), len(b), 100*b[k].mean()),
                 m.pvalues['dm'], math.exp(m.params['dm'])))
    except Exception as e:
        print('  %-12s 拟合失败 %s' % (k, type(e).__name__))

print()
print('=' * 104); print('完成'); print('=' * 104)
