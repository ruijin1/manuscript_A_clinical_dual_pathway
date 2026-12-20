# -*- coding: utf-8 -*-
"""按 SAP 冻结口径正式运行【第二层】MIMIC-III
 Model 2A 粗   BW ~ IDM
 Model 2B 调整 BW ~ IDM + 胎龄层 + 性别 + 入院年份
 Model 2C 分层 按胎龄层分别估计
 缺失敏感性：① 多重插补 M=20 (Rubin 合并) ② 逆概率加权 IPW
 次结局：巨大儿率；暴露放宽定义(775.0 + 648.0x + 648.8x)
"""
import math
import warnings
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats
from sklearn.experimental import enable_iterative_imputer  # noqa
from sklearn.impute import IterativeImputer
warnings.filterwarnings('ignore')

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')

SQL = f"""
WITH icu AS (SELECT subject_id, hadm_id, MIN(intime) AS intime FROM {S}icustays
             WHERE first_careunit='NICU' GROUP BY 1,2),
     icd AS (SELECT d.subject_id,
               MAX(CASE WHEN d.icd9_code IN ('76521','76522','76523','76524') THEN 1 ELSE 0 END) AS lt28,
               MAX(CASE WHEN d.icd9_code IN ('76525','76526') THEN 1 ELSE 0 END) AS w28_32,
               MAX(CASE WHEN d.icd9_code IN ('76527','76528') THEN 1 ELSE 0 END) AS w33_36,
               MAX(CASE WHEN d.icd9_code LIKE '7650%' THEN 1 ELSE 0 END) AS imm,
               MAX(CASE WHEN d.icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS any_pre
             FROM {S}diagnoses_icd d WHERE d.subject_id IN (SELECT subject_id FROM icu) GROUP BY 1),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     dx AS (SELECT subject_id,
               MAX(CASE WHEN icd9_code='7750' THEN 1 ELSE 0 END) AS idm,
               MAX(CASE WHEN icd9_code LIKE '6480%' OR icd9_code LIKE '6488%' THEN 1 ELSE 0 END) AS matdm,
               MAX(CASE WHEN icd9_code='7756' THEN 1 ELSE 0 END) AS hypo,
               MAX(CASE WHEN icd9_code='769'  THEN 1 ELSE 0 END) AS rds,
               MAX(CASE WHEN icd9_code LIKE '7721%' THEN 1 ELSE 0 END) AS ivh,
               MAX(CASE WHEN icd9_code LIKE '7775%' THEN 1 ELSE 0 END) AS nec,
               MAX(CASE WHEN icd9_code LIKE '7707%' THEN 1 ELSE 0 END) AS bpd,
               MAX(CASE WHEN icd9_code LIKE '763%' OR icd9_code LIKE '768%' THEN 1 ELSE 0 END) AS asph
             FROM {S}diagnoses_icd WHERE subject_id IN (SELECT subject_id FROM icu) GROUP BY 1),
     pt AS (SELECT subject_id, gender FROM {S}patients)
SELECT i.subject_id, i.hadm_id, EXTRACT(YEAR FROM i.intime) AS yr,
       COALESCE(dx.idm,0) AS idm, COALESCE(dx.matdm,0) AS matdm,
       b.bw_g, pt.gender,
       COALESCE(dx.hypo,0) AS hypo, COALESCE(dx.rds,0) AS rds,
       COALESCE(dx.ivh,0) AS ivh, COALESCE(dx.nec,0) AS nec,
       COALESCE(dx.bpd,0) AS bpd, COALESCE(dx.asph,0) AS asph,
       CASE WHEN COALESCE(s.lt28,0)=1 OR COALESCE(s.imm,0)=1 THEN 'lt28'
            WHEN COALESCE(s.w28_32,0)=1 THEN 'w28_32'
            WHEN COALESCE(s.w33_36,0)=1 THEN 'w33_36'
            WHEN COALESCE(s.any_pre,0)=1 THEN 'pre_other'
            ELSE 'term' END AS band
FROM icu i LEFT JOIN bw b ON b.subject_id=i.subject_id
           LEFT JOIN icd s ON s.subject_id=i.subject_id
           LEFT JOIN dx ON dx.subject_id=i.subject_id
           LEFT JOIN pt ON pt.subject_id=i.subject_id
"""
d = pd.read_sql(SQL, con)
con.close()
d['male'] = (d['gender'] == 'M').astype(float)
d['ga_mid'] = d['band'].map({'lt28': 26.0, 'w28_32': 30.0, 'w33_36': 34.5, 'term': 38.5})
d['band_ord'] = d['band'].map({'lt28': 1, 'w28_32': 2, 'w33_36': 3, 'pre_other': 4, 'term': 5})

print('=' * 104)
print('【第二层】MIMIC-III  按 SAP v1.0 冻结口径')
print('=' * 104)
print('  提取到 NICU 记录 n=%d ；IDM=%d' % (len(d), d.idm.sum()))
print('  出生体重可得：IDM %d/%d (%.1f%%)   非 IDM %d/%d (%.1f%%)'
      % (d[d.idm == 1].bw_g.notna().sum(), (d.idm == 1).sum(),
         100*d[d.idm == 1].bw_g.notna().mean(),
         d[d.idm == 0].bw_g.notna().sum(), (d.idm == 0).sum(),
         100*d[d.idm == 0].bw_g.notna().mean()))
A = d[d.bw_g.notna()].copy()
print('  主分析集合 n=%d（IDM %d / 非 IDM %d）' % (len(A), A.idm.sum(), (1-A.idm).sum()))


def eff(y, x, df, label):
    g = df.dropna(subset=[y, x])
    a = g[g[x] == 1][y]; b = g[g[x] == 0][y]
    if len(a) < 2 or len(b) < 2:
        print('  %-34s 样本不足' % label); return None
    diff = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
    dd = diff/sp
    sed = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + dd**2/(2*(len(a)+len(b))))
    t = diff/se
    p = 2*(1-stats.t.cdf(abs(t), len(a)+len(b)-2))
    print('  %-34s 暴露 %5.0f±%4.0f(n=%3d)  对照 %5.0f±%4.0f(n=%4d)  '
          '差 %+7.1f (95%%CI %+.1f~%+.1f)  d=%+.3f (%+.3f~%+.3f)  p=%.3g'
          % (label, a.mean(), a.std(ddof=1), len(a), b.mean(), b.std(ddof=1), len(b),
             diff, diff-1.96*se, diff+1.96*se, dd, dd-1.96*sed, dd+1.96*sed, p))
    return dict(label=label, n1=len(a), n0=len(b), m1=a.mean(), m0=b.mean(),
                diff=diff, se=se, d=dd, se_d=sed, p=p)


print()
print('--- Model 2A（主，粗模型）--------------------------------------------------')
r2a = eff('bw_g', 'idm', A, 'IDM -> 出生体重 (g)')
print('    MDE(80%%)=%.1f g ；功效≈100%%' % (2.8016*math.sqrt(
    A[A.idm == 1].bw_g.var(ddof=1)/A.idm.sum() + A[A.idm == 0].bw_g.var(ddof=1)/(1-A.idm).sum())))

print()
print('--- Model 2B（调整模型：+ 胎龄层 + 性别 + 入院年份）------------------------')
B = A[A.band != 'pre_other'].dropna(subset=['bw_g', 'ga_mid', 'male', 'yr']).copy()
X = pd.get_dummies(B[['idm', 'ga_mid', 'male', 'yr']], columns=['ga_mid'], drop_first=True, dtype=float)
X = sm.add_constant(X)
m2b = sm.OLS(B.bw_g.astype(float), X).fit(cov_type='HC3')
b, se = m2b.params['idm'], m2b.bse['idm']
print('  调整后 IDM 效应 = %+.1f g (95%%CI %+.1f ~ %+.1f)  p=%.4g   n=%d'
      % (b, b-1.96*se, b+1.96*se, m2b.pvalues['idm'], len(B)))
print('  （模型内胎龄层系数，相对 <28w）:')
for k in X.columns:
    if k.startswith('ga_mid_'):
        print('     %-14s %+.1f g' % (k.replace('ga_mid_', 'GA='), m2b.params[k]))

print()
print('--- Model 2C（按胎龄层分层）------------------------------------------------')
for band, lab in [('lt28', '<28w'), ('w28_32', '28-32w'), ('w33_36', '33-36w'), ('term', '>=37w/未编码')]:
    eff('bw_g', 'idm', A[A.band == band], lab)
print('  （pre_other 层 444 例无法分带，已排除；其中 IDM 9 例）')

print()
print('--- 次结局：巨大儿（BW>=4000 g）-------------------------------------------')
print('  %-18s %-24s %-24s %s' % ('层', 'IDM', '非 IDM', 'p'))
for band in ['lt28', 'w28_32', 'w33_36', 'term']:
    g = A[A.band == band]
    a, b = g[g.idm == 1], g[g.idm == 0]
    if len(a) < 2 or len(b) < 2:
        continue
    ra, rb = (a.bw_g >= 4000).mean(), (b.bw_g >= 4000).mean()
    try:
        _, p = stats.fisher_exact([[int((a.bw_g >= 4000).sum()), int((a.bw_g < 4000).sum())],
                                  [int((b.bw_g >= 4000).sum()), int((b.bw_g < 4000).sum())]])
    except Exception:
        p = float('nan')
    print('  %-18s %-24s %-24s %.3g' % (band, '%d/%d (%.1f%%)' % ((a.bw_g >= 4000).sum(), len(a), 100*ra),
          '%d/%d (%.1f%%)' % ((b.bw_g >= 4000).sum(), len(b), 100*rb), p))
g = A
ra, rb = (g[g.idm == 1].bw_g >= 4000).mean(), (g[g.idm == 0].bw_g >= 4000).mean()
print('  %-18s %-24s %-24s' % ('全体', '%.1f%%' % (100*ra), '%.1f%%' % (100*rb)))

print()
print('--- 暴露放宽定义（775.0 或 648.0x/648.8x）----------------------------------')
A2 = A.copy(); A2['idm_broad'] = ((A2.idm == 1) | (A2.matdm == 1)).astype(int)
print('  放宽后暴露 n=%d（原 %d）' % (A2.idm_broad.sum(), A2.idm.sum()))
eff('bw_g', 'idm_broad', A2, 'IDM(宽定义) -> 出生体重 (g)')

print()
print('=' * 104)
print('缺失数据敏感性（SAP 第 9 节）')
print('=' * 104)
ALL = d.copy()
ALL['band_ord'] = ALL.band_ord.fillna(4)
FEAT = ['idm', 'male', 'yr', 'band_ord', 'hypo', 'rds', 'ivh', 'nec', 'bpd', 'asph']
M0 = ALL[FEAT + ['bw_g']].copy()
print('  插补用变量: %s' % FEAT)
print('  目标变量缺失 %d/%d (%.1f%%)' % (M0.bw_g.isna().sum(), len(M0), 100*M0.bw_g.isna().mean()))

# ---- 多重插补 M=20 ----
imp = IterativeImputer(max_iter=20, random_state=42, sample_posterior=True)
try:
    arr = imp.fit_transform(M0)
except TypeError:
    imp = IterativeImputer(max_iter=20, random_state=42)
    arr = imp.fit_transform(M0)
MI = pd.DataFrame(arr, columns=FEAT + ['bw_g'])
ests = []
for m in range(20):
    im = IterativeImputer(max_iter=20, random_state=1000 + m, sample_posterior=True)
    try:
        a = im.fit_transform(M0)
    except TypeError:
        im = IterativeImputer(max_iter=20, random_state=1000 + m)
        a = im.fit_transform(M0)
    T = pd.DataFrame(a, columns=FEAT + ['bw_g'])
    x1 = T[T.idm == 1]['bw_g']; x0 = T[T.idm == 0]['bw_g']
    ests.append((x1.mean() - x0.mean(),
                 math.sqrt(x1.var(ddof=1)/len(x1) + x0.var(ddof=1)/len(x0))))
E = np.array([e[0] for e in ests]); V = np.array([e[1]**2 for e in ests])
qbar = E.mean(); ubar = V.mean(); Bv = E.var(ddof=1)
Tvar = ubar + (1 + 1/20)*Bv
seT = math.sqrt(Tvar)
tcrit = stats.t.ppf(0.975, 19)
print()
print('  ① 多重插补 (M=20, Rubin 合并)：')
print('      IDM 效应 = %+.1f g   95%%CI %+.1f ~ %+.1f   p=%.4g'
      % (qbar, qbar - tcrit*seT, qbar + tcrit*seT,
         2*(1-stats.t.cdf(abs(qbar/seT), 19))))
print('     （完整病例：%+.1f g ；插补与完整病例差 %.1f g）' % (r2a['diff'], qbar - r2a['diff']))

# ---- IPW ----
R = ALL.copy()
R['has_bw'] = R.bw_g.notna().astype(int)
R['band_ord'] = R.band_ord.fillna(4)
Xw = sm.add_constant(R[['idm', 'male', 'yr', 'band_ord', 'rds', 'bpd']].astype(float))
mw = sm.Logit(R.has_bw.astype(float), Xw).fit(disp=0)
R['ps'] = mw.predict(Xw)
R['w'] = np.where(R.has_bw == 1, 1/R.ps, 0)
sub = R[(R.has_bw == 1)]
print()
print('  ② 逆概率加权 (IPW)：')
print('     P(有出生体重) 模型：%s' % ', '.join(
    '%s %+.3f' % (k, mw.params[k]) for k in ['idm', 'band_ord', 'rds', 'bpd']))
w = sub['w'].astype(float)
for x in ['idm']:
    m1 = sub[sub[x] == 1]; m0 = sub[sub[x] == 0]
    w1 = m1['w']; w0 = m0['w']
    mu1 = np.average(m1.bw_g, weights=w1); mu0 = np.average(m0.bw_g, weights=w0)
    # 稳健方差（加权）
    v1 = np.sum(w1**2*(m1.bw_g-mu1)**2)/w1.sum()**2
    v0 = np.sum(w0**2*(m0.bw_g-mu0)**2)/w0.sum()**2
    sediff = math.sqrt(v1+v0)
    print('     加权 IDM 效应 = %+.1f g   95%%CI %+.1f ~ %+.1f   (完整病例 %+.1f g)'
          % (mu1-mu0, (mu1-mu0)-1.96*sediff, (mu1-mu0)+1.96*sediff, r2a['diff']))
print('     权重范围 %.3f ~ %.3f（中位 %.3f）' % (w.min(), w.max(), w.median()))

print()
print('=' * 104); print('完成'); print('=' * 104)
