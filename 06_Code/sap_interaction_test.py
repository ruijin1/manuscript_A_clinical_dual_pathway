# -*- coding: utf-8 -*-
"""
外推边界的正式检验：
 1) MIMIC-III 内部 GA × IDM 交互检验（OLS，稳健 SE）+ 线性趋势检验
 2) <32 周亚组合并（MIMIC-III <32w 层 + CHNN）→ 早产端的合并效应估计
 3) 大体重儿（BW>=4000g）率的组间比较（临床表述口径）
"""
import math
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
cur = con.cursor()

NICU = f"SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'"
IDM = f"SELECT DISTINCT subject_id FROM {S}diagnoses_icd WHERE icd9_code='7750'"

SQL = f"""
WITH icu AS (SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'),
     icd AS (SELECT d.subject_id,
               MAX(CASE WHEN d.icd9_code IN ('76521','76522','76523','76524') THEN 1 ELSE 0 END) AS lt28,
               MAX(CASE WHEN d.icd9_code IN ('76525','76526') THEN 1 ELSE 0 END) AS w28_32,
               MAX(CASE WHEN d.icd9_code IN ('76527','76528') THEN 1 ELSE 0 END) AS w33_36,
               MAX(CASE WHEN d.icd9_code LIKE '7650%' THEN 1 ELSE 0 END) AS imm,
               MAX(CASE WHEN d.icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS any_pre
             FROM {S}diagnoses_icd d WHERE d.subject_id IN ({NICU}) GROUP BY 1),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     dx AS (SELECT subject_id,
               MAX(CASE WHEN icd9_code='7750' THEN 1 ELSE 0 END) AS idm,
               MAX(CASE WHEN icd9_code='7756' THEN 1 ELSE 0 END) AS hypo,
               MAX(CASE WHEN icd9_code='769'  THEN 1 ELSE 0 END) AS rds,
               MAX(CASE WHEN icd9_code LIKE '7721%' THEN 1 ELSE 0 END) AS ivh,
               MAX(CASE WHEN icd9_code LIKE '7775%' THEN 1 ELSE 0 END) AS nec,
               MAX(CASE WHEN icd9_code LIKE '7707%' THEN 1 ELSE 0 END) AS bpd
             FROM {S}diagnoses_icd WHERE subject_id IN ({NICU}) GROUP BY 1)
SELECT i.subject_id, COALESCE(dx.idm,0) AS idm, b.bw_g,
       COALESCE(dx.hypo,0) AS hypo, COALESCE(dx.rds,0) AS rds,
       COALESCE(dx.ivh,0) AS ivh, COALESCE(dx.nec,0) AS nec, COALESCE(dx.bpd,0) AS bpd,
       CASE WHEN COALESCE(s.lt28,0)=1 OR COALESCE(s.imm,0)=1 THEN 'lt28'
            WHEN COALESCE(s.w28_32,0)=1 THEN 'w28_32'
            WHEN COALESCE(s.w33_36,0)=1 THEN 'w33_36'
            WHEN COALESCE(s.any_pre,0)=1 THEN 'pre_other'
            ELSE 'term' END AS band
FROM icu i JOIN bw b ON b.subject_id=i.subject_id
           LEFT JOIN icd s ON s.subject_id=i.subject_id
           LEFT JOIN dx ON dx.subject_id=i.subject_id
WHERE COALESCE(dx.idm,0) IS NOT NULL
"""
d = pd.read_sql(SQL, con)
con.close()
d = d[d['band'] != 'pre_other'].copy()
MID = {'lt28': 26.0, 'w28_32': 30.0, 'w33_36': 34.5, 'term': 38.5}
d['ga_mid'] = d['band'].map(MID)
print('=' * 100)
print('样本：NICU 有出生体重者 n=%d （IDM %d / 非IDM %d）' % (len(d), d.idm.sum(), (1 - d.idm).sum()))
print('=' * 100)

print()
print('【1】MIMIC-III 内部：GA × IDM 交互检验（结局 = 出生体重 g）')
print('-' * 100)
dd = d.dropna(subset=['bw_g', 'ga_mid']).copy()
X = pd.DataFrame({
    'idm': dd['idm'].astype(float),
    'ga_mid': dd['ga_mid'].astype(float),
    'inter': dd['idm'].astype(float) * dd['ga_mid'].astype(float),
})
X = sm.add_constant(X)
m = sm.OLS(dd['bw_g'].astype(float), X).fit(cov_type='HC3')
for k in X.columns:
    b, se, p = m.params[k], m.bse[k], m.pvalues[k]
    print('  %-9s beta=%+9.2f  SE=%8.2f  95%%CI %+8.2f ~ %+8.2f  p=%.4g'
          % (k, b, se, b - 1.96 * se, b + 1.96 * se, p))
print()
print('  ★ 交互项（idm × 胎龄）p = %.4g  → %s' %
      (m.pvalues['inter'], '显著' if m.pvalues['inter'] < 0.05 else '不显著'))
print('     解释：IDM 对出生体重的效应随胎龄增加 %.1f g/周' % m.params['inter'])

print()
print('  分层点估计 + 趋势（预设层界）：')
print('  %-10s %-6s %-6s %-10s %-9s' % ('层', 'n_IDM', 'n_非', '差值(g)', 'Cohen d'))
prev = None
for band in ['lt28', 'w28_32', 'w33_36', 'term']:
    g = dd[dd.band == band]
    a, b = g[g.idm == 1]['bw_g'], g[g.idm == 0]['bw_g']
    if len(a) < 2 or len(b) < 2:
        continue
    sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2) / (len(a)+len(b)-2))
    print('  %-10s %-6d %-6d %+10.1f %-9.3f' % (band, len(a), len(b), a.mean()-b.mean(), (a.mean()-b.mean())/sp))

print()
print('【2】早产端（<32 周）合并估计：MIMIC-III + CHNN')
print('-' * 100)
sub = dd[dd.band.isin(['lt28', 'w28_32'])]
a, b = sub[sub.idm == 1]['bw_g'], sub[sub.idm == 0]['bw_g']
diff_m = a.mean() - b.mean()
se_m = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
sd_p = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2) / (len(a)+len(b)-2))
d_m = diff_m / sd_p
se_dm = math.sqrt((len(a)+len(b))/(len(a)*len(b)) + d_m**2/(2*(len(a)+len(b))))
print('  MIMIC-III <32w : n_IDM=%d  n_非=%d  差值=%+.1f g (SE %.1f)  d=%+.3f (SE %.3f)'
      % (len(a), len(b), diff_m, se_m, d_m, se_dm))

# CHNN
diff_c, se_c, d_c, se_dc, n_c = 89.3, 60.6, 0.258, 0.0, 40
sd_c = 347.6
sp_c = math.sqrt(((40-1)*344.8**2 + (185-1)*347.6**2)/(40+185-2))
d_c = 89.3/sp_c
se_dc = math.sqrt((40+185)/(40*185) + d_c**2/(2*(40+185)))
print('  CHNN   <32w   : n_IDM=%d  n_非=%d  差值=%+.1f g (SE %.1f)  d=%+.3f (SE %.3f)'
      % (40, 185, 89.3, 60.6, d_c, se_dc))
w1, w2 = 1/se_dm**2, 1/se_dc**2
d_pool = (d_m*w1 + d_c*w2) / (w1+w2)
se_pool = 1/math.sqrt(w1+w2)
Q = w1*(d_m-d_pool)**2 + w2*(d_c-d_pool)**2
print()
print('  → 固定效应合并 d = %+.3f (SE %.3f)  95%%CI %+.3f ~ %+.3f  p=%.3f'
      % (d_pool, se_pool, d_pool-1.96*se_pool, d_pool+1.96*se_pool,
         2*(1-stats.norm.cdf(abs(d_pool/se_pool)))))
print('     Cochran Q = %.3f (df=1) p=%.3f  → 两队列间%s异质性'
      % (Q, 1-stats.chi2.cdf(Q, 1), '存在' if Q > 3.84 else '无显著'))

print()
print('【3】大体重儿（BW ≥ 4000 g）率 —— 临床表述口径')
print('-' * 100)
for band in ['lt28', 'w28_32', 'w33_36', 'term', 'ALL']:
    g = dd if band == 'ALL' else dd[dd.band == band]
    a, b = g[g.idm == 1], g[g.idm == 0]
    if len(a) < 2 or len(b) < 2:
        continue
    ra, rb = (a.bw_g >= 4000).mean(), (b.bw_g >= 4000).mean()
    print('  %-8s IDM %2d/%3d = %5.1f%%   非IDM %4d/%5d = %4.1f%%   差 %+.1f 个百分点'
          % (band, (a.bw_g >= 4000).sum(), len(a), 100*ra,
             (b.bw_g >= 4000).sum(), len(b), 100*rb, 100*(ra-rb)))

print()
print('【4】IDM 与新生儿低血糖（7756）/ RDS / IVH / NEC / BPD 的关联')
print('-' * 100)
print('  %-8s %-22s %-22s %-9s' % ('结局', 'IDM', '非IDM', 'p(Fisher)'))
for col, lab in [('hypo', '新生儿低血糖'), ('rds', 'RDS'), ('ivh', 'IVH'),
                 ('nec', 'NEC'), ('bpd', 'BPD')]:
    a = d[d.idm == 1][col]
    b = d[d.idm == 0][col]
    try:
        orv, p = stats.fisher_exact([[a.sum(), len(a)-a.sum()], [b.sum(), len(b)-b.sum()]])
    except Exception:
        orv, p = float('nan'), float('nan')
    print('  %-8s %-22s %-22s %-9.4g  OR=%.2f'
          % (lab, '%d/%d (%.1f%%)' % (a.sum(), len(a), 100*a.mean()),
             '%d/%d (%.1f%%)' % (b.sum(), len(b), 100*b.mean()), p, orv))
print()
print('  注：5 个次结局的 Bonferroni 阈值 = 0.01')
print()
print('=' * 100); print('完成'); print('=' * 100)
