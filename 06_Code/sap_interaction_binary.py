# -*- coding: utf-8 -*-
"""外推边界：预设主假设的二分交互检验（<32 周 vs >=32 周）"""
import math
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats

S = 'mimiciii.'
con = psycopg2.connect(host='localhost', port=5432, user='postgres',
                       password='1234', dbname='mimiciii')
NICU = f"SELECT DISTINCT subject_id FROM {S}icustays WHERE first_careunit='NICU'"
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
     dx AS (SELECT subject_id, MAX(CASE WHEN icd9_code='7750' THEN 1 ELSE 0 END) AS idm
            FROM {S}diagnoses_icd WHERE subject_id IN ({NICU}) GROUP BY 1)
SELECT i.subject_id, COALESCE(dx.idm,0) AS idm, b.bw_g,
       CASE WHEN COALESCE(s.lt28,0)=1 OR COALESCE(s.imm,0)=1 THEN 'lt28'
            WHEN COALESCE(s.w28_32,0)=1 THEN 'w28_32'
            WHEN COALESCE(s.w33_36,0)=1 THEN 'w33_36'
            WHEN COALESCE(s.any_pre,0)=1 THEN 'pre_other'
            ELSE 'term' END AS band
FROM icu i JOIN bw b ON b.subject_id=i.subject_id
           LEFT JOIN icd s ON s.subject_id=i.subject_id
           LEFT JOIN dx ON dx.subject_id=i.subject_id
"""
d = pd.read_sql(SQL, con); con.close()
d = d[d.band != 'pre_other'].dropna(subset=['bw_g']).copy()
d['early'] = (d.band.isin(['lt28', 'w28_32'])).astype(int)   # 1 = <32 周
print('=' * 100)
print('预设主假设：IDM 对出生体重的效应在 <32 周 与 >=32 周 之间是否存在差异')
print('=' * 100)
print('  样本 n=%d   早产组(<32w) IDM=%d/非IDM=%d   晚期组 IDM=%d/非IDM=%d'
      % (len(d), d[(d.early==1)&(d.idm==1)].shape[0], d[(d.early==1)&(d.idm==0)].shape[0],
         d[(d.early==0)&(d.idm==1)].shape[0], d[(d.early==0)&(d.idm==0)].shape[0]))
X = pd.DataFrame({'idm': d.idm.astype(float), 'early': d.early.astype(float),
                  'inter': d.idm.astype(float)*d.early.astype(float)})
X = sm.add_constant(X)
m = sm.OLS(d.bw_g.astype(float), X).fit(cov_type='HC3')
print()
print('  %-9s %-12s %-10s %-24s %-9s' % ('项', 'beta(g)', 'SE', '95%CI', 'p'))
for k in X.columns:
    b, se, p = m.params[k], m.bse[k], m.pvalues[k]
    print('  %-9s %+12.1f %-10.1f %-24s %-9.4g'
          % (k, b, se, '%+.1f ~ %+.1f' % (b-1.96*se, b+1.96*se), p))
print()
print('  ★ 交互项 p = %.4g  → %s（预设 α=0.05）'
      % (m.pvalues['inter'], '显著' if m.pvalues['inter'] < 0.05 else '未达显著'))
print('    IDM 效应：>=32 周 %+.1f g ；<32 周 %+.1f g' %
      (m.params['idm'], m.params['idm'] + m.params['inter']))

print()
print('  标准化口径（层内 z 分数，消除胎龄带来的方差差异）后的同一检验：')
d['bw_z'] = d.groupby('band')['bw_g'].transform(lambda x: (x - x.mean())/x.std(ddof=1))
m2 = sm.OLS(d.bw_z.astype(float), X).fit(cov_type='HC3')
print('    %-9s beta=%+.3f  SE=%.3f  p=%.4g' %
      ('inter', m2.params['inter'], m2.bse['inter'], m2.pvalues['inter']))
print('    %-9s beta=%+.3f  SE=%.3f  p=%.4g' %
      ('idm', m2.params['idm'], m2.bse['idm'], m2.pvalues['idm']))
print('    → >=32w 标准化效应 d=%+.3f (p=%.3g)；<32w d=%+.3f'
      % (m2.params['idm'], m2.pvalues['idm'], m2.params['idm']+m2.params['inter']))

print()
print('  参考：仅用三个样本充足层（28-32 / 33-36 / >=37）的交互检验')
d3 = d[d.band.isin(['w28_32', 'w33_36', 'term'])].copy()
d3['late'] = (d3.band.isin(['w33_36', 'term'])).astype(int)
X3 = sm.add_constant(pd.DataFrame({'idm': d3.idm.astype(float), 'late': d3.late.astype(float),
                                   'inter': d3.idm.astype(float)*d3.late.astype(float)}))
m3 = sm.OLS(d3.bw_g.astype(float), X3).fit(cov_type='HC3')
print('    交互项 p = %.4g ；28-32w 效应 %+.1f g ，>=33w 效应 %+.1f g'
      % (m3.pvalues['inter'], m3.params['idm'], m3.params['idm']+m3.params['inter']))
print()
print('=' * 100); print('完成'); print('=' * 100)
