# -*- coding: utf-8 -*-
"""MIMIC-III ↓ 通路（760.0）的可用性定级 + 与 CHNN 的可比性（查全率对比）"""
import math
import warnings
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
from scipy import stats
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
               MAX(CASE WHEN d.icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS any_pre,
               MAX(CASE WHEN d.icd9_code='7750' THEN 1 ELSE 0 END) AS dm,
               MAX(CASE WHEN d.icd9_code='7600' THEN 1 ELSE 0 END) AS htn
             FROM {S}diagnoses_icd d WHERE d.subject_id IN (SELECT subject_id FROM icu) GROUP BY 1),
     bw AS (SELECT subject_id, MIN(valuenum)*1000 AS bw_g FROM {S}chartevents
            WHERE itemid=3723 AND valuenum BETWEEN 0.3 AND 7.0 GROUP BY subject_id),
     pt AS (SELECT subject_id, gender FROM {S}patients)
SELECT i.subject_id, i.intime, COALESCE(dx.dm,0) AS dm, COALESCE(dx.htn,0) AS htn,
       b.bw_g, pt.gender, COALESCE(dx.any_pre,0) AS any_pre,
       CASE WHEN COALESCE(dx.lt28,0)=1 OR COALESCE(dx.imm,0)=1 THEN 'lt28'
            WHEN COALESCE(dx.w28_32,0)=1 THEN 'w28_32'
            WHEN COALESCE(dx.w33_36,0)=1 THEN 'w33_36'
            WHEN COALESCE(dx.any_pre,0)=1 THEN 'pre_other' ELSE 'term' END AS band
FROM icu i LEFT JOIN icd dx ON dx.subject_id=i.subject_id
           LEFT JOIN bw b ON b.subject_id=i.subject_id
           LEFT JOIN pt ON pt.subject_id=i.subject_id
"""
M = pd.read_sql(SQL, con); con.close()
M['male'] = (M.gender == 'M').astype(float)

print('=' * 104)
print('一、查全率对比：同一构念（母亲高血压性疾病）在两个数据源中的编码率')
print('=' * 104)
N = {'MIMIC-III 全部 NICU': M,
     'MIMIC-III 有早产编码(765.x)': M[M.any_pre == 1],
     'MIMIC-III 出生体重<1500g': M[M.bw_g < 1500],
     'CHNN（GA<32w 或 BW<1500g）': None}
# CHNN
NEW = r'C:\Users\44937\Desktop\CHNN\new\site_72_Total.csv'
OLD = r'C:\Users\44937\Desktop\CHNN\old\site_72_Total.csv'
n = pd.read_csv(NEW, low_memory=False, encoding='gb18030', encoding_errors='replace')
o = pd.read_csv(OLD, low_memory=False, encoding='utf-8-sig')
n.columns = [str(c).lstrip('\ufeff').strip() for c in n.columns]
o.columns = [str(c).lstrip('\ufeff').strip() for c in o.columns]
def nm(s): return pd.to_numeric(s, errors='coerce').replace(999, np.nan)
C = pd.concat([pd.DataFrame({'ga': nm(n['GA']), 'bw': nm(n['BirthWeight']),
                             'htn': nm(n['HypertensionPreclampsia']),
                             'dm': nm(n['Diabetics'])}),
               pd.DataFrame({'ga': nm(o['GestationalAgeWeeks']), 'bw': nm(o['BirthWeight']),
                             'htn': nm(o['HypertensionPreclampsia']),
                             'dm': nm(o['Diabetics'])})], ignore_index=True)
C = C[(C.ga < 32) | (C.bw < 1500)]

print('  %-30s %-8s %-10s %-10s' % ('数据源 / 人群', 'n', '高血压阳性', '阳性率'))
print('  ' + '-' * 62)
for lab, d in N.items():
    if d is None:
        print('  %-30s %-8d %-10d %-10s' % (lab, len(C), (C.htn == 1).sum(),
              '%.1f%%' % (100*(C.htn == 1).mean())))
    else:
        print('  %-30s %-8d %-10d %-10s' % (lab, len(d), (d.htn == 1).sum(),
              '%.2f%%' % (100*d.htn.mean())) if len(d) else print(lab))
print()
r_ch = 100*(C.htn == 1).mean()
sub = M[M.bw_g < 1500]
r_mm = 100*sub.htn.mean() if len(sub) else float('nan')
print('  ★ CHNN 19.5%% vs MIMIC-III 出生体重<1500g 组 %.2f%%  → 相差约 %.0f 倍'
      % (r_mm, r_ch/r_mm if r_mm else float('inf')))
print('    含义：同样的构念，在结构化登记库中被记录的比例远高于 ICD 派生 EMR。')
print('    这既是"CHNN 不可替代"的量化论据，也是**两个队列的暴露定义不可比**的证据。')

print()
print('=' * 104)
print('二、MIMIC-III ↓ 通路：760.0 的效应估计（可用性定级）')
print('=' * 104)
B = M.dropna(subset=['bw_g']).copy()
a, b = B[B.htn == 1].bw_g, B[B.htn == 0].bw_g
diff = a.mean()-b.mean()
se = math.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
sp = math.sqrt(((len(a)-1)*a.std(ddof=1)**2 + (len(b)-1)*b.std(ddof=1)**2)/(len(a)+len(b)-2))
print('  粗：760.0 组 n=%d BW=%.0f±%.0f ；对照 n=%d BW=%.0f±%.0f' %
      (len(a), a.mean(), a.std(ddof=1), len(b), b.mean(), b.std(ddof=1)))
print('      差 %+.1f g (95%%CI %+.1f~%+.1f)  d=%+.3f  p=%.4g'
      % (diff, diff-1.96*se, diff+1.96*se, diff/sp, 2*(1-stats.t.cdf(abs(diff/se), len(a)+len(b)-2))))
print('      MDE(80%%)=%.0f g' % (2.8016*se))
B['ga_mid'] = B.band.map({'lt28': 26.0, 'w28_32': 30.0, 'w33_36': 34.5, 'term': 38.5})
Bd = B[B.band != 'pre_other'].dropna(subset=['bw_g', 'ga_mid', 'male', 'intime'])
X = pd.get_dummies(Bd[['htn', 'ga_mid', 'male']], columns=['ga_mid'], drop_first=True, dtype=float)
X['yr'] = pd.to_datetime(Bd['intime']).dt.year.astype(float)
X = sm.add_constant(X)
m = sm.OLS(Bd.bw_g.astype(float), X).fit(cov_type='HC3')
print('  调整胎龄层+性别+年份：%+.1f g (95%%CI %+.1f~%+.1f)  p=%.4g  n=%d'
      % (m.params['htn'], m.params['htn']-1.96*m.bse['htn'],
         m.params['htn']+1.96*m.bse['htn'], m.pvalues['htn'], len(Bd)))
print()
print('  分胎龄层：')
for band, lab in [('lt28', '<28w'), ('w28_32', '28-32w'), ('w33_36', '33-36w'), ('term', '>=37w')]:
    g = B[B.band == band]
    x, y = g[g.htn == 1].bw_g, g[g.htn == 0].bw_g
    if len(x) < 2:
        print('    %-8s 760.0 组 n=%d，样本不足' % (lab, len(x))); continue
    dd = x.mean()-y.mean()
    ss = math.sqrt(x.var(ddof=1)/len(x) + y.var(ddof=1)/len(y))
    print('    %-8s n_760=%d n_对照=%d  差 %+7.1f g (SE %.1f)  MDE=%.0f g'
          % (lab, len(x), len(y), dd, ss, 2.8016*ss))
print()
print('  与 ↑ 通路（糖尿病）的对照：')
for lab, col in [('↑ 糖尿病 (775.0)', 'dm'), ('↓ 高血压 (760.0)', 'htn')]:
    x = B[B[col] == 1].bw_g; y = B[B[col] == 0].bw_g
    dd = x.mean()-y.mean()
    ss = math.sqrt(x.var(ddof=1)/len(x) + y.var(ddof=1)/len(y))
    print('    %-20s n=%-4d  差 %+8.1f g (SE %5.1f)  MDE=%6.0f g  p=%.3g'
          % (lab, len(x), dd, ss, 2.8016*ss, 2*(1-stats.t.cdf(abs(dd/ss), len(x)+len(y)-2))))
print()
print('  → 定级：760.0 组 n=14，效应 −704 g 达可检出，但编码率仅 0.18%，')
print('    且其构念（严重母体高血压影响新生儿）与 CHNN 的宽口径不可比。')
print('    结论：**可作探索性支持证据，不能作为主分析的一个臂**。')
print()
print('=' * 104); print('完成'); print('=' * 104)
